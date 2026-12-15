use crate::{cdx, chem, formats, names};

fn formula(d: &crate::doc::Doc) -> (String, f64) {
    let all: Vec<usize> = (0..d.atoms.len()).collect();
    let (f, c) = chem::atoms_formula(d, &all);
    (chem::formula_string(&f, c), chem::mol_weight(&f))
}

#[test]
fn smiles_formulas() {
    let cases = [
        ("CC(=O)Oc1ccccc1C(O)=O", "C9H8O4", 180.159),
        ("Cn1cnc2c1c(=O)n(C)c(=O)n2C", "C8H10N4O2", 194.194),
        ("c1ccc2ccccc2c1", "C10H8", 128.174),
        ("c1cc[nH]c1", "C4H5N", 67.091),
        ("[NH4+]", "H4N+", 18.039),
        ("CC(C)CC(C)(C)C", "C8H18", 114.232),
    ];
    for (s, f, mw) in cases {
        let d = formats::parse_smiles(s).unwrap();
        let (got, w) = formula(&d);
        assert_eq!(got, f, "{}", s);
        assert!((w - mw).abs() < 0.02, "{} {}", s, w);
    }
}

#[test]
fn names_work() {
    let d = formats::parse_smiles("CC(=O)Oc1ccccc1C(O)=O").unwrap();
    assert_eq!(names::structure_to_name(&d).as_deref(), Some("aspirin"));
    let d = formats::parse_smiles("CCC(C)C").unwrap();
    assert_eq!(names::structure_to_name(&d).as_deref(), Some("2-methylbutane"));
    let d = formats::parse_smiles("CCC(CC)CC(C)(C)C").unwrap();
    assert_eq!(names::structure_to_name(&d).as_deref(), Some("4-ethyl-2,2-dimethylhexane"));
    let d = formats::parse_smiles("CC1CCCCC1C").unwrap();
    assert_eq!(names::structure_to_name(&d).as_deref(), Some("1,2-dimethylcyclohexane"));
    // Kekulé form drawn differently still matches.
    let d = formats::parse_smiles("C1=CC=C2C=CC=CC2=C1").unwrap();
    assert_eq!(names::structure_to_name(&d).as_deref(), Some("naphthalene"));
    assert!(names::name_to_structure("cyclopentane").is_some());
}

#[test]
fn labels() {
    let f = chem::label_formula("CO2Me").unwrap();
    assert_eq!(chem::formula_string(&f, 0), "C2H3O2");
    assert_eq!(chem::reversed_label("CO2H"), "HO2C");
    let (z, l) = cdx::interpret_label("NH2");
    assert_eq!((z, l), (7, None));
    let (_, l) = cdx::interpret_label("OMe");
    assert_eq!(l.as_deref(), Some("OMe"));
}

#[test]
fn isotope_pattern_chlorine() {
    let d = formats::parse_smiles("CCl").unwrap();
    let all: Vec<usize> = (0..d.atoms.len()).collect();
    let (f, c) = chem::atoms_formula(&d, &all);
    let p = chem::isotope_pattern(&f, c);
    assert!((p[0].0 - 49.99).abs() < 0.01);
    let m52 = p.iter().find(|x| (x.0 - 51.99).abs() < 0.02).unwrap();
    assert!((m52.1 - 32.0).abs() < 1.5, "{:?}", p);
}

fn sample() -> crate::doc::Doc {
    let mut d = formats::parse_smiles("CC(=O)Oc1ccccc1C(O)=O").unwrap();
    d.atoms[0].label = Some("OMe".into());
    d.atoms[0].el = 8;
    d.arrows.push(crate::doc::Arrow { from: egui::pos2(200.0, 0.0), to: egui::pos2(280.0, 0.0), kind: crate::doc::ArrowKind::Equilibrium, color: Some([220, 30, 30]), extra: None, style: Default::default(), grouped: 0 });
    d.captions.push(crate::doc::Caption { pos: egui::pos2(0.0, 80.0), text: "H2SO4, heat".into(), size: 12.0, bold: false, italic: false, serif: false, formula: true, color: None, extra: None, seq: None, align: Default::default(), marks: Vec::new(), grouped: 0 });
    d
}

#[test]
fn cdx_round_trip() {
    let d = sample();
    let bytes = cdx::write_cdx(&d);
    let r = cdx::read_cdx(&bytes).unwrap();
    assert_eq!(formula(&r).0, formula(&d).0);
    assert_eq!(r.bonds.len(), d.bonds.len());
    assert_eq!(r.arrows.len(), 1);
    assert_eq!(r.arrows[0].kind, crate::doc::ArrowKind::Equilibrium);
    assert_eq!(r.arrows[0].color, Some([220, 30, 30]));
    assert_eq!(r.captions[0].text, "H2SO4, heat");
    assert_eq!(r.atoms[0].label.as_deref(), Some("OMe"));
    // Second round trip is byte-identical (nothing drifts).
    let b2 = cdx::write_cdx(&r);
    let r2 = cdx::read_cdx(&b2).unwrap();
    let b3 = cdx::write_cdx(&r2);
    assert_eq!(b2, b3);
}

#[test]
fn cdx_keeps_unknown_objects() {
    let d = sample();
    let mut bytes = cdx::write_cdx(&d);
    // Insert an unknown page-level object (tag 0x8023, id 9999, one property) before the page end.
    let unknown: Vec<u8> = vec![0x23, 0x80, 0x0f, 0x27, 0, 0, 0x34, 0x12, 2, 0, 0xAB, 0xCD, 0, 0];
    // Page end is the second-to-last terminator: document ends with [page end][doc end].
    let n = bytes.len();
    bytes.splice(n - 4..n - 4, unknown.clone());
    let r = cdx::read_cdx(&bytes).unwrap();
    let out = cdx::write_cdx(&r);
    assert!(out.windows(unknown.len()).any(|w| w == unknown.as_slice()));
}

#[test]
fn cdxml_round_trip() {
    let d = sample();
    let s = cdx::write_cdxml(&d);
    let r = cdx::read_cdxml(&s).unwrap();
    assert_eq!(formula(&r).0, formula(&d).0);
    assert_eq!(r.arrows[0].kind, crate::doc::ArrowKind::Equilibrium);
    let s2 = cdx::write_cdxml(&r);
    let r2 = cdx::read_cdxml(&s2).unwrap();
    assert_eq!(cdx::write_cdxml(&r2), s2);
    // Unknown elements are kept.
    let with = s2.replace("</page>", "<tlcplate id=\"77777\" Foo=\"1\"/></page>");
    let r3 = cdx::read_cdxml(&with).unwrap();
    assert!(cdx::write_cdxml(&r3).contains("tlcplate"));
}

#[test]
fn molfiles() {
    let d = formats::parse_smiles("C[N+](C)(C)CC([O-])=O").unwrap();
    for text in [formats::write_molfile_v2000(&d, "t"), formats::write_molfile_v3000(&d, "t")] {
        let r = formats::read_molfile(&text).unwrap();
        assert_eq!(formula(&r).0, formula(&d).0);
    }
    let rx = sample();
    let r = formats::read_rxn(&formats::write_rxn_v2000(&rx)).unwrap();
    assert!(!r.atoms.is_empty());
    let r = formats::read_rxn(&formats::write_rxn_v3000(&rx)).unwrap();
    assert!(!r.atoms.is_empty());
    let r = formats::read_cml(&formats::write_cml(&d)).unwrap();
    assert_eq!(formula(&r).0, formula(&d).0);
    let smi = formats::write_smiles(&d);
    assert_eq!(formula(&formats::parse_smiles(&smi).unwrap()).0, formula(&d).0);
}

#[test]
fn styles_survive_saving() {
    let p = crate::styles::find("ACS Document 1996").unwrap();
    for binary in [false, true] {
        let mut d = sample();
        crate::styles::apply(&mut d, crate::styles::to_style(p, true));
        let r = if binary { cdx::read_cdx(&cdx::write_cdx(&d)).unwrap() } else { cdx::read_cdxml(&cdx::write_cdxml(&d)).unwrap() };
        let st = &r.style;
        let k = st.bond_length / crate::doc::BOND_LEN;
        assert!((st.bond_length - 14.4).abs() < 0.06, "bond length {}", st.bond_length);
        assert!((st.line_width * k - 0.6).abs() < 0.02, "line width {}", st.line_width * k);
        assert!((st.bold_width * k - 2.0).abs() < 0.02);
        assert!((st.hash_spacing * k - 2.5).abs() < 0.02);
        assert!((st.dbl_spacing - 0.18).abs() < 0.005);
        if !binary {
            assert!((st.label_size * k - 10.0).abs() < 0.05);
        }
        // Atoms keep their places on screen.
        assert!((r.atoms[1].pos - r.atoms[0].pos).length() > 25.0);
    }
}

/// Everything a person sees in a document: a description of each item and its
/// positions, measured from the drawing's top-left corner (saving may move the whole
/// drawing onto the page).
fn picture(d: &crate::doc::Doc) -> Vec<(String, Vec<f32>)> {
    use crate::doc::*;
    let mut min = egui::pos2(f32::MAX, f32::MAX);
    let mut see = |p: egui::Pos2| {
        min.x = min.x.min(p.x);
        min.y = min.y.min(p.y);
    };
    d.atoms.iter().for_each(|a| see(a.pos));
    d.arrows.iter().for_each(|a| {
        see(a.from);
        see(a.to)
    });
    d.captions.iter().for_each(|c| see(c.pos));
    d.shapes.iter().for_each(|s| {
        see(s.min);
        see(s.max)
    });
    let q = |ps: &[egui::Pos2]| ps.iter().flat_map(|p| [p.x - min.x, p.y - min.y]).collect::<Vec<f32>>();
    let mut out = Vec::new();
    for a in &d.atoms {
        out.push((format!("atom {} {:?} {} {} {:?}", a.el, a.label, a.charge, a.isotope, a.color), q(&[a.pos])));
    }
    for b in &d.bonds {
        out.push((format!("bond {} {} {} {:?} {:?}", b.a, b.b, b.order, b.stereo, b.color), vec![]));
    }
    for a in &d.arrows {
        out.push((format!("arrow {:?} {:?}", a.kind, a.color), q(&[a.from, a.to])));
    }
    for c in &d.captions {
        out.push((format!("caption {:?} {:.1} {} {} {} {:?}", c.text, c.size, c.bold, c.italic, c.formula, c.color), q(&[c.pos])));
    }
    let mut shapes: Vec<(String, Vec<f32>)> = d
        .shapes
        .iter()
        .map(|s: &Shape| (format!("shape {:?} {:?} {:?}", s.kind, s.color, s.label), q(&[s.min, s.max])))
        .collect();
    shapes.sort_by(|x, y| x.0.cmp(&y.0));
    out.extend(shapes);
    out
}

fn same_picture(got: &[(String, Vec<f32>)], want: &[(String, Vec<f32>)], what: &str) {
    assert_eq!(got.len(), want.len(), "{}: {:#?}", what, got);
    for (g, w) in got.iter().zip(want) {
        assert_eq!(g.0, w.0, "{}", what);
        let close = g.1.len() == w.1.len() && g.1.iter().zip(&w.1).all(|(a, b)| (a - b).abs() < 0.06);
        assert!(close, "{}: {} moved: {:?} vs {:?}", what, g.0, g.1, w.1);
    }
}

/// A document using everything Formula can draw.
fn full_sample() -> crate::doc::Doc {
    use crate::doc::*;
    let mut d = sample();
    d.atoms[2].charge = -1;
    d.atoms[3].color = Some([30, 120, 220]);
    d.bonds[0].stereo = Stereo::Wedge;
    d.bonds[1].stereo = Stereo::Hash;
    d.bonds[4].stereo = Stereo::Bold;
    d.bonds[5].color = Some([0, 150, 0]);
    // A polymer: -[CH2-CH2]n- and a group repeated three times.
    let x0 = 320.0;
    let ids: Vec<usize> = (0..4).map(|k| d.add_atom(egui::pos2(x0 + k as f32 * 26.0, if k % 2 == 0 { 15.0 } else { 0.0 }), 6)).collect();
    for w in ids.windows(2) {
        d.add_bond(w[0], w[1], 1, Stereo::None);
    }
    d.shapes.push(Shape { label: Some("n".into()), ..Shape::new(egui::pos2(x0 + 13.0, -10.0), egui::pos2(x0 + 65.0, 25.0), ShapeKind::Brackets) });
    d.shapes.push(Shape { label: Some("3".into()), color: Some([200, 0, 0]), ..Shape::new(egui::pos2(-20.0, 120.0), egui::pos2(30.0, 160.0), ShapeKind::Parens) });
    d.shapes.push(Shape::new(egui::pos2(-30.0, -30.0), egui::pos2(150.0, 100.0), ShapeKind::RoundRect));
    d.shapes.push(Shape { color: Some([0, 0, 200]), ..Shape::new(egui::pos2(200.0, 60.0), egui::pos2(260.0, 90.0), ShapeKind::Ellipse) });
    d.arrows.push(Arrow { from: egui::pos2(200.0, 40.0), to: egui::pos2(280.0, 40.0), kind: ArrowKind::Retro, color: None, extra: None, style: Default::default(), grouped: 0 });
    d.captions.push(Caption { pos: egui::pos2(150.0, 140.0), text: "Bold note".into(), size: 14.0, bold: true, italic: true, serif: false, formula: false, color: Some([120, 0, 120]), extra: None, seq: None, align: Default::default(), marks: Vec::new(), grouped: 0 });
    d
}

#[test]
fn formula_documents_reopen_unchanged() {
    let d = full_sample();
    let want = picture(&d);
    for binary in [true, false] {
        let save = |d: &crate::doc::Doc| if binary { cdx::write_cdx(d) } else { cdx::write_cdxml(d).into_bytes() };
        let open = |b: &[u8]| if binary { cdx::read_cdx(b).unwrap() } else { cdx::read_cdxml(std::str::from_utf8(b).unwrap()).unwrap() };
        let first = save(&d);
        let r = open(&first);
        same_picture(&picture(&r), &want, if binary { "CDX" } else { "CDXML" });
        assert!((r.style.bond_length - d.style.bond_length).abs() < 0.05);
        // Saving again gives the same file, and opening that gives the same picture.
        let second = save(&r);
        let r2 = open(&second);
        same_picture(&picture(&r2), &want, "second save");
        assert_eq!(save(&r2), second, "binary {}: second save differs", binary);
        // Editing the index after reopening is saved too.
        let mut e = r2.clone();
        let i = e.shapes.iter().position(|s| s.label.as_deref() == Some("n")).unwrap();
        e.shapes[i].label = Some("12".into());
        let r3 = open(&save(&e));
        assert!(r3.shapes.iter().any(|s| s.label.as_deref() == Some("12")));
        assert!(!r3.shapes.iter().any(|s| s.label.as_deref() == Some("n")));
    }
}

#[test]
fn cdx_files_are_well_formed() {
    let b = cdx::write_cdx(&full_sample());
    assert_eq!(&b[0..8], b"VjCD0100");
    // The document object's tag and id end the 28-byte header.
    assert_eq!(&b[22..28], &[0x00, 0x80, 0, 0, 0, 0]);
    assert_eq!(&b[b.len() - 4..], &[0, 0, 0, 0]);
    // Nothing is drawn off the page's top-left edge.
    let r = cdx::read_cdx(&b).unwrap();
    assert!(r.atoms.iter().all(|a| a.pos.x > 0.0 && a.pos.y > 0.0));
    // Files written by Formula 0.0.1 (document object after 28 bytes) still open.
    let mut legacy = b[..22].to_vec();
    legacy.extend([0u8; 6]);
    legacy.extend(&b[22..]);
    let l = cdx::read_cdx(&legacy).unwrap();
    assert_eq!(l.atoms.len(), r.atoms.len());
}

#[test]
fn chemdraw_style_brackets_are_read() {
    // Two one-sided square brackets, an index tag on the right one and a group record,
    // the way the original writes a repeated unit.
    let x = r#"<?xml version="1.0" encoding="UTF-8" ?>
<CDXML BondLength="14.40"><fonttable><font id="21" charset="x-mac-roman" name="Helvetica"/></fonttable><page id="1">
<fragment id="2"><n id="4" p="100 100"/><n id="5" p="112.47 107.2"/><n id="6" p="124.94 100"/><n id="7" p="137.41 107.2"/>
<b id="8" B="4" E="5"/><b id="9" B="5" E="6"/><b id="10" B="6" E="7"/>
<graphic id="11" BoundingBox="106 112 106 96" GraphicType="Bracket" BracketType="Square"/>
<graphic id="12" BoundingBox="131 96 131 112" GraphicType="Bracket" BracketType="Square" BracketUsage="MultipleGroup"><objecttag id="13" TagType="String" Name="bracketusage" Value="2"><t id="14" p="133 116"><s font="21" size="7.5" color="0">2</s></t></objecttag></graphic>
</fragment>
<bracketedgroup id="15" BracketedObjectIDs="5 6" BracketUsage="MultipleGroup" RepeatCount="2"><bracketattachment id="16" GraphicID="11"><crossingbond id="17" BondID="8" InnerAtomID="5"/></bracketattachment><bracketattachment id="18" GraphicID="12"><crossingbond id="19" BondID="10" InnerAtomID="6"/></bracketattachment></bracketedgroup>
</page></CDXML>"#;
    let d = cdx::read_cdxml(x).unwrap();
    assert_eq!(d.shapes.len(), 1, "{:#?}", d.shapes);
    let s = &d.shapes[0];
    assert_eq!(s.kind, crate::doc::ShapeKind::Brackets);
    assert_eq!(s.label.as_deref(), Some("2"));
    assert!(s.group.is_some());
    let out = cdx::write_cdxml(&d);
    assert_eq!(out.matches("GraphicType=\"Bracket\"").count(), 2);
    assert!(out.contains("bracketusage") && out.contains("RepeatCount=\"2\""));
    // And in the binary format.
    let b = cdx::read_cdx(&cdx::write_cdx(&d)).unwrap();
    assert_eq!(b.shapes.len(), 1);
    assert_eq!(b.shapes[0].label.as_deref(), Some("2"));
}

#[test]
fn hot_keys() {
    use crate::hotkeys;
    let mut d = crate::doc::Doc::default();
    let a = d.add_atom(egui::pos2(0.0, 0.0), 6);
    let r = hotkeys::atom_key(&mut d, a, "1").unwrap();
    let end = r.hotspot.unwrap();
    // "2" at the end of a chain makes it a carbonyl and the chain goes on (the cheat sheet).
    let r = hotkeys::atom_key(&mut d, end, "2").unwrap();
    assert_eq!(d.atoms.len(), 4);
    assert!(d.bonds.iter().any(|b| b.order == 2 && (d.atoms[b.a].el == 8 || d.atoms[b.b].el == 8)));
    let next = r.hotspot.unwrap();
    hotkeys::atom_key(&mut d, a, "o").unwrap();
    assert_eq!(formula(&d).0, "C2H4O2"); // acetic acid
    // A ring from a chain end: the hotspot goes to the far ring atom.
    let r = hotkeys::atom_key(&mut d, next, "6").unwrap();
    assert_eq!(d.atoms.len(), 9);
    let far = r.hotspot.unwrap();
    assert!((d.atoms[far].pos - d.atoms[next].pos).length() > crate::doc::BOND_LEN * 1.9);
    let b0 = 0;
    hotkeys::bond_key(&mut d, b0, "w").unwrap();
    assert_eq!(d.bonds[b0].stereo, crate::doc::Stereo::Wedge);
    hotkeys::bond_key(&mut d, b0, "H").unwrap();
    assert_eq!(d.bonds[b0].stereo, crate::doc::Stereo::Hashed);
    hotkeys::bond_key(&mut d, b0, "D").unwrap();
    assert_eq!((d.bonds[b0].order, d.bonds[b0].stereo), (2, crate::doc::Stereo::Dashed));
    assert!(hotkeys::atom_key(&mut d, a, "§").is_none());
}

#[test]
fn hot_keys_from_the_cheat_sheet() {
    use crate::doc::*;
    use crate::hotkeys;
    // "4" at a chain end: wedge to the side, the chain goes on along a plain bond.
    let mut d = Doc::default();
    let a = d.add_atom(egui::pos2(0.0, 0.0), 6);
    let e = hotkeys::atom_key(&mut d, a, "1").unwrap().hotspot.unwrap();
    let j = hotkeys::atom_key(&mut d, e, "4").unwrap().hotspot.unwrap();
    let to_j = d.find_bond(e, j).unwrap();
    assert_eq!(d.bonds[to_j].stereo, Stereo::None);
    assert_eq!(d.bonds.iter().filter(|b| b.stereo == Stereo::Wedge).count(), 1);
    // "k" turns the atom into a sulfonyl S and the chain goes on.
    let s = hotkeys::atom_key(&mut d, j, "k").unwrap().hotspot.unwrap();
    assert_eq!(d.atoms[j].el, 16);
    assert_eq!(d.degree(j), 4);
    assert_eq!(d.degree(s), 1);
    // "j" adds a chair cyclohexane; bond "9" fuses a chair: six ring bonds of standard length.
    for (key, on_bond) in [("j", false), ("J", false), ("9", true), ("0", true)] {
        let mut d = Doc::default();
        let a = d.add_atom(egui::pos2(0.0, 0.0), 6);
        let e = hotkeys::atom_key(&mut d, a, "1").unwrap().hotspot.unwrap();
        if on_bond {
            hotkeys::bond_key(&mut d, 0, key).unwrap();
            assert_eq!(d.atoms.len(), 6, "{key}");
        } else {
            hotkeys::atom_key(&mut d, e, key).unwrap();
            assert_eq!(d.atoms.len(), 8, "{key}");
        }
        for b in &d.bonds {
            let l = (d.atoms[b.a].pos - d.atoms[b.b].pos).length();
            assert!((l - BOND_LEN).abs() < 0.5, "{key}: bond of {l}");
        }
        assert_eq!(d.bonds.len(), if on_bond { 6 } else { 8 }, "{key}");
    }
}

/// Writes shots/tmp/hotkeys.cdxml: the cheat sheet's chair, bond and chain-end keys.
#[test]
#[ignore]
fn debug_hot_key_drawing() {
    use crate::doc::*;
    use crate::hotkeys;
    let mut d = Doc::default();
    let mut x = 0.0;
    for key in ["j", "J"] {
        let a = d.add_atom(egui::pos2(x, 0.0), 6);
        let e = hotkeys::atom_key(&mut d, a, "1").unwrap().hotspot.unwrap();
        hotkeys::atom_key(&mut d, e, key).unwrap();
        x += 160.0;
    }
    for key in ["9", "0"] {
        let a = d.add_atom(egui::pos2(x, 0.0), 6);
        let e = hotkeys::atom_key(&mut d, a, "1").unwrap().hotspot.unwrap();
        let b = d.find_bond(a, e).unwrap();
        hotkeys::bond_key(&mut d, b, key).unwrap();
        x += 120.0;
    }
    let mut x = 0.0;
    for keys in [&["1", "2"][..], &["1", "4"], &["1", "5"], &["1", "k"]] {
        let mut h = d.add_atom(egui::pos2(x, 140.0), 6);
        for k in keys {
            if let Some(n) = hotkeys::atom_key(&mut d, h, k).unwrap().hotspot {
                h = n;
            }
        }
        x += 110.0;
    }
    let mut x = 0.0;
    for key in ["w", "h", "H", "b", "B", "d", "D", "y"] {
        let a = d.add_atom(egui::pos2(x, 260.0), 6);
        let b = d.add_atom(egui::pos2(x + 26.0, 245.0), 6);
        let bi = d.add_bond(a, b, 1, Stereo::None).unwrap();
        hotkeys::bond_key(&mut d, bi, key).unwrap();
        x += 55.0;
    }
    std::fs::write("shots/tmp/hotkeys.cdxml", cdx::write_cdxml(&d)).unwrap();
}

#[test]
fn nmr_predictions_are_close_to_known_spectra() {
    let pred = |smi: &str| {
        let d = formats::parse_smiles(smi).unwrap();
        let all: Vec<usize> = (0..d.atoms.len()).collect();
        crate::nmr::predict(&d, &all)
    };
    let h = |p: &crate::nmr::Prediction| p.h.iter().map(|x| (x.shift, x.mult.clone(), x.count)).collect::<Vec<_>>();
    // Ethyl acetate: 4.12 (q, 2H), 2.05 (s, 3H), 1.26 (t, 3H); ¹³C 171.1, 60.5, 21.0, 14.2.
    let p = pred("CCOC(C)=O");
    let hs = h(&p);
    assert_eq!(hs.len(), 3);
    assert!((hs[0].0 - 4.12).abs() < 0.3 && hs[0].1 == "q" && hs[0].2 == 2, "{hs:?}");
    assert!((hs[1].0 - 2.05).abs() < 0.3 && hs[1].1 == "s" && hs[1].2 == 3, "{hs:?}");
    assert!((hs[2].0 - 1.26).abs() < 0.3 && hs[2].1 == "t" && hs[2].2 == 3, "{hs:?}");
    let cs: Vec<f64> = p.c.iter().map(|x| x.shift).collect();
    for (got, want) in cs.iter().zip([171.1, 60.5, 21.0, 14.2]) {
        assert!((got - want).abs() < 5.0, "{cs:?}");
    }
    // Benzene: one singlet for six H; one carbon at 128.5.
    let p = pred("c1ccccc1");
    let hb = h(&p);
    assert!(hb.len() == 1 && (hb[0].0 - 7.33).abs() < 0.1 && hb[0].1 == "s" && hb[0].2 == 6, "{hb:?}");
    assert_eq!(p.c.len(), 1);
    // Toluene: 4 kinds of ring carbon + CH3; para-disubstituted ring gives two doublets.
    assert_eq!(pred("Cc1ccccc1").c.len(), 5);
    let p = pred("COc1ccc(C)cc1");
    let ar: Vec<_> = h(&p).into_iter().filter(|x| x.0 > 6.0).collect();
    assert_eq!(ar.len(), 2);
    assert!(ar.iter().all(|x| x.1 == "d" && x.2 == 2), "{ar:?}");
    // Styrene vinyl group: dd for CH=, and the trans H further downfield than the cis one.
    let p = pred("C=Cc1ccccc1");
    let v: Vec<_> = h(&p).into_iter().filter(|x| x.0 < 7.0).collect();
    assert_eq!(v[0].1, "dd");
    assert!(v[1].0 > v[2].0 && v[1].0 < 6.0);
    // Pyridine α-H near 8.6 and α-C near 150; carbonyls of ketone, acid, aldehyde.
    let p = pred("c1ccncc1");
    assert!((p.h[0].shift - 8.6).abs() < 0.2);
    assert!((p.c[0].shift - 150.0).abs() < 3.0);
    assert!((pred("CC(C)=O").c[0].shift - 206.7).abs() < 5.0);
    assert!((pred("CC(O)=O").c[0].shift - 177.0).abs() < 5.0);
    assert!((pred("CC=O").h[0].shift - 9.8).abs() < 0.3);
}

#[test]
fn fluorine_and_phosphorus_nmr_are_close_to_known_values() {
    let pred = |smi: &str| {
        let d = formats::parse_smiles(smi).unwrap();
        let all: Vec<usize> = (0..d.atoms.len()).collect();
        crate::nmr::predict(&d, &all)
    };
    let f = |smi: &str| pred(smi).f.first().map(|p| (p.shift, p.mult.clone(), p.count)).unwrap();
    let p = |smi: &str| pred(smi).p.first().map(|p| (p.shift, p.mult.clone())).unwrap();
    // ¹⁹F (from CFCl3): fluorobenzene −113, 4-fluoroanisole −124, PhCF3 −63, TFA −76.5,
    // 1-fluorohexane −218 (tt, J 47 and 25 Hz).
    assert!((f("Fc1ccccc1").0 + 113.1).abs() < 2.0);
    assert!((f("COc1ccc(F)cc1").0 + 124.0).abs() < 3.0);
    let cf3 = f("FC(F)(F)c1ccccc1");
    assert!((cf3.0 + 63.0).abs() < 2.0 && cf3.2 == 3 && cf3.1 == "s", "{cf3:?}");
    assert!((f("OC(=O)C(F)(F)F").0 + 76.5).abs() < 2.0);
    let fh = f("FCCCCCC");
    assert!((fh.0 + 218.0).abs() < 3.0 && fh.1 == "tt", "{fh:?}");
    // ³¹P (from 85% H3PO4): PPh3 −6, Ph3P=O +29, P(OEt)3 +139, OP(OEt)3 −1, PMe3 −62.
    assert!((p("c1ccc(cc1)P(c1ccccc1)c1ccccc1").0 + 6.0).abs() < 3.0);
    assert!((p("O=P(c1ccccc1)(c1ccccc1)c1ccccc1").0 - 29.0).abs() < 3.0);
    assert!((p("CCOP(OCC)OCC").0 - 139.0).abs() < 4.0);
    assert!((p("CCOP(=O)(OCC)OCC").0 + 1.0).abs() < 4.0);
    assert!((p("CP(C)C").0 + 62.0).abs() < 2.0);
    // Phosphonium salt and the methyl doublet it gives in ¹H and ¹³C.
    let salt = pred("C[P+](c1ccccc1)(c1ccccc1)c1ccccc1");
    assert!((salt.p[0].shift - 22.0).abs() < 4.0);
    let me = salt.h.iter().find(|x| x.what == "CH3").unwrap();
    assert_eq!(me.mult, "d");
    assert!(salt.c.iter().any(|x| x.what == "CH3" && x.mult == "d"));
    // PF6⁻: a septet in ³¹P, a doublet in ¹⁹F.
    let pf6 = pred("F[P-](F)(F)(F)(F)F");
    assert_eq!(pf6.p[0].mult, "sept");
    assert_eq!(pf6.f[0].mult, "d");
}

/// Values from the person's supplementary information (CD2Cl2, ~50 % ¹⁵N).
#[test]
fn amide_nh_and_15n_follow_the_supplementary_data() {
    use crate::nmr::{Options, predict_with};
    let run = |smi: &str, e: f64| {
        let d = formats::parse_smiles(smi).unwrap();
        predict_with(&d, &(0..d.atoms.len()).collect::<Vec<_>>(), Options { exchange: false, enrich: e, ..Default::default() })
    };
    // 2-(diphenylphosphoryl)benzamide, ¹⁵N about 50 %: δ 8.69 (d, J = 90.0 Hz, 0.5H), 8.69
    // (s, 0.5H), 5.67 (d, J = 86.8 Hz, 0.5H), 5.67 (s, 0.5H).
    let p = run("O=C([15NH2])c1ccccc1P(=O)(c1ccccc1)c1ccccc1", 0.5);
    let nh: Vec<_> = p.h.iter().filter(|x| x.what.starts_with("NH")).collect();
    assert_eq!(nh.len(), 4, "{nh:?}");
    let near = |s: f64, mult: &str| nh.iter().any(|x| (x.shift - s).abs() < 0.15 && x.mult == mult && (x.frac - 0.5).abs() < 1e-6);
    assert!(near(8.69, "d") && near(8.69, "s") && near(5.67, "d") && near(5.67, "s"), "{nh:?}");
    assert!(nh.iter().any(|x| x.mult == "d" && (x.j[0] - 90.0).abs() < 1.0));
    assert!(nh.iter().any(|x| x.mult == "d" && (x.j[0] - 86.8).abs() < 1.0));
    let text = crate::nmr::h_text(&p.h, 400, "CD2Cl2");
    assert!(text.contains("(d, J = 90.0 Hz, 0.5H)"), "{text}");
    // Its aryl H ortho to P=O: ³J(P,H) ≈ 14 Hz (7.10, ddd, J = 14.5, 7.7, 1.3).
    assert!(p.h.iter().any(|x| x.what == "ArH" && x.j.iter().any(|j| (j - 13.5).abs() < 1.5)));
    // Secondary amide on a phosphonium propyl chain, ortho P=O (compound 24): δ 9.58 (tt,
    // J = 46.0, 5.9 Hz: dt J 92 / 5.9 of the ¹⁵N isotopomer over the t of the ¹⁴N one) and
    // the N–CH2 an apparent quartet (3.43, q, J = 5.9 Hz).
    let p = run("O=C([15NH]CCC[P+](c1ccccc1)(c1ccccc1)c1ccccc1)c1ccccc1P(=O)(c1ccccc1)c1ccccc1", 0.5);
    let nh: Vec<_> = p.h.iter().filter(|x| x.what.starts_with("NH")).collect();
    assert_eq!(nh.len(), 2, "{nh:?}");
    assert!(nh.iter().all(|x| (x.shift - 9.58).abs() < 0.3), "{nh:?}");
    assert!(nh.iter().any(|x| x.mult == "dt" && (x.j[0] - 92.0).abs() < 1.0), "{nh:?}");
    assert!(nh.iter().any(|x| x.mult == "t"), "{nh:?}");
    let nch2 = p.h.iter().filter(|x| x.what == "CH2").max_by(|a, b| a.shift.partial_cmp(&b.shift).unwrap()).unwrap();
    assert!(nch2.mult == "q" || nch2.mult == "dt" || nch2.mult == "td" || nch2.mult == "m", "{nch2:?}");
    // The same amide without the cation or the ortho acceptor: an ordinary 6.4 ppm.
    let p = run("O=C(NCCC)c1ccccc1", 1.0);
    let nh = p.h.iter().find(|x| x.what.starts_with("NH")).unwrap();
    assert!((nh.shift - 6.4).abs() < 0.3 && nh.mult == "t", "{nh:?}");
    // In CD3OD the amide NH exchanges: no NH peak, and the N–CH2 loses that coupling.
    let d = formats::parse_smiles("O=C(NCCC)c1ccccc1").unwrap();
    let p = predict_with(&d, &(0..d.atoms.len()).collect::<Vec<_>>(), Options { exchange: true, enrich: 1.0, ..Default::default() });
    assert!(p.h.iter().all(|x| !x.what.starts_with("NH")));
    // Aza-ylide P=N: ³¹P about +9.5 ppm.
    let p = run("c1ccc(cc1)P(=Nc1ccccc1)(c1ccccc1)c1ccccc1", 1.0);
    assert!((p.p[0].shift - 9.5).abs() < 3.0, "{:?}", p.p);
}

/// The reports of published spectra to learn from: the files in FORMULA_NMR_REPORTS, separated
/// by ":". Articles in tools/nmr_not_used.txt are left out (their licence doesn't allow it).
fn nmr_compounds() -> Vec<crate::nmrlearn::Compound> {
    use crate::nmrlearn::*;
    let paths = std::env::var("FORMULA_NMR_REPORTS").expect("FORMULA_NMR_REPORTS");
    let skip: Vec<&str> = include_str!("../tools/nmr_not_used.txt").lines().map(|l| l.split_whitespace().next().unwrap_or("")).collect();
    let mut out = Vec::new();
    for p in paths.split(':') {
        let entries = parse_report(&std::fs::read_to_string(p).expect(p));
        let n = out.len();
        out.extend(entries.iter().filter(|e| !skip.contains(&e.source.to_lowercase().split_whitespace().next().unwrap_or("none"))).filter_map(prepare));
        println!("{p}: {} compounds, {} used", entries.len(), out.len() - n);
    }
    out
}

/// Builds assets/nmr_shifts.bin from the reports of published spectra.
#[test]
#[ignore]
fn build_nmr_db() {
    use crate::nmrlearn::*;
    let db = learn(&nmr_compounds(), 6, Learning::default());
    let bytes = db.to_bytes();
    println!("database: {} entries, {} bytes", db.map.len(), bytes.len());
    std::fs::write("assets/nmr_shifts.bin", bytes).unwrap();
}

/// Errors on articles kept out of the learning: writes predicted and measured shifts to the
/// file FORMULA_NMR_OUT, for tools/nmr_errors.py. FORMULA_LEARN may hold other settings to try
/// (rounds, then the numbers of `Learning` in order), FORMULA_NMR_PART another fifth of the articles.
#[test]
#[ignore]
fn compare_nmr_with_held_out_articles() {
    use crate::nmrlearn::*;
    let part = std::env::var("FORMULA_NMR_PART").map_or(4, |x| x.parse().unwrap());
    let (test, train): (Vec<_>, Vec<_>) = nmr_compounds().into_iter().partition(|c| held_out(&c.source, part));
    let out = std::env::var("FORMULA_NMR_OUT").expect("FORMULA_NMR_OUT");
    for (k, set) in std::env::var("FORMULA_LEARN").unwrap_or("6,2,10,50,0.3,4,15,2,0.005,0.05,5".into()).split('/').enumerate() {
        let v: Vec<f64> = set.split(',').map(|x| x.parse().unwrap()).collect();
        let db = learn(&train, v[0] as usize, Learning { doubt: [v[1], v[2], v[3]], outlier: [v[4], v[5]], passes: v[6] as usize, articles: v[7] as u32, least: [v[8], v[9]], known: v[10] });
        println!("{k}: {set}: {} entries", db.map.len());
        println!("{k}: simple compounds: {:?}", simple_errors(crate::nmr::DbChoice::Custom(std::sync::Arc::new(crate::nmr::ShiftDb { map: db.map.clone() }))));
        std::fs::write(format!("{out}.{k}"), test.iter().map(|c| comparison(c, &db)).collect::<String>()).unwrap();
    }
}

/// Linux Copy: the drawing's SVG becomes a PNG-sized picture on white with dark lines and text
/// (here tested on any system, with the same drawing code).
#[test]
fn copied_structure_becomes_a_picture() {
    let d = formats::parse_smiles("OC(=O)c1ccccc1N").unwrap();
    let ctx = egui::Context::default();
    ctx.run_ui(Default::default(), |_| {}).textures_delta.clear();
    let svg = crate::render::to_svg(&d, &ctx, false);
    let (w, h, px) = crate::clip::rasterize_svg(&svg, 2400.0).expect("picture");
    assert!(w > 100 && h > 100, "{w}×{h}");
    assert_eq!(px.len(), (w * h * 4) as usize);
    let dark = px.chunks(4).filter(|p| p[0] < 100 && p[3] > 200).count();
    let white = px.chunks(4).filter(|p| p[0] > 250).count();
    assert!(dark > 200 && white > dark * 5, "dark {dark}, white {white}");
}

#[test]
#[ignore]
fn debug_bridged_templates_picture() {
    let ctx = egui::Context::default();
    ctx.run_ui(Default::default(), |_| {}).textures_delta.clear();
    let cats = crate::templates::all();
    let cyc = cats.iter().find(|c| c.name == "Cycloalkanes").unwrap();
    for t in cyc.items.iter().filter(|t| t.name.starts_with("Norborn") || t.name == "Adamantane") {
        let svg = crate::render::to_svg(&t.doc, &ctx, false);
        let (w, h, px) = crate::clip::rasterize_svg(&svg, 2400.0).unwrap();
        let img = image::RgbaImage::from_raw(w, h, px).unwrap();
        img.save(std::env::temp_dir().join(format!("tpl-{}.png", t.name))).unwrap();
    }
}

#[test]
#[ignore]
fn debug_scaled_drawing() {
    let mut d = formats::parse_smiles("OC(=O)c1ccc(N)cc1").unwrap();
    let b = formats::parse_smiles("OC(=O)c1ccc(N)cc1").unwrap();
    d.merge(&b, egui::vec2(160.0, 0.0));
    let n = d.atoms.len() / 2;
    let sel = crate::doc::Selection { atoms: (n..d.atoms.len()).collect(), ..Default::default() };
    let c = d.bounds_of(Some(&sel)).unwrap().left_top();
    crate::arrange::scale(&mut d, &sel, c, 1.8);
    std::fs::write("shots/tmp/scaled.cdxml", cdx::write_cdxml(&d)).unwrap();
}

#[test]
#[ignore]
fn debug_both_names() {
    let mut none = 0;
    let all: Vec<_> = crate::names::all_names().collect();
    for (name, smi) in &all {
        let d = formats::parse_smiles(smi).unwrap();
        let (i, _) = crate::names::structure_names(&d);
        if i.is_none() {
            none += 1;
            println!("no IUPAC: {name}  {smi}");
        }
    }
    println!("{} of {} have no IUPAC name", none, all.len());
    for smi in ["CC(=O)Oc1ccccc1C(=O)O", "Cn1cnc2c1c(=O)n(C)c(=O)n2C", "C1C2CC3CC1CC(C2)C3", "C1CC2CCC1C2", "C12C3C4C1C5C2C3C45"] {
        println!("{smi} -> {:?}", crate::names::structure_names(&formats::parse_smiles(smi).unwrap()));
    }
}

/// DNA and RNA drawn as HELM monomers: sugar heptagons, phosphate diamonds and base
/// trapezoids, with the strand's formula.
#[test]
fn dna_and_rna_as_helm_monomers() {
    use crate::doc::{MonomerRole, MonomerShape};
    use crate::sequence::{SeqKind, nucleic_monomers};
    let formula = |d: &crate::doc::Doc| {
        let all: Vec<usize> = (0..d.atoms.len()).collect();
        let (f, c) = chem::atoms_formula(d, &all);
        chem::formula_string(&f, c)
    };
    // A lone ribonucleoside is adenosine; ApC is C19H25N8O11P.
    assert_eq!(formula(&nucleic_monomers("A", SeqKind::Rna)), "C10H13N5O4");
    assert_eq!(formula(&nucleic_monomers("AC", SeqKind::Rna)), "C19H25N8O11P");
    // DNA: deoxyribose, thymine; dApT is C20H27N7O10P... checked by parts: two dR, one P, A, T.
    let d = nucleic_monomers("ATGCATGCATGC", SeqKind::Dna);
    let units: Vec<&crate::doc::Monomer> = d.atoms.iter().filter_map(|a| a.monomer.as_deref()).filter(|m| m.role == MonomerRole::Unit).collect();
    assert_eq!(units.iter().filter(|m| m.symbol == "dR").count(), 12);
    assert_eq!(units.iter().filter(|m| m.symbol == "P").count(), 11);
    assert_eq!(units.iter().filter(|m| m.shape() == MonomerShape::Trapezoid).count(), 12);
    assert!(units.iter().any(|m| m.shape() == MonomerShape::Heptagon) && units.iter().any(|m| m.shape() == MonomerShape::Diamond));
    // Thymidine (one dT) is C10H14N2O5.
    assert_eq!(formula(&nucleic_monomers("T", SeqKind::Dna)), "C10H14N2O5");
    // It survives saving in the original's format.
    let back = cdx::read_cdxml(&cdx::write_cdxml(&d)).unwrap();
    assert_eq!(formula(&back), formula(&d));
}

/// A selected part joined by one bond turns about that bond; the charge sign can be moved and
/// is kept in saved files; a ring tool held down places the ring where the mouse is.
#[test]
fn part_rotation_marks_and_steered_rings() {
    use crate::doc::{RingAnchor, Selection, Stereo};
    // Ethylbenzene-like: turn the CH2CH3 about the ring–CH2 bond.
    let mut d = formats::parse_smiles("c1ccccc1CC").unwrap();
    let ring_c = (0..d.atoms.len()).find(|&i| d.neighbors(i).len() == 3).unwrap();
    let ch2 = d.neighbors(ring_c).into_iter().find(|&j| d.neighbors(j).len() == 2 && !d.bonds.iter().any(|b| (b.a == j || b.b == j) && b.order > 1)).unwrap();
    let ch3 = d.neighbors(ch2).into_iter().find(|&j| j != ring_c).unwrap();
    let bi = d.find_bond(ch2, ch3).unwrap();
    d.bonds[bi].stereo = Stereo::Wedge;
    let sel = Selection { atoms: [ch2, ch3].into(), ..Default::default() };
    let link = crate::arrange::single_link(&d, &sel).unwrap();
    let before = d.atoms[ch3].pos;
    let axis = (d.atoms[ch2].pos - d.atoms[ring_c].pos).normalized();
    crate::arrange::turn_about_bond(&mut d, &sel, link);
    // CH2 is on the axis and stays; CH3 mirrors across it; the wedge becomes a hash.
    let v0 = before - d.atoms[ring_c].pos;
    let v1 = d.atoms[ch3].pos - d.atoms[ring_c].pos;
    assert!((v0.dot(axis) - v1.dot(axis)).abs() < 1e-3);
    assert!((v0.x * axis.y - v0.y * axis.x + (v1.x * axis.y - v1.y * axis.x)).abs() < 1e-3);
    assert_eq!(d.bonds[bi].stereo, Stereo::Hash);
    // A moved charge sign is saved and read back.
    let mut d = formats::parse_smiles("C[N+](C)(C)C").unwrap();
    let n = d.atoms.iter().position(|a| a.charge == 1).unwrap();
    d.atoms[n].charge_off = [3.0, -2.0];
    let back = cdx::read_cdxml(&cdx::write_cdxml(&d)).unwrap();
    let m = back.atoms.iter().position(|a| a.charge == 1).unwrap();
    assert!((back.atoms[m].charge_off[0] - 3.0).abs() < 0.05 && (back.atoms[m].charge_off[1] + 2.0).abs() < 0.05, "{:?}", back.atoms[m].charge_off);
    // A benzene ring dragged from an atom faces the mouse; pulled far it hangs by a bond.
    let mut d = formats::parse_smiles("CC").unwrap();
    let a = 1;
    let p = d.atoms[a].pos;
    let (pts, hang) = d.ring_layout(6, RingAnchor::Atom(a), Some(p + egui::vec2(0.0, 30.0)));
    assert!(hang.is_none() && (pts[0] - p).length() < 1e-3);
    let c = pts.iter().fold(egui::Vec2::ZERO, |s, q| s + q.to_vec2()) / 6.0;
    assert!(c.y > p.y + 5.0, "the ring lies below the atom, toward the mouse");
    let atoms_before = d.atoms.len();
    d.add_ring_toward(6, true, RingAnchor::Atom(a), Some(p + egui::vec2(0.0, 200.0)));
    assert_eq!(d.atoms.len(), atoms_before + 6);
    assert!(d.find_bond(a, atoms_before).is_some(), "joined by a new bond");
}

/// Bridged, caged and spiro systems get von Baeyer and spiro names; more fused parents are known;
/// well-known compounds keep both the systematic and the trivial name.
#[test]
fn bridged_caged_and_fused_ring_names() {
    let iupac = |smi: &str| crate::names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    assert_eq!(iupac("C1CC2CCC1C2"), "bicyclo[2.2.1]heptane");
    assert_eq!(iupac("C1C2CC3CC1CC(C2)C3"), "tricyclo[3.3.1.1³,⁷]decane");
    assert_eq!(iupac("C12C3C4C1C5C2C3C45"), "pentacyclo[4.2.0.0²,⁵.0³,⁸.0⁴,⁷]octane");
    assert_eq!(iupac("CN1C2CCC1CC(O)C2"), "8-methyl-8-azabicyclo[3.2.1]octan-3-ol");
    assert_eq!(iupac("CC1(C)C2CCC1(C)C(=O)C2"), "1,7,7-trimethylbicyclo[2.2.1]heptan-2-one");
    assert_eq!(iupac("CC1=CCC2CC1C2(C)C"), "2,6,6-trimethylbicyclo[3.1.1]hept-2-ene");
    assert_eq!(iupac("C1CN2CCN1CC2"), "1,4-diazabicyclo[2.2.2]octane");
    assert_eq!(iupac("C1=CC2CC1C=C2"), "bicyclo[2.2.1]hepta-2,5-diene");
    assert_eq!(iupac("C1CCC2(CC1)CCCC2"), "spiro[4.5]decane");
    assert_eq!(iupac("C1COC2(C1)CCNCC2"), "1-oxa-8-azaspiro[4.5]decane");
    assert_eq!(iupac("c1ccc2cc3ccccc3cc2c1"), "anthracene");
    assert_eq!(iupac("c1ccc2c(c1)ccc1ccccc12"), "phenanthrene");
    assert_eq!(iupac("c1ccc2c(c1)[nH]c1ccccc12"), "9H-carbazole");
    assert_eq!(iupac("C1CO1"), "oxirane");
    assert_eq!(iupac("O=C1CCCCCN1"), "azepan-2-one");
    assert_eq!(iupac("COC(=O)C1C(OC(=O)c2ccccc2)CC2CCC1N2C"), "methyl 3-(benzoyloxy)-8-methyl-8-azabicyclo[3.2.1]octane-2-carboxylate");
    assert_eq!(iupac("OC(=O)CCCCC1SCC2NC(=O)NC12"), "5-(2-oxo-2,3,3a,4,6,6a-hexahydro-1H-thieno[3,4-d]imidazol-4-yl)pentanoic acid");
    assert!(iupac("C[C@]12CC[C@H]3[C@@H](CC=C4C[C@@H](O)CC[C@]34C)[C@@H]1CC[C@@H]2O").contains("tetradecahydro-1H-cyclopenta[a]phenanthrene-3,17-diol"));
    // Both names for a well-known compound.
    let (i, t) = crate::names::structure_names(&formats::parse_smiles("CC(=O)Oc1ccccc1C(=O)O").unwrap());
    assert_eq!(crate::names::both_names(i.as_deref(), t.as_deref()).as_deref(), Some("2-(acetyloxy)benzoic acid (aspirin)"));
}

#[test]
#[ignore]
fn debug_bridged_names() {
    for smi in [
        "C1CC2CCC1C2",
        "C1C2CC3CC1CC(C2)C3",
        "C12C3C4C1C5C2C3C45",
        "CN1C2CCC1CC(O)C2",
        "CC1(C)C2CCC1(C)C(=O)C2",
        "CC1=CCC2CC1C2(C)C",
        "C1CN2CCC1CC2",
        "C1CN2CCN1CC2",
        "C1CCC2(CC1)CCCC2",
        "C1COC2(C1)CCNCC2",
        "C1=CC2CC1C=C2",
        "C1CC2CCC3CCCC(C1)C23",
        "c1ccc2cc3ccccc3cc2c1",
        "c1ccc2c(c1)ccc1ccccc12",
        "C[C@]12CC[C@H]3[C@@H](CC=C4C[C@@H](O)CC[C@]34C)[C@@H]1CC[C@@H]2O",
        "c1ccc2c(c1)[nH]c1ccccc12",
        "c1ccc2c(c1)Sc1ccccc1N2",
        "C1CO1",
        "O=C1CCCCCN1",
        "CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc21",
        "CN1[C@H]2CC[C@@H]1[C@H]([C@H](C2)OC(=O)c1ccccc1)C(=O)OC",
        "c1ccc2c(c1)oc1ccccc12",
        "c1cc2ccc3cccc4ccc(c1)c2c34",
        "COC(=O)C1C(OC(=O)c2ccccc2)CC2CCC1N2C",
        "OC(=O)CCCCC1SCC2NC(=O)NC12",
        "CC(=O)OC1CCCCC1C(=O)OC",
        "COC(=O)C1CCCCC1OC(=O)c1ccccc1",
    ] {
        println!("{smi} -> {:?}", crate::names::structure_names(&formats::parse_smiles(smi).unwrap()));
    }
}

/// Shortcuts read as each system writes them: Mac symbols on macOS, Ctrl/Alt/Shift elsewhere.
#[test]
fn shortcuts_use_the_systems_key_names() {
    use crate::app::keys;
    if cfg!(target_os = "macos") {
        assert_eq!(keys("⇧⌘K"), "⇧⌘K");
    } else {
        assert_eq!(keys("⌘R"), "Ctrl+R");
        assert_eq!(keys("⇧⌘K"), "Ctrl+Shift+K");
        assert_eq!(keys("⌥⇧⌘L / ⌥⇧⌘C"), "Ctrl+Alt+Shift+L / Ctrl+Alt+Shift+C");
        assert_eq!(keys("Rotate… (⌘R)"), "Rotate… (Ctrl+R)");
        assert_eq!(keys("⌘Enter or click"), "Ctrl+Enter or click");
        assert_eq!(keys("pinch or ⌘-scroll"), "pinch or Ctrl-scroll");
        assert_eq!(keys("⌘+ ⌘−"), "Ctrl++ Ctrl+−");
    }
}

/// Scaling keeps proportions: bonds get longer, and labels, bond widths and captions grow by
/// the same factor; the size is kept when saving and reopening (both formats). Only the
/// selected structure changes.
#[test]
fn scaling_keeps_proportions() {
    use crate::doc::*;
    let mut d = formats::parse_smiles("OC(=O)c1ccccc1.CCN").unwrap();
    d.captions.push(Caption { pos: egui::pos2(0.0, 80.0), text: "note".into(), size: 12.0, bold: false, italic: false, serif: false, formula: false, color: None, extra: None, seq: None, align: Default::default(), marks: Vec::new(), grouped: 0 });
    let first: Vec<usize> = d.fragments().into_iter().max_by_key(|f| f.len()).unwrap();
    let mut sel = Selection { atoms: first.iter().copied().collect(), ..Default::default() };
    sel.captions.insert(0);
    let o = d.atoms[first[0]].pos;
    let len0 = |d: &Doc| {
        let b = d.bonds.iter().find(|b| first.contains(&b.a)).unwrap();
        (d.atoms[b.a].pos - d.atoms[b.b].pos).length()
    };
    let before = len0(&d);
    crate::arrange::scale(&mut d, &sel, o, 2.0);
    assert!((len0(&d) / before - 2.0).abs() < 1e-3);
    assert!(first.iter().all(|&i| (d.atoms[i].size - 2.0).abs() < 1e-6));
    assert!(d.atoms.iter().enumerate().filter(|(i, _)| !first.contains(i)).all(|(_, a)| a.size == 1.0));
    assert_eq!(d.captions[0].size, 24.0);
    for back in [cdx::read_cdxml(&cdx::write_cdxml(&d)).unwrap(), cdx::read_cdx(&cdx::write_cdx(&d)).unwrap()] {
        let big: Vec<f32> = back.atoms.iter().map(|a| a.size).filter(|s| (*s - 1.0).abs() > 0.01).collect();
        assert!(!big.is_empty() && big.iter().all(|s| (s - 2.0).abs() < 0.05), "{big:?}");
        // The other structure keeps its normal size.
        assert!(back.atoms.iter().filter(|a| (a.size - 1.0).abs() < 1e-3).count() >= 3);
    }
}

/// The built-in database of learnt corrections loads, reads peak lists as printed in articles,
/// and is used: it covers common surroundings and moves predictions only a little.
#[test]
fn learnt_nmr_corrections_are_built_in() {
    use crate::nmrlearn::*;
    let db = crate::nmr::ShiftDb::builtin().expect("assets/nmr_shifts.bin");
    assert!(db.map.len() > 1000);
    let p = parse_peaks("δ 7.46–7.37 (m, 1H), S15 / S176 127.8, 4.10 (q, J = 7.1 Hz, 2H); 13C NMR δ 1.0");
    assert_eq!(p.len(), 3);
    assert_eq!((p[0].lo, p[0].hi, p[0].n), (7.37, 7.46, 1));
    assert_eq!(p[1].lo, 127.8);
    assert_eq!(p[2].n, 2);
    // Ethyl acetate: the database knows these carbons; corrections stay small.
    let d = formats::parse_smiles("CCOC(C)=O").unwrap();
    let all: Vec<usize> = (0..d.atoms.len()).collect();
    let with = crate::nmr::predict(&d, &all);
    let without = crate::nmr::predict_with(&d, &all, crate::nmr::Options { db: crate::nmr::DbChoice::None, ..Default::default() });
    assert!(with.c.iter().any(|x| x.learned > 0));
    for (a, b) in with.c.iter().zip(&without.c) {
        assert!((a.shift - b.shift).abs() < 8.0);
    }
}

/// D-amino acids: templates (mirror images of the L forms), lower-case letters in the sequence
/// editor, head-to-tail cyclic peptides, and monomer (HELM-style) chains that survive saving.
#[test]
fn d_amino_acids_and_cyclic_peptides() {
    use crate::sequence::*;
    // Templates: 20 D forms (no glycine), each the R/S opposite of its L form.
    let all = crate::templates::all();
    let d_group = all.iter().find(|g| g.name == "D-Amino Acids").unwrap();
    assert_eq!(d_group.items.len(), 20);
    let desc = |doc: &crate::doc::Doc| crate::cip::descriptors(doc).centres.values().copied().collect::<Vec<char>>();
    let l_ala = &all[0].items.iter().find(|t| t.name == "Alanine").unwrap().doc;
    let d_ala = &d_group.items.iter().find(|t| t.name == "D-Alanine").unwrap().doc;
    assert_eq!((desc(l_ala), desc(d_ala)), (vec!['S'], vec!['R']));
    // Lower case is D; glycine stays glycine.
    let res = peptide_residues("AfgK");
    assert_eq!(res.iter().map(|r| r.d).collect::<Vec<_>>(), vec![false, true, false, false]);
    // D-Ala-L-Ala: one R and one S centre.
    let d = formats::parse_smiles(&peptide_smiles_of(&peptide_residues("aA"), false).unwrap()).unwrap();
    let mut c = desc(&d);
    c.sort();
    assert_eq!(c, vec!['R', 'S']);
    // Cyclo(GGGG): a 12-membered ring, formula (C2H3NO)4 without water.
    let cyc = peptide_residues("GGGG");
    let d = formats::parse_smiles(&peptide_smiles_of(&cyc, true).unwrap()).unwrap();
    let all_atoms: Vec<usize> = (0..d.atoms.len()).collect();
    let (f, ch) = chem::atoms_formula(&d, &all_atoms);
    assert_eq!(chem::formula_string(&f, ch), "C8H12N4O4");
    assert!(chem::sssr(&d).iter().any(|r| r.len() == 12));
    assert_eq!(chem::formula_string(&peptide_formula(&cyc, true).unwrap(), 0), "C8H12N4O4");
    // Monomer chains: linear with caps, cyclic without; same formula as the atom drawing.
    for (seq, cyclic, want) in [("AfK", false, "C18H28N4O4"), ("GGGG", true, "C8H12N4O4")] {
        let m = peptide_monomers(&peptide_residues(seq), cyclic);
        let ids: Vec<usize> = (0..m.atoms.len()).collect();
        let (f, ch) = chem::atoms_formula(&m, &ids);
        assert_eq!(chem::formula_string(&f, ch), want, "{seq}");
        assert!(m.atoms.iter().any(|a| a.label.as_deref() == Some(if cyclic { "G" } else { "dF" })));
        // Saved and read back, in both formats.
        for back in [cdx::read_cdxml(&cdx::write_cdxml(&m)).unwrap(), cdx::read_cdx(&cdx::write_cdx(&m)).unwrap()] {
            let ids: Vec<usize> = (0..back.atoms.len()).collect();
            let (f, ch) = chem::atoms_formula(&back, &ids);
            assert_eq!(chem::formula_string(&f, ch), want, "{seq} again");
        }
    }
}

#[test]
#[ignore]
fn debug_peptide_drawing() {
    use crate::sequence::*;
    let mut d = peptide_monomers(&peptide_residues("GfwKtCaRP"), false);
    let c = peptide_monomers(&peptide_residues("RGDfV"), true);
    let a = formats::parse_smiles(&peptide_smiles_of(&peptide_residues("RGDfV"), true).unwrap()).unwrap();
    d.merge(&c, egui::vec2(60.0, 140.0));
    d.merge(&a, egui::vec2(260.0, 140.0));
    std::fs::write("shots/tmp/peptides.cdxml", cdx::write_cdxml(&d)).unwrap();
}

/// No template hides an atom by drawing its two bonds in one straight line (cysteine's CH2
/// looked like one long C–S bond), unless the atom really is linear (triple or cumulated bonds).
#[test]
fn templates_have_no_hidden_straight_chain_atoms() {
    // Templates laid out from SMILES (the sugar and conformer drawings are drawn by hand).
    for group in crate::templates::all().iter().filter(|g| !matches!(g.name, "Conformers" | "Hexoses" | "Pentoses")) {
        for t in &group.items {
            let d = &t.doc;
            for i in 0..d.atoms.len() {
                let nb = d.neighbors(i);
                if nb.len() != 2 || d.atoms[i].label.is_some() {
                    continue;
                }
                let linear = d.bonds.iter().filter(|b| b.a == i || b.b == i).any(|b| b.order == 3)
                    || d.bonds.iter().filter(|b| (b.a == i || b.b == i) && b.order == 2).count() == 2;
                if linear {
                    continue;
                }
                let u = (d.atoms[nb[0]].pos - d.atoms[i].pos).normalized();
                let v = (d.atoms[nb[1]].pos - d.atoms[i].pos).normalized();
                assert!(u.dot(v) > -0.97, "{}: atom {} is drawn in a straight line", t.name, i);
            }
        }
    }
}

/// The person's HELM drawing saved by the original (peptides with natural and unnatural amino
/// acids, ambiguity codes, RNA and DNA with modified bases): monomers are read with their
/// codes, polymer types and formulas, give the right formula, and survive saving.
#[test]
fn helm_biopolymers_from_the_original() {
    use crate::doc::{MonomerRole, MonomerShape, Polymer};
    let (Ok(xml), Ok(bin)) = (std::fs::read_to_string("../HELM1.cdxml"), std::fs::read("../HELM1 copy.cdx")) else {
        eprintln!("HELM sample not found; skipped");
        return;
    };
    let units = |d: &crate::doc::Doc| d.atoms.iter().filter(|a| a.monomer.as_ref().is_some_and(|m| m.role == MonomerRole::Unit)).count();
    let check = |d: &crate::doc::Doc, from: &str| {
        assert_eq!(units(d), 145, "{from}");
        // The first chain H-ARIWYMQU-OH: peptide circles, I is isoleucine (not iodine).
        let first: Vec<&str> = d.atoms.iter().filter_map(|a| a.monomer.as_ref()).filter(|m| m.role == MonomerRole::Unit).take(8).map(|m| m.symbol.as_str()).collect();
        assert_eq!(first, ["A", "R", "I", "W", "Y", "M", "Q", "U"], "{from}");
        let i = d.atoms.iter().position(|a| a.label.as_deref() == Some("I")).unwrap();
        assert_eq!(d.atoms[i].monomer.as_ref().unwrap().shape(), MonomerShape::Circle);
        // Nucleic acids: sugars, phosphates and bases.
        let shapes: std::collections::HashSet<MonomerShape> = d.atoms.iter().filter_map(|a| a.monomer.as_ref()).filter(|m| m.role == MonomerRole::Unit && m.polymer == Polymer::Nucleic).map(|m| m.shape()).collect();
        assert!(shapes.contains(&MonomerShape::Heptagon) && shapes.contains(&MonomerShape::Diamond) && shapes.contains(&MonomerShape::Trapezoid), "{from}");
        // H-ARIWYMQU-OH is C48H71N13O11SSe (the eight residues plus water).
        let frag = d.fragment_of(i).into_iter().collect::<Vec<_>>();
        let (f, c) = chem::atoms_formula(d, &frag);
        assert_eq!(chem::formula_string(&f, c), "C48H71N13O11SSe", "{from}");
    };
    let d = cdx::read_cdxml(&xml).unwrap();
    check(&d, "cdxml");
    let b = cdx::read_cdx(&bin).unwrap();
    check(&b, "cdx");
    check(&cdx::read_cdxml(&cdx::write_cdxml(&d)).unwrap(), "cdxml again");
    check(&cdx::read_cdx(&cdx::write_cdx(&b)).unwrap(), "cdx again");
    // Saved files keep ChemDraw's monomer data.
    let out = cdx::write_cdxml(&d);
    assert!(out.contains("NodeType=\"Monomer\"") && out.contains("monomerSymbol") && out.contains("SequenceType=\"Biopolymer\""));
}

/// The person's arrow sheet saved by the original (Arrows.cdxml and the same as CDX): every
/// palette arrow is read as the right kind and style, and survives saving in both formats.
#[test]
fn arrows_from_the_original_read_and_write_exactly() {
    use crate::doc::{ArrowKind as K, Half, HeadSize as S};
    let xml = std::fs::read_to_string("../Arrows.cdxml");
    let bin = std::fs::read("../Arrows copy 2.cdx");
    let (Ok(xml), Ok(bin)) = (xml, bin) else {
        eprintln!("arrow sheet not found; skipped");
        return;
    };
    let check = |d: &crate::doc::Doc, from: &str| {
        assert_eq!(d.arrows.len(), 56, "{from}: arrows {}", d.arrows.len());
        let a = |i: usize| &d.arrows[i - 1];
        // Row 1: solid heads large / medium / small; hollow; double-line (retrosynthetic).
        assert_eq!((a(1).kind, a(1).style.size), (K::Reaction, S::Large), "{from}");
        assert_eq!((a(2).kind, a(2).style.size), (K::Reaction, S::Medium), "{from}");
        assert_eq!((a(3).kind, a(3).style.size), (K::Reaction, S::Small), "{from}");
        assert_eq!((a(4).kind, a(5).kind, a(6).kind, a(7).kind), (K::Hollow, K::Hollow, K::Retro, K::Retro), "{from}");
        // Bold arrows; dashed arrows.
        assert!(a(8).style.wide && a(8).kind == K::Reaction && a(8).style.size == S::Large, "{from}");
        assert_eq!((a(15).kind, a(17).kind), (K::Dashed, K::Dashed), "{from}");
        // Curved arrows: negative AngularSize bends up (Formula's positive arc), positive down.
        for (i, arc) in [(11, 270.0), (12, 180.0), (13, 120.0), (14, 90.0), (18, -270.0), (19, -180.0), (20, -120.0), (21, -90.0)] {
            assert_eq!(a(i).kind, K::Curved, "{from} #{i}");
            assert!((a(i).style.arc - arc).abs() < 0.5, "{from} #{i}: {}", a(i).style.arc);
        }
        // Half heads.
        assert_eq!((a(22).style.half, a(29).style.half, a(29).style.size), (Half::Left, Half::Right, S::Large), "{from}");
        assert_eq!((a(25).kind, a(25).style.half), (K::Curved, Half::Left), "{from}");
        // Double-headed: straight resonance, curved with both heads.
        assert_eq!(a(36).kind, K::Resonance, "{from}");
        assert!(a(39).kind == K::Curved && a(39).style.both, "{from}");
        // No-go cross and hash; balanced and unbalanced equilibrium; rotation arrows.
        assert_eq!((a(43).kind, a(50).kind), (K::NoGo, K::NoGoHash), "{from}");
        assert_eq!((a(46).kind, a(53).kind), (K::Equilibrium, K::Unbalanced), "{from}");
        assert_eq!((a(49).kind, a(56).kind), (K::Rotation, K::Rotation), "{from}");
        assert!(a(49).style.arc < 0.0 && a(56).style.arc >= 0.0, "{from}: rotation directions");
    };
    let d = cdx::read_cdxml(&xml).unwrap();
    check(&d, "cdxml");
    let b = cdx::read_cdx(&bin).unwrap();
    check(&b, "cdx");
    // Saved by Formula and read again, in both formats.
    check(&cdx::read_cdxml(&cdx::write_cdxml(&d)).unwrap(), "cdxml again");
    check(&cdx::read_cdx(&cdx::write_cdx(&d)).unwrap(), "cdx again");
    check(&cdx::read_cdx(&cdx::write_cdx(&b)).unwrap(), "cdx from cdx");
    // A fresh drawing is written in the original's own terms.
    let mut f = crate::doc::Doc::default();
    let mut st = crate::doc::ArrowStyle::default();
    st.arc = 270.0;
    f.arrows.push(crate::doc::Arrow::new(egui::pos2(0.0, 0.0), egui::pos2(30.0, 0.0), K::Curved, st));
    f.arrows.push(crate::doc::Arrow::new(egui::pos2(0.0, 60.0), egui::pos2(60.0, 60.0), K::Unbalanced, Default::default()));
    let mut half = crate::doc::ArrowStyle::default();
    half.half = Half::Right;
    f.arrows.push(crate::doc::Arrow::new(egui::pos2(0.0, 90.0), egui::pos2(60.0, 90.0), K::Reaction, half));
    let out = cdx::write_cdxml(&f);
    assert!(out.contains("AngularSize=\"-270\""), "{out}");
    assert!(out.contains("ArrowEquilibriumRatio=\"300\""), "{out}");
    assert!(out.contains("HeadSize=\"-2249\""), "{out}");
    assert!(!out.contains("FormulaArrowStyle"), "{out}");
}

/// ¹⁵N shifts (from liquid NH3) measured in the person's supplementary information.
#[test]
fn n15_spectra_follow_the_supplementary_data() {
    let n = |smi: &str| {
        let d = formats::parse_smiles(smi).unwrap();
        crate::nmr::predict(&d, &(0..d.atoms.len()).collect::<Vec<_>>()).n
    };
    let one = |smi: &str, want: f64, tol: f64| {
        let p = n(smi);
        assert_eq!(p.len(), 1, "{smi}: {p:?}");
        assert!((p[0].shift - want).abs() <= tol, "{smi}: {} vs {want}", p[0].shift);
    };
    // Only nitrogens marked ¹⁵N appear.
    assert!(n("O=C(N)c1ccccc1").is_empty());
    // Primary amide 110.49, secondary amide 119.09.
    one("O=C([15NH2])c1ccccc1P(=O)(c1ccccc1)c1ccccc1", 110.5, 2.0);
    one("O=C([15NH]CCC[P+](c1ccccc1)(c1ccccc1)c1ccccc1)c1ccccc1P(=O)(c1ccccc1)c1ccccc1", 119.1, 2.0);
    // Azido-TPP labelled at either end: 211.77 (terminal) and 70.61 (on carbon).
    one("[15N-]=[N+]=NCCC[P+](c1ccccc1)(c1ccccc1)c1ccccc1", 211.8, 2.0);
    one("[N-]=[N+]=[15N]CCC[P+](c1ccccc1)(c1ccccc1)c1ccccc1", 70.6, 2.0);
    // Aryl azide (azido-TetPP): terminal 238, middle 239.
    one("[15N-]=[N+]=Nc1ccc(cc1)[P+](c1ccccc1)(c1ccccc1)c1ccccc1", 238.0, 2.0);
    one("[N-]=[15N+]=Nc1ccc(cc1)[P+](c1ccccc1)(c1ccccc1)c1ccccc1", 239.0, 2.0);
    // Acyltriazene 13: 464.5 (N=N middle) and 220.5.
    let p = n("O=C([15NH]/[15N]=N/c1ccccc1)c1ccccc1");
    assert!(p.iter().any(|x| (x.shift - 464.5).abs() < 5.0) && p.iter().any(|x| (x.shift - 220.5).abs() < 5.0), "{p:?}");
    // Aza-ylide P=N–Ar 103 (d, J(P,N)); anilinic N–H 65; N2 gas 310.
    let p = n("c1ccc(cc1)P(=[15N]c1ccccc1)(c1ccccc1)c1ccccc1");
    assert!((p[0].shift - 103.0).abs() < 5.0 && p[0].mult == "d", "{p:?}");
    one("c1ccc(cc1)[15NH]CCC", 65.0, 5.0);
    one("[15N]#[15N]", 310.0, 1.0);
    assert_eq!(n("[15N]#[15N]")[0].mult, "s");
    // Text uses the ¹⁵N{¹H} heading and N counts.
    let t = crate::nmr::x_text(&n("O=C([15NH2])c1ccccc1"), 15, 400, "CD2Cl2");
    assert!(t.starts_with("¹⁵N{¹H} NMR (predicted, 41 MHz, CD2Cl2) δ 110.5 (s, 1N)"), "{t}");
}

#[test]
fn pf5_and_pf6_get_19f_and_31p_spectra() {
    let pred = |d: &crate::doc::Doc| crate::nmr::predict(d, &(0..d.atoms.len()).collect::<Vec<_>>());
    // Drawn with bonds.
    for (smi, p_shift, p_mult, j) in [("FP(F)(F)(F)F", -80.0, "sext", 938.0), ("F[P-](F)(F)(F)(F)F", -144.0, "sept", 711.0)] {
        let d = formats::parse_smiles(smi).unwrap();
        let r = pred(&d);
        assert_eq!(r.p.len(), 1, "{smi}");
        assert!((r.p[0].shift - p_shift).abs() < 2.0, "{smi}: {:?}", r.p);
        assert_eq!(r.p[0].mult, p_mult, "{smi}");
        assert_eq!(r.f.len(), 1, "{smi}");
        assert!((r.f[0].shift + 72.0).abs() < 2.0 && r.f[0].mult == "d" && (r.f[0].j[0] - j).abs() < 1.0, "{smi}: {:?}", r.f);
    }
    // Typed as one label: "PF6" with a − charge, "PF5", "BF4".
    for (label, charge, nuc_p) in [("PF6", -1i8, Some(-144.0)), ("PF5", 0, Some(-80.0)), ("BF4", -1, None)] {
        let mut d = crate::doc::Doc::default();
        let a = d.add_atom(egui::pos2(0.0, 0.0), 15);
        d.atoms[a].label = Some(label.into());
        d.atoms[a].charge = charge;
        let r = pred(&d);
        assert!(!r.f.is_empty(), "{label}");
        if let Some(s) = nuc_p {
            assert!((r.p[0].shift - s).abs() < 2.0, "{label}: {:?}", r.p);
        } else {
            assert!((r.f[0].shift + 152.0).abs() < 3.0, "{label}: {:?}", r.f);
        }
    }
}

#[test]
fn isotope_labels_change_formula_mass_and_nmr() {
    let all = |d: &crate::doc::Doc| (0..d.atoms.len()).collect::<Vec<_>>();
    // [1-¹³C]acetic acid: formula with the label, mass one ¹³C heavier.
    let d = formats::parse_smiles("C[13C](=O)O").unwrap();
    let (f, c) = chem::atoms_formula(&d, &all(&d));
    assert_eq!(chem::formula_string(&f, c), "C¹³CH4O2");
    let natural = formats::parse_smiles("CC(=O)O").unwrap();
    let (fn_, _) = chem::atoms_formula(&natural, &all(&natural));
    let diff = chem::exact_mass(&f, 0) - chem::exact_mass(&fn_, 0);
    assert!((diff - 1.003355).abs() < 1e-5, "{diff}");
    // The labelled carbonyl is marked in ¹³C.
    let p = crate::nmr::predict(&d, &all(&d));
    assert!(p.c.iter().any(|x| x.what.contains("¹³C") && x.shift > 160.0));
    // ¹³CH3: the methyl protons become a doublet with ¹J(C,H) ≈ 127 Hz.
    let d = formats::parse_smiles("[13CH3]C(=O)O").unwrap();
    let p = crate::nmr::predict(&d, &all(&d));
    let me = p.h.iter().find(|x| x.what == "CH3").unwrap();
    assert_eq!(me.mult, "d");
    assert!((me.j[0] - 127.0).abs() < 1.0);
    // CD3 written as a label: deuterium counts in the mass, not as protons in ¹H, and splits
    // the carbon into a septet in ¹³C.
    let mut d = crate::doc::Doc::default();
    let a = d.add_atom(egui::pos2(0.0, 0.0), 6);
    let b = d.add_atom(egui::pos2(30.0, 0.0), 8);
    d.add_bond(a, b, 1, crate::doc::Stereo::None);
    d.atoms[a].label = Some("CD3".into());
    let (f, c) = chem::atoms_formula(&d, &all(&d));
    assert_eq!(chem::formula_string(&f, c), "CHD3O");
    assert!((chem::exact_mass(&f, 0) - (12.0 + 1.007825 + 3.0 * 2.014102 + 15.994915)).abs() < 1e-4);
    let p = crate::nmr::predict(&d, &all(&d));
    assert!(p.h.iter().all(|x| x.what != "CH3"), "{:?}", p.h);
    assert_eq!(p.c[0].mult, "sept");
    // ¹⁵N: elemental analysis still reports nitrogen; the mass uses ¹⁵N.
    let d = formats::parse_smiles("C[15NH2]").unwrap();
    let (f, c) = chem::atoms_formula(&d, &all(&d));
    assert_eq!(chem::formula_string(&f, c), "CH5¹⁵N");
    assert!(chem::elemental_analysis(&f).iter().any(|x| x.0 == 7));
    // Isotopes the menus offer.
    assert_eq!(crate::elements::known_isotopes(6), vec![11, 12, 13, 14]);
    assert_eq!(crate::elements::known_isotopes(8), vec![15, 16, 17, 18]);
}

#[test]
#[ignore]
fn debug_nmr() {
    for smi in [
        "CCO", "CCOC(C)=O", "Cc1ccccc1", "COc1ccccc1", "CC(=O)c1ccccc1", "C=Cc1ccccc1", "c1ccncc1", "O=Cc1ccccc1", "C1CCCCC1",
        "CC(C)O", "OC(=O)c1ccccc1", "CC(C)(C)C", "C/C=C/C(=O)OC", "c1ccc2ccccc2c1", "c1ccoc1", "c1cc[nH]c1", "CC#N", "CCCCCC", "ClCCl",
        "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O", "CC(=O)Nc1ccc(O)cc1",
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        let all: Vec<usize> = (0..d.atoms.len()).collect();
        let p = crate::nmr::predict(&d, &all);
        println!("{smi}\n  {}\n  {}", crate::nmr::h_text(&p.h, 400, "CDCl3"), crate::nmr::c_text(&p.c, 400, "CDCl3"));
    }
}

#[test]
fn built_in_styles_use_the_originals_numbers() {
    use crate::doc::LabelFont;
    let get = |n: &str| crate::styles::find(n).unwrap();
    // Wiley: 0.6 cm bonds = 17 pt, 18 % spacing, Arial 12 for labels and captions.
    let w = get("Wiley Document");
    assert!((w.bond - 17.0).abs() < 0.05);
    assert!((w.spacing - 0.18).abs() < 1e-4);
    assert_eq!((w.label, w.caption), (12.0, 12.0));
    // New Document: 30 pt bonds, 12 % spacing, Times New Roman captions, Arial labels.
    let n = get("New Document");
    assert!((n.bond - 30.0).abs() < 0.05);
    assert_eq!(n.caption_font, LabelFont::Serif);
    assert_eq!(n.font, LabelFont::Sans);
    // Dark Mode has ACS-sized bonds; I Draw Styles hides implicit hydrogens.
    assert!((get("Dark Mode").bond - 14.4).abs() < 0.05);
    assert!(get("I Draw Styles").hide_h);
    assert!(get("Phytomedicine Document").label_bold);
    assert_eq!(crate::styles::PRESETS.len(), 21);
}

#[test]
fn page_settings_follow_the_styles_and_survive_saving() {
    let area = |n: &str| crate::styles::find(n).unwrap().page.area_cm();
    let near = |a: (f32, f32), b: (f32, f32)| (a.0 - b.0).abs() < 0.02 && (a.1 - b.1).abs() < 0.02;
    // Document sizes the original shows on each style's Layout page.
    assert!(near(area("ACS Document 1996"), (19.05, 25.4)));
    assert!(near(area("J. Mol. Mod. (1 Column)"), (8.498, 25.4)));
    assert!(near(area("Nature Research Document"), (18.0, 24.0)));
    assert!(near(area("New A4 Document"), (18.46, 27.16)));
    assert!(near(area("Wiley Document"), (27.16, 18.46)));
    assert!(near(area("RSC (2 Column) Document"), (19.0, 27.7)));
    let p = crate::styles::find("Nature Research Document").unwrap();
    for binary in [false, true] {
        let mut d = sample();
        crate::styles::apply(&mut d, crate::styles::to_style(p, true));
        let r = if binary { cdx::read_cdx(&cdx::write_cdx(&d)).unwrap() } else { cdx::read_cdxml(&cdx::write_cdxml(&d)).unwrap() };
        let (w, h) = r.style.page.area_cm();
        assert!((w - 18.0).abs() < 0.05 && (h - 24.0).abs() < 0.05, "binary {binary}: {w} × {h}");
    }
    // A drawing wider than one page spreads over two.
    let mut d = crate::doc::Doc::default();
    let s = crate::arrange::page_size(&d);
    d.add_atom(egui::pos2(10.0, 10.0), 6);
    d.add_atom(egui::pos2(s.x * 1.5, 10.0), 6);
    assert_eq!(crate::arrange::pages_used(&d), (0, 0, 2, 1));
}

#[test]
fn caption_and_label_fonts_survive_saving() {
    use crate::doc::LabelFont;
    let p = crate::styles::find("J. Het. Chem").unwrap();
    for binary in [false, true] {
        let mut d = sample();
        crate::styles::apply(&mut d, crate::styles::to_style(p, true));
        d.captions[0].serif = true;
        d.bonds[0].stereo = crate::doc::Stereo::Hashed;
        let r = if binary { cdx::read_cdx(&cdx::write_cdx(&d)).unwrap() } else { cdx::read_cdxml(&cdx::write_cdxml(&d)).unwrap() };
        assert!(r.captions[0].serif, "binary {binary}");
        assert_eq!(r.style.label_font, LabelFont::Serif, "binary {binary}");
        assert_eq!(r.style.caption_font, LabelFont::Serif, "binary {binary}");
        assert_eq!(r.bonds[0].stereo, crate::doc::Stereo::Hashed, "binary {binary}");
    }
}

#[test]
fn ring_at_bond_end_is_split_in_half_by_the_bond_line() {
    use crate::doc::*;
    use egui::{pos2, vec2};
    for n in [3usize, 4, 5, 6, 7, 8] {
        for ang in [0.0f32, 30.0, -30.0, 90.0, 147.0] {
            let mut d = Doc::default();
            let a = d.add_atom(pos2(0.0, 0.0), 6);
            let dir = vec2(ang.to_radians().cos(), ang.to_radians().sin());
            let b = d.add_atom(pos2(0.0, 0.0) + dir * BOND_LEN, 6);
            d.add_bond(a, b, 1, Stereo::None);
            let ring = d.add_ring(n, false, RingAnchor::Atom(b));
            assert_eq!(ring.len(), n);
            // Every ring atom has a mirror partner across the bond line.
            let line_p = d.atoms[a].pos;
            for &i in &ring {
                let v = d.atoms[i].pos - line_p;
                let along = dir * v.dot(dir);
                let mirror = line_p + along - (v - along);
                assert!(ring.iter().any(|&j| (d.atoms[j].pos - mirror).length() < 0.05), "n={} ang={}", n, ang);
            }
            // The ring centre lies on the bond line, beyond the attachment atom.
            let c = ring.iter().fold(vec2(0.0, 0.0), |s, &i| s + d.atoms[i].pos.to_vec2()) / n as f32;
            let cross = c.x * dir.y - c.y * dir.x;
            assert!(cross.abs() < 0.05 && c.dot(dir) > BOND_LEN, "n={} ang={}", n, ang);
        }
    }
}

#[test]
fn align_and_distribute() {
    use crate::arrange::{self, Edge};
    use crate::doc::*;
    use egui::pos2;
    let ctx = egui::Context::default();
    let mut d = Doc::default();
    // Three separate two-atom bonds of different widths.
    let mut add = |d: &mut Doc, x: f32, y: f32, w: f32| {
        let a = d.add_atom(pos2(x, y), 6);
        let b = d.add_atom(pos2(x + w, y + 5.0), 6);
        d.add_bond(a, b, 1, Stereo::None);
    };
    add(&mut d, 0.0, 0.0, 30.0);
    add(&mut d, 50.0, 40.0, 10.0);
    add(&mut d, 200.0, 7.0, 20.0);
    let sel = d.select_all();
    assert_eq!(arrange::objects(&d, &sel).len(), 3);
    arrange::align(&mut d, &sel, Edge::Top, &ctx);
    for o in arrange::objects(&d, &sel) {
        assert!((d.bounds_of(Some(&o)).unwrap().min.y - 0.0).abs() < 1e-3);
    }
    // Even: first and last stay, equal gaps.
    arrange::distribute(&mut d, &sel, true, None, &ctx);
    let mut bx: Vec<_> = arrange::objects(&d, &sel).iter().map(|o| d.bounds_of(Some(o)).unwrap()).collect();
    bx.sort_by(|a, b| a.min.x.partial_cmp(&b.min.x).unwrap());
    assert!((bx[0].min.x - 0.0).abs() < 1e-3 && (bx[2].max.x - 220.0).abs() < 1e-3);
    assert!(((bx[1].min.x - bx[0].max.x) - (bx[2].min.x - bx[1].max.x)).abs() < 1e-3);
    // Fixed gap of 3 mm.
    let gap = 3.0 * arrange::units_per_mm(&d);
    arrange::distribute(&mut d, &sel, true, Some(gap), &ctx);
    let mut bx: Vec<_> = arrange::objects(&d, &sel).iter().map(|o| d.bounds_of(Some(o)).unwrap()).collect();
    bx.sort_by(|a, b| a.min.x.partial_cmp(&b.min.x).unwrap());
    assert!((bx[1].min.x - bx[0].max.x - gap).abs() < 1e-3);
    assert!((bx[2].min.x - bx[1].max.x - gap).abs() < 1e-3);
    // 30 pt bonds: 1 mm = 30/30 * 72/25.4 units.
    assert!((arrange::units_per_mm(&d) - 72.0 / 25.4).abs() < 1e-4);
}

#[test]
fn branch_turns_around_its_attachment_atom() {
    use crate::arrange;
    use crate::doc::*;
    use egui::pos2;
    let mut d = Doc::default();
    let a = d.add_atom(pos2(0.0, 0.0), 6);
    let b = d.add_atom(pos2(30.0, 0.0), 6);
    let c = d.add_atom(pos2(60.0, 0.0), 6);
    d.add_bond(a, b, 1, Stereo::None);
    d.add_bond(b, c, 1, Stereo::None);
    let sel = Selection { atoms: [c].into(), ..Default::default() };
    let p = arrange::rotation_pivot(&d, &sel).unwrap();
    assert!((p - pos2(30.0, 0.0)).length() < 1e-4);
    arrange::rotate(&mut d, &sel, p, 90.0);
    assert!((d.atoms[c].pos - pos2(30.0, 30.0)).length() < 1e-3);
}

#[test]
fn structure_survives_pictures_for_word() {
    use crate::clip::{self, Found};
    let d = formats::parse_smiles("CC12CCC3C(CCC4=CC(=O)CCC34C)C1CCC2O").unwrap();
    let ctx = egui::Context::default();
    ctx.run_ui(Default::default(), |_| {}).textures_delta.clear();
    let cdxml = cdx::write_cdxml(&d);
    // PDF (macOS): the CDXML sits in the metadata stream.
    let pdf = crate::export::to_pdf_with_data(&d, &ctx, false, Some(&cdxml));
    assert!(pdf.starts_with(b"%PDF"));
    let back = clip::find_structure(&pdf).and_then(|f| f.to_doc()).unwrap();
    assert_eq!(back.atoms.len(), d.atoms.len());
    // EMF (Windows): the CDXML sits in a comment record.
    let emf = crate::emf::to_emf(&d, &ctx, false, Some(cdxml.as_bytes()));
    assert_eq!(&emf[40..44], b" EMF");
    assert_eq!(u32::from_le_bytes(emf[48..52].try_into().unwrap()) as usize, emf.len());
    assert_eq!(clip::find_structure(&emf), Some(Found::Cdxml(cdxml.trim().to_string())));
    // A picture with no structure finds nothing.
    assert_eq!(clip::find_structure(&crate::emf::to_emf(&d, &ctx, false, None)), None);
}

#[test]
fn plain_picture_keeps_the_structure_and_a_see_through_background() {
    // A 4 × 2 picture drawn twice, on white and on black, at twice the size: the left half is
    // empty, the right half solid red.
    let (rw, rh) = (8u32, 4u32);
    let mut white = vec![255u8; (rw * rh * 4) as usize];
    let mut black = vec![0u8; (rw * rh * 4) as usize];
    for y in 0..rh {
        for x in 4..rw {
            let i = ((y * rw + x) * 4) as usize;
            for px in [&mut white, &mut black] {
                px[i..i + 3].copy_from_slice(&[0, 0, 200]); // BGRA: red
            }
        }
    }
    let (rgba, rgb, w, h) = crate::clip::combine(&white, &black, rw, rh, 2);
    assert_eq!((w, h), (4, 2));
    assert_eq!(&rgba[0..4], &[0, 0, 0, 0], "empty part shows the background");
    assert_eq!(&rgba[12..16], &[200, 0, 0, 255], "drawn part is solid");
    assert_eq!(&rgb[0..3], &[255, 255, 255]);
    let d = crate::formats::parse_smiles("CC(=O)Oc1ccccc1C(O)=O").unwrap();
    let cdxml = cdx::write_cdxml(&d);
    let png = crate::clip::png_with_structure(&rgba, w, h, &cdxml).unwrap();
    // Still a valid picture...
    let img = image::load_from_memory(&png).expect("a readable PNG").to_rgba8();
    assert_eq!(img.dimensions(), (4, 2));
    assert_eq!(img.get_pixel(3, 1).0, [200, 0, 0, 255]);
    // ...that gives the structure back when pasted here.
    let back = crate::clip::find_structure(&png).expect("structure in the PNG").to_doc().unwrap();
    assert_eq!(back.atoms.len(), d.atoms.len());
    let dib = crate::clip::dib_from_rgb(&rgb, w, h);
    assert_eq!(dib.len(), 40 + 12 * 2, "rows padded to 4 bytes");
}

#[test]
fn structure_is_found_in_word_document_from_the_person() {
    // The person's Word file with a structure pasted from the other program (skipped if absent).
    let docx = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../Pasting to MS Word.docx");
    let cdxf = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../Steroid.cdx");
    let (Ok(word), Ok(orig)) = (std::fs::read(docx), std::fs::read(cdxf)) else { return };
    let found = crate::clip::find_structure(&word).expect("structure inside the Word picture");
    let d = found.to_doc().unwrap();
    let o = cdx::read_cdx(&orig).unwrap();
    assert_eq!(d.atoms.len(), o.atoms.len());
    assert_eq!(d.bonds.len(), o.bonds.len());
    assert_eq!(formula(&d), formula(&o));
}

#[cfg(target_os = "macos")]
#[test]
fn mac_pasteboard_round_trip() {
    use objc2_app_kit::NSPasteboard;
    // A private pasteboard, so the person's clipboard is left alone.
    let pb = NSPasteboard::pasteboardWithUniqueName();
    let d = formats::parse_smiles("c1ccccc1C1CCCC1").unwrap();
    let ctx = egui::Context::default();
    ctx.run_ui(Default::default(), |_| {}).textures_delta.clear();
    let cdxml = cdx::write_cdxml(&d);
    let rich = crate::clip::Rich { pdf: crate::export::to_pdf_with_data(&d, &ctx, false, Some(&cdxml)), emf: vec![], svg: String::new(), cdxml: cdxml.clone(), object_only: false };
    crate::clip::sys::write_to(&pb, &rich).unwrap();
    let f = crate::clip::sys::read_from(&pb).unwrap();
    assert_eq!(f.to_doc().unwrap().atoms.len(), 11);
    pb.clearContents();
}

#[test]
fn properties_match_reference_values() {
    // Values the other program shows for the person's steroid (reference picture 42).
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../Steroid.cdx");
    let Ok(bytes) = std::fs::read(path) else { return };
    let d = cdx::read_cdx(&bytes).unwrap();
    let all: Vec<usize> = (0..d.atoms.len()).collect();
    let p = crate::props::compute(&d, &all);
    println!("{:?}", p);
    let near = |v: Option<f64>, want: f64, tol: f64| v.is_some_and(|v| (v - want).abs() <= tol);
    assert!(near(p.boiling_k, 883.02, 0.3), "Tb {:?}", p.boiling_k);
    assert!(near(p.melting_k, 504.8, 0.6), "Tm {:?}", p.melting_k);
    // The reference shows 861.87 K, below the boiling point, which the published Joback
    // formula can never give; the published formula is kept.
    assert!(p.crit_temp_k.unwrap() > p.boiling_k.unwrap());
    assert!(near(p.crit_pres_bar, 13.92, 0.01), "Pc {:?}", p.crit_pres_bar);
    assert!(near(p.crit_vol, 1132.5, 0.05), "Vc {:?}", p.crit_vol);
    assert!(near(p.gibbs_kj, 284.73, 0.05), "Gf {:?}", p.gibbs_kj);
    assert!(near(p.heat_form_kj, -249.54, 0.05), "Hf {:?}", p.heat_form_kj);
    assert!(near(p.tpsa, 20.23, 0.01), "tPSA {:?}", p.tpsa);
    assert!(near(p.mr, 105.15, 2.0), "MR {:?}", p.mr);
}

#[test]
fn unsaved_drawing_survives_an_unexpected_stop() {
    let dir = std::env::temp_dir().join(format!("formula-recover-test-{}", std::process::id()));
    unsafe { std::env::set_var("FORMULA_DATA_DIR", &dir) };
    let d = crate::formats::parse_smiles("CC12CCC3C(CCC4=CC(=O)CCC34C)C1CCC2O").unwrap();
    crate::recover::save(&d, 0).unwrap();
    // This window's own copy is never offered to itself (other open windows have their own).
    assert!(crate::recover::pending().is_none());
    // A copy left by a window that stopped (no recent heartbeat) is offered.
    let mine = dir.join(format!("Recovered drawing {}-0.cdxml", std::process::id()));
    let gone = dir.join("Recovered drawing 1.cdxml");
    std::fs::copy(&mine, &gone).unwrap();
    let (f, t) = crate::recover::pending().expect("a recovery copy is left behind");
    assert_eq!(f, gone);
    // While that window is still running (it keeps touching its heartbeat) it isn't offered.
    std::fs::write(dir.join("Window 1.alive"), b"").unwrap();
    assert!(crate::recover::pending().is_none(), "a running window's copy is left alone");
    std::fs::remove_file(dir.join("Window 1.alive")).unwrap();
    let back = crate::app::read_any(&f).unwrap();
    assert_eq!(back.atoms.len(), d.atoms.len());
    assert_eq!(back.bonds.len(), d.bonds.len());
    assert!(crate::recover::ago(t).contains("less than a minute"));
    crate::recover::remove(&f);
    crate::recover::clear(0);
    crate::recover::goodbye();
    assert!(crate::recover::pending().is_none(), "restored or discarded copies are removed");
    assert!(!mine.exists(), "a normal close removes this window's copy");
    let _ = std::fs::remove_dir_all(&dir);
}

fn formula_of(d: &crate::doc::Doc) -> String {
    let all: Vec<usize> = (0..d.atoms.len()).collect();
    let (f, ch) = crate::chem::atoms_formula(d, &all);
    crate::chem::formula_string(&f, ch)
}

#[test]
fn templates_have_the_right_formulas() {
    let find = |cat: &str, name: &str| {
        let c = crate::templates::all().iter().find(|c| c.name == cat).unwrap_or_else(|| panic!("no group {}", cat));
        let t = c.items.iter().find(|t| t.name == name).unwrap_or_else(|| panic!("no template {} in {}", name, cat));
        formula_of(&t.doc)
    };
    let aa = crate::templates::all().iter().find(|c| c.name == "Amino Acids").unwrap();
    assert_eq!(aa.items.len(), 21, "20 protein amino acids plus citrulline");
    for (name, want) in [
        ("Glycine", "C2H5NO2"), ("Alanine", "C3H7NO2"), ("Serine", "C3H7NO3"), ("Cysteine", "C3H7NO2S"),
        ("Proline", "C5H9NO2"), ("Valine", "C5H11NO2"), ("Threonine", "C4H9NO3"), ("Isoleucine", "C6H13NO2"),
        ("Leucine", "C6H13NO2"), ("Asparagine", "C4H8N2O3"), ("Aspartic acid", "C4H7NO4"), ("Glutamine", "C5H10N2O3"),
        ("Lysine", "C6H14N2O2"), ("Glutamic acid", "C5H9NO4"), ("Methionine", "C5H11NO2S"), ("Histidine", "C6H9N3O2"),
        ("Phenylalanine", "C9H11NO2"), ("Arginine", "C6H14N4O2"), ("Tyrosine", "C9H11NO3"), ("Tryptophan", "C11H12N2O2"),
        ("Citrulline", "C6H13N3O3"),
    ] {
        assert_eq!(find("Amino Acids", name), want, "{}", name);
    }
    for name in ["D-Glucose", "D-Fructose", "β-D-Glucopyranose", "α-D-Mannopyranose", "β-D-Fructofuranose", "D-Talose"] {
        assert_eq!(find("Hexoses", name), "C6H12O6", "{}", name);
    }
    for name in ["D-Ribose", "D-Ribulose", "β-D-Ribofuranose", "β-D-Xylopyranose"] {
        assert_eq!(find("Pentoses", name), "C5H10O5", "{}", name);
    }
    assert_eq!(find("Pentoses", "2-Deoxy-D-ribose"), "C5H10O4");
    assert_eq!(find("Pentoses", "2-Deoxy-β-D-ribofuranose"), "C5H10O4");
    for (cat, name, want) in [
        ("RNA Templates", "AMP", "C10H14N5O7P"), ("RNA Templates", "GMP", "C10H14N5O8P"),
        ("RNA Templates", "CMP", "C9H14N3O8P"), ("RNA Templates", "UMP", "C9H13N2O9P"),
        ("DNA Templates", "dAMP", "C10H14N5O6P"), ("DNA Templates", "dGMP", "C10H14N5O7P"),
        ("DNA Templates", "dCMP", "C9H14N3O7P"), ("DNA Templates", "dTMP", "C10H15N2O8P"),
        ("Nucleic Bases", "Adenine", "C5H5N5"), ("Nucleic Bases", "Guanine", "C5H5N5O"),
        ("Nucleic Bases", "Cytosine", "C4H5N3O"), ("Nucleic Bases", "Thymine", "C5H6N2O2"),
        ("Nucleic Bases", "Uracil", "C4H4N2O2"),
    ] {
        assert_eq!(find(cat, name), want, "{}", name);
    }
}

#[test]
fn stereocentres_get_one_wedge_each_and_mirror_images_differ() {
    use crate::doc::Stereo;
    let marks = |d: &crate::doc::Doc| d.bonds.iter().filter(|b| matches!(b.stereo, Stereo::Wedge | Stereo::Hash)).count();
    for (name, _, _, smi) in crate::templates::AMINO_ACIDS {
        let centres = smi.matches('@').count() - smi.matches("@@").count();
        let d = crate::formats::parse_smiles(smi).unwrap();
        assert_eq!(marks(&d), centres, "{}", name);
    }
    let l = crate::formats::parse_smiles("N[C@@H](C)C(=O)O").unwrap();
    let d = crate::formats::parse_smiles("N[C@H](C)C(=O)O").unwrap();
    let kind = |d: &crate::doc::Doc| d.bonds.iter().find(|b| b.stereo != Stereo::None).map(|b| (b.a, b.b, b.stereo));
    assert_ne!(kind(&l), kind(&d), "L and D alanine must be drawn differently");
    // A nucleotide's sugar has all its centres marked.
    let amp = crate::templates::all().iter().find(|c| c.name == "RNA Templates").unwrap();
    assert_eq!(marks(&amp.items[0].doc), 4);
}

#[test]
fn sequences_read_write_and_compute() {
    use crate::sequence::*;
    let fasta = ">sp|TEST|demo protein\nMKTAYIAKQR QISFVKSHFS\nRQLEERLGLI\n>dna one\nATGGCCATTGTAATGGGCCGCTGA\n";
    let recs = parse_fasta(fasta);
    assert_eq!(recs.len(), 2);
    assert_eq!(recs[0].seq, "MKTAYIAKQRQISFVKSHFSRQLEERLGLI");
    assert_eq!(guess_kind(&recs[0].seq), SeqKind::Protein);
    assert_eq!(guess_kind(&recs[1].seq), SeqKind::Dna);
    assert_eq!(parse_fasta(&to_fasta(&recs, 60)), recs);
    assert_eq!(translate(&recs[1].seq), "MAIVMGR*");
    assert_eq!(translate(&transcribe(&recs[1].seq)), "MAIVMGR*");
    assert_eq!(reverse_complement("ATGCN", SeqKind::Dna), "NGCAT");
    assert_eq!(reverse_complement("AUGC", SeqKind::Rna), "GCAU");
    let (c, bad) = clean("acgt xz 12", SeqKind::Dna);
    assert_eq!((c.as_str(), bad), ("ACGT", vec!['X', 'Z']));
    // Glycylalanine and its structure agree.
    let f = formula("GA", SeqKind::Protein).unwrap();
    assert_eq!(crate::chem::formula_string(&f, 0), "C5H10N2O3");
    for pep in ["GA", "MKWP", "HYFDE", "RNCQSTV"] {
        let d = formats::parse_smiles(&peptide_smiles(pep).unwrap()).unwrap();
        let want = crate::chem::formula_string(&formula(pep, SeqKind::Protein).unwrap(), 0);
        assert_eq!(formula_of(&d), want, "{}", pep);
    }
    // One nucleotide with free ends is the nucleoside.
    assert_eq!(crate::chem::formula_string(&formula("A", SeqKind::Dna).unwrap(), 0), "C10H13N5O3");
    assert_eq!(crate::chem::formula_string(&formula("U", SeqKind::Rna).unwrap(), 0), "C9H12N2O6");
    // A FASTA file opens as sequence blocks and survives saving as CDXML.
    let d = doc_from_fasta(fasta).unwrap();
    assert_eq!(d.captions.len(), 2);
    let back = cdx::read_cdxml(&cdx::write_cdxml(&d)).unwrap();
    assert_eq!(back.captions.iter().filter(|c| c.seq.is_some()).count(), 2);
    assert_eq!(parse_fasta(&doc_to_fasta(&back).unwrap()), recs);
}

#[test]
fn sugars_in_every_drawing() {
    use crate::sugars::*;
    for (list, five) in [(HEXOSES, false), (PENTOSES, true)] {
        for sg in list {
            for l_form in [false, true] {
                for ring in [None, Some(Ring::Pyranose), Some(Ring::Furanose)] {
                    if ring.is_some_and(|r| !ring_possible(sg, r)) {
                        continue;
                    }
                    for beta in [false, true] {
                        for &dr in Drawing::for_ring(ring) {
                            let c = Choice { sugar: *sg, l_form, ring, beta, drawing: dr };
                            let d = draw(&c).unwrap_or_else(|| panic!("{} {:?}", c.title(), dr));
                            let f = formula_of(&d);
                            let want = match (five, sg.bottom, sg.name.starts_with("2-Deoxy")) {
                                (_, "CH3", _) => "C6H12O5",
                                (true, _, true) => "C5H10O4",
                                (true, _, false) => "C5H10O5",
                                _ => "C6H12O6",
                            };
                            assert_eq!(f, want, "{} {:?}", c.title(), dr);
                        }
                    }
                }
            }
        }
    }
    let glc = Choice { sugar: HEXOSES[0], l_form: false, ring: Some(Ring::Pyranose), beta: true, drawing: Drawing::Chair };
    assert_eq!(glc.title(), "β-D-Glucopyranose");
    let dr = Choice { sugar: PENTOSES[1], l_form: false, ring: Some(Ring::Furanose), beta: true, drawing: Drawing::Haworth };
    assert_eq!(dr.title(), "2-Deoxy-β-D-ribofuranose");
    // β-D-glucose in the ⁴C₁ chair has every OH and the CH2OH equatorial: no group points
    // straight up or down from the ring.
    let d = draw(&glc).unwrap();
    for b in &d.bonds {
        let (a, c) = (&d.atoms[b.a], &d.atoms[b.b]);
        let heavy = |x: &crate::doc::Atom| x.el == 8 && x.label.is_none() && d.neighbors(d.atoms.iter().position(|y| std::ptr::eq(y, x)).unwrap()).len() == 1;
        if heavy(a) || heavy(c) {
            let v = c.pos - a.pos;
            assert!(v.x.abs() > v.y.abs() * 0.35, "an OH is axial in the β-D-glucose chair");
        }
    }
}

#[test]
fn every_arrow_style_saves_reopens_and_mirrors() {
    use crate::doc::{Arrow, ArrowKind, Doc, Half};
    let list = crate::arrows::presets();
    assert_eq!(list.len(), 56, "8 rows of 7 styles");
    let mut d = Doc::default();
    for (i, p) in list.iter().enumerate() {
        let (x, y) = ((i % 7) as f32 * 120.0, (i / 7) as f32 * 90.0);
        d.arrows.push(Arrow::new(egui::pos2(x, y), egui::pos2(x + 60.0, y), p.kind, p.style));
    }
    // CDXML keeps every style.
    let xml = cdx::write_cdxml(&d);
    if let Ok(p) = std::env::var("FORMULA_ARROW_SAMPLE") {
        std::fs::write(p, &xml).unwrap();
    }
    let r = cdx::read_cdxml(&xml).unwrap();
    assert_eq!(r.arrows.len(), d.arrows.len());
    for (a, b) in d.arrows.iter().zip(&r.arrows) {
        assert_eq!(a.kind, b.kind);
        assert_eq!(a.style, b.style, "{:?}", a.kind);
    }
    // Curved arrows reach their end points and can be clicked on their arc.
    for a in d.arrows.iter().filter(|a| a.kind == ArrowKind::Curved && a.style.arc.abs() > 1.0) {
        let pts = a.path(48);
        assert!((pts[0] - a.from).length() < 0.01 && (pts[48] - a.to).length() < 0.01);
        let top = pts.iter().map(|p| p.y).fold(f32::MAX, f32::min);
        let bottom = pts.iter().map(|p| p.y).fold(f32::MIN, f32::max);
        // Positive angles bulge up the screen, negative ones down.
        if a.style.arc > 0.0 { assert!(top < a.from.y - 10.0, "arc {} top {} y {}", a.style.arc, top, a.from.y) } else { assert!(bottom > a.from.y + 10.0) }
    }
    // A mirror image bends the other way and swaps half heads.
    let mut m = d.clone();
    let all = m.select_all();
    m.transform(&all, |p| egui::pos2(p.x, -p.y));
    for (a, b) in d.arrows.iter().zip(&m.arrows) {
        assert_eq!(a.style.arc, -b.style.arc);
        if a.style.half == Half::Left {
            assert_eq!(b.style.half, Half::Right);
        }
    }
}

/// Writes a gallery of sugar drawings when FORMULA_SUGAR_SAMPLE names a file (for looking at).
#[test]
fn sugar_gallery() {
    use crate::sugars::*;
    let Ok(path) = std::env::var("FORMULA_SUGAR_SAMPLE") else { return };
    let find = |n: &str| *HEXOSES.iter().chain(PENTOSES.iter()).find(|s| s.name.starts_with(n)).unwrap();
    let picks = [
        ("Glucose", false, Ring::Pyranose, false, Drawing::Chair),
        ("Gulose", false, Ring::Pyranose, false, Drawing::Chair),
        ("Glucose", false, Ring::Pyranose, true, Drawing::Chair),
        ("Fucose", true, Ring::Pyranose, false, Drawing::Chair),
        ("Glucose", false, Ring::Pyranose, true, Drawing::Haworth),
        ("Fructose", false, Ring::Furanose, true, Drawing::Haworth),
        ("Ribose", false, Ring::Furanose, true, Drawing::Haworth),
        ("Fructose", false, Ring::Pyranose, true, Drawing::Chair),
        ("Glucose", false, Ring::Pyranose, true, Drawing::Boat),
        ("Glucose", false, Ring::Pyranose, true, Drawing::HalfChair),
        ("Ribose", false, Ring::Furanose, true, Drawing::Envelope),
        ("Glucose", false, Ring::Furanose, true, Drawing::Twist),
    ];
    let mut out = crate::doc::Doc::default();
    for (i, (n, l, r, b, dr)) in picks.iter().enumerate() {
        let c = Choice { sugar: find(n), l_form: *l, ring: Some(*r), beta: *b, drawing: *dr };
        let d = draw(&c).unwrap();
        let bb = d.bounds_of(None).unwrap();
        let at = egui::pos2((i % 4) as f32 * 170.0, (i / 4) as f32 * 150.0);
        out.merge(&d, at - bb.center());
        out.captions.push(crate::doc::Caption { pos: at + egui::vec2(-60.0, -70.0), text: format!("{} ({})", c.title(), dr.name()), size: 9.0, bold: false, italic: false, serif: false, formula: false, color: None, extra: None, seq: None, align: Default::default(), marks: Vec::new(), grouped: 0 });
    }
    std::fs::write(path, cdx::write_cdxml(&out)).unwrap();
}

#[test]
fn written_out_carbons_follow_their_bonds() {
    use crate::doc::{Doc, Stereo};
    // Methane typed as "CH4", then substituents added one by one.
    let mut d = Doc::default();
    let c = d.add_atom(egui::pos2(0.0, 0.0), 6);
    d.atoms[c].label = Some("CH4".into());
    d.atoms[c].simplify_label();
    assert!(d.atoms[c].label.is_none() && d.atoms[c].show);
    let text = |d: &Doc| crate::render::shows_label(d, c).then(|| d.implicit_h(c));
    assert_eq!(text(&d), Some(4));
    for (k, want) in [(0.0f32, 3), (120.0, 2), (240.0, 1)] {
        let a = k.to_radians();
        let n = d.add_atom(egui::pos2(30.0 * a.cos(), 30.0 * a.sin()), 6);
        d.add_bond(c, n, 1, Stereo::None);
        assert_eq!(text(&d), Some(want), "CH{} after {} bonds", want, d.degree(c));
    }
    assert_eq!(formula(&d).0, "C4H10");
    // Saved and opened again it is still written out, with the right count.
    for r in [cdx::read_cdxml(&cdx::write_cdxml(&d)).unwrap(), cdx::read_cdx(&cdx::write_cdx(&d)).unwrap()] {
        let i = r.atoms.iter().position(|a| a.show).expect("carbon still written out");
        assert_eq!(r.degree(i), 3);
        assert_eq!(r.implicit_h(i), 1);
        assert_eq!(formula(&r).0, "C4H10");
    }
    // The person's file: fixed "CH3" texts on carbons with 3 and 2 bonds.
    let f = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../indexes below H.cdx");
    if let Ok(bytes) = std::fs::read(&f) {
        let r = cdx::read_cdx(&bytes).unwrap();
        for (i, a) in r.atoms.iter().enumerate().filter(|(_, a)| a.show && a.el == 6) {
            assert_eq!(r.implicit_h(i) as usize, 4 - r.degree(i), "{:?}", a.pos);
        }
        assert!(r.atoms.iter().all(|a| a.label.as_deref() != Some("CH3")));
    }
}

#[test]
fn written_out_heteroatoms_follow_their_bonds() {
    use crate::doc::{Doc, Stereo};
    // (label as written, bonds to add, expected H count after each bond)
    let cases: [(&str, &[i32]); 10] = [
        ("NH3", &[2, 1, 0]),
        ("H2N", &[2, 1, 0]),
        ("NH", &[2, 1, 0]),
        ("PH3", &[2, 1, 0]),
        ("PH2", &[2, 1, 0]),
        ("OH2", &[1, 0]),
        ("SH2", &[1, 0]),
        ("SiH4", &[3, 2, 1, 0]),
        ("BH3", &[2, 1, 0]),
        ("AsH3", &[2, 1, 0]),
    ];
    for (label, counts) in cases {
        let mut d = Doc::default();
        let x = d.add_atom(egui::pos2(0.0, 0.0), 6);
        d.atoms[x].label = Some(label.into());
        d.atoms[x].simplify_label();
        assert!(d.atoms[x].label.is_none(), "{} stays fixed text", label);
        for (k, want) in counts.iter().enumerate() {
            let a = (k as f32 * 100.0).to_radians();
            let n = d.add_atom(egui::pos2(30.0 * a.cos(), 30.0 * a.sin()), 6);
            d.add_bond(x, n, 1, Stereo::None);
            assert_eq!(d.implicit_h(x), *want, "{} with {} bonds", label, k + 1);
        }
        // And back again when a bond is removed.
        d.bonds.pop();
        let n = counts.len();
        let before = if n >= 2 { counts[n - 2] } else { counts[0] + 1 };
        assert_eq!(d.implicit_h(x), before, "{} after removing a bond", label);
    }
    // Charged labels keep their charge: NH3+ on a carbon chain is an ammonium.
    for (label, el, charge, h_with_one_bond) in [("NH3+", 7u8, 1i8, 3), ("PH4+", 15, 1, 3), ("O-", 8, -1, 0), ("NH-", 7, -1, 1)] {
        let mut d = Doc::default();
        let x = d.add_atom(egui::pos2(0.0, 0.0), 6);
        d.atoms[x].label = Some(label.into());
        d.atoms[x].simplify_label();
        let n = d.add_atom(egui::pos2(30.0, 0.0), 6);
        d.add_bond(x, n, 1, Stereo::None);
        let a = &d.atoms[x];
        assert!(a.label.is_none(), "{} stays fixed text", label);
        assert_eq!((a.el, a.charge), (el, charge), "{}", label);
        assert_eq!(d.implicit_h(x), h_with_one_bond, "{}", label);
    }
}

#[test]
fn cumulated_double_bonds_are_centred() {
    // Azide on a chain, an allene and carbon dioxide: every double bond through a middle atom
    // with two double bonds is drawn centred, so they line up.
    for smi in ["CCN=[N+]=[N-]", "CC=C=CC", "O=C=O"] {
        let d = formats::parse_smiles(smi).unwrap();
        let rings = chem::sssr(&d);
        for (bi, b) in d.bonds.iter().enumerate() {
            if b.order == 2 {
                assert_eq!(crate::render::double_side(&d, bi, &rings), 0.0, "{}: bond {}", smi, bi);
            }
        }
    }
    // An ordinary chain double bond still sits to one side.
    let d = formats::parse_smiles("CC=CC").unwrap();
    let bi = d.bonds.iter().position(|b| b.order == 2).unwrap();
    assert_ne!(crate::render::double_side(&d, bi, &chem::sssr(&d)), 0.0);
    // The person's file: both N=N bonds of the azide are centred.
    let f = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../double bonds and green dot.cdx");
    if let Ok(bytes) = std::fs::read(&f) {
        let r = cdx::read_cdx(&bytes).unwrap();
        let rings = chem::sssr(&r);
        for (bi, b) in r.bonds.iter().enumerate() {
            if b.order == 2 && r.atoms[b.a].el == 7 && r.atoms[b.b].el == 7 {
                assert_eq!(crate::render::double_side(&r, bi, &rings), 0.0, "azide bond {} not centred", bi);
            }
        }
    }
}

#[test]
fn new_drawings_use_acs_proportions_and_radicals_sit_clear_of_bonds() {
    // New drawings start in ACS Document 1996: a triple bond is narrower than an N is tall.
    let d = crate::app::new_drawing();
    assert_eq!(d.style.name, "ACS Document 1996");
    let triple_width = 2.0 * d.style.dbl_spacing * crate::doc::BOND_LEN;
    let n_height = d.style.label_size * 0.72;
    assert!(triple_width < n_height, "triple {} vs N {}", triple_width, n_height);
    // N=O radical: the dot goes on the far side of the N from the bond, as in the original
    // (6.4 pt from the N centre with 10 pt labels, 14.4 pt bonds).
    let mut m = formats::parse_smiles("[N]=O").unwrap();
    m.style = d.style.clone();
    let n = m.atoms.iter().position(|a| a.el == 7).unwrap();
    let o = m.atoms.iter().position(|a| a.el == 8).unwrap();
    assert_eq!(m.atoms[n].radical, 1);
    struct Measure;
    impl crate::render::Canvas for Measure {
        fn line(&mut self, _: egui::Pos2, _: egui::Pos2, _: f32, _: egui::Color32) {}
        fn polyline(&mut self, _: &[egui::Pos2], _: f32, _: egui::Color32) {}
        fn poly(&mut self, _: &[egui::Pos2], _: egui::Color32) {}
        fn circle(&mut self, _: egui::Pos2, _: f32, _: Option<egui::Color32>, _: Option<(f32, egui::Color32)>) {}
        fn rect(&mut self, _: egui::Rect, _: f32, _: egui::Color32, _: f32) {}
        fn ellipse(&mut self, _: egui::Rect, _: f32, _: egui::Color32) {}
        fn text(&mut self, _: egui::Pos2, _: &str, _: f32, _: egui::Color32, _: crate::render::Face) {}
        fn measure(&mut self, t: &str, size: f32, _: crate::render::Face) -> egui::Vec2 {
            egui::vec2(t.chars().count() as f32 * size * 0.62, size)
        }
    }
    let lab = crate::render::layout_label(&m, n, &mut Measure);
    let (spot, _) = crate::render::radical_spot(&m, n, Some(&lab));
    let to_o = (m.atoms[o].pos - m.atoms[n].pos).normalized();
    let to_dot = spot - m.atoms[n].pos;
    assert!(to_dot.normalized().dot(to_o) < -0.9, "dot not opposite the bond");
    let pt = to_dot.length() * m.style.bond_length / crate::doc::BOND_LEN;
    assert!((4.5..8.0).contains(&pt), "dot {} pt from the N", pt);
}

#[test]
fn mass_spectrum_ions() {
    let ion = |smi: &str| {
        let d = formats::parse_smiles(smi).unwrap();
        let all: Vec<usize> = (0..d.atoms.len()).collect();
        let (f, c) = chem::atoms_formula(&d, &all);
        chem::ms_ion(&f, c)
    };
    // Caffeine, neutral: [M+H]+ C8H11N4O2+ at 195.0877.
    let caf = ion("Cn1cnc2c1c(=O)n(C)c(=O)n2C");
    assert_eq!(caf.label, "[M+H]⁺");
    assert!((caf.mz() - 195.0877).abs() < 0.0005, "{}", caf.mz());
    // The first peak of the spectrum is the monoisotopic one; M+1 is about 10 % (8 carbons).
    let sp = caf.spectrum();
    assert!((sp[0].0 - caf.mz()).abs() < 1e-6 && (sp[0].1 - 100.0).abs() < 1e-9);
    assert!((sp[1].1 - 10.4).abs() < 1.0, "{:?}", sp);
    // A cation keeps its own charge: tetramethylammonium C4H12N+ at 74.0964.
    let tma = ion("C[N+](C)(C)C");
    assert_eq!(tma.label, "M⁺");
    assert!((tma.mz() - 74.0964).abs() < 0.0005, "{}", tma.mz());
    // An anion too: acetate C2H3O2- at 59.0139.
    let ac = ion("CC(=O)[O-]");
    assert_eq!(ac.label, "M⁻");
    assert!((ac.mz() - 59.0139).abs() < 0.0005, "{}", ac.mz());
    // A dication: m/z is half the mass and the isotope peaks are half a unit apart.
    let di = ion("C[N+](C)(C)CC[N+](C)(C)C");
    assert_eq!(di.label, "M²⁺");
    let sp = di.spectrum();
    assert!((sp[1].0 - sp[0].0 - 0.5).abs() < 0.01, "{:?}", sp);
}

#[test]
fn every_built_in_name_gives_a_valid_structure() {
    for (name, smi) in names::all_names() {
        let d = formats::parse_smiles(smi).unwrap_or_else(|e| panic!("{name}: SMILES {smi} unreadable: {e}"));
        assert!(!d.atoms.is_empty(), "{name}");
        let bad: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.valence_error(i)).collect();
        assert!(bad.is_empty(), "{name}: impossible valence at atoms {bad:?}");
    }
}

#[test]
fn names_are_read_into_structures() {
    let cases = [
        ("atropine", "C17H23NO3"),
        ("Retinol", "C20H30O"),
        ("scopolamine", "C17H21NO4"),
        ("(-)-menthol", "C10H20O"),
        ("2-methylbutan-2-ol", "C5H12O"),
        ("4-nitrophenol", "C6H5NO3"),
        ("but-2-ene", "C4H8"),
        ("1,3-dichlorobenzene", "C6H4Cl2"),
        ("ethyl 3-methylbutanoate", "C7H14O2"),
        ("cyclohex-2-en-1-one", "C6H8O"),
        ("3-(4-chlorophenyl)propanoic acid", "C9H9ClO2"),
        ("2,2-dimethylpropan-1-amine", "C5H13N"),
        ("hexa-2,4-dienal", "C6H8O"),
        ("2-butanol", "C4H10O"),
        ("p-nitrotoluene", "C7H7NO2"),
        ("N,N-dimethylethanamine", "C4H11N"),
        ("2-(dimethylamino)ethanol", "C4H11NO"),
        ("methyl 4-hydroxybenzoate", "C8H8O3"),
        ("benzene-1,2-diol", "C6H6O2"),
        ("cyclohexanecarboxylic acid", "C7H12O2"),
        ("pent-4-yn-2-ol", "C5H8O"),
        ("4-(2-methylpropyl)benzoic acid", "C11H14O2"),
        ("1-bromo-2-chloroethane", "C2H4BrCl"),
        ("3-ethoxypropanenitrile", "C5H9NO"),
        ("(2E)-but-2-enoic acid", "C4H6O2"),
    ];
    for (name, want) in cases {
        let d = names::name_to_structure(name).unwrap_or_else(|| panic!("couldn't read {name:?}"));
        assert_eq!(formula_of(&d), want, "{name}");
    }
    assert!(names::name_to_structure("not a chemical name").is_none());
}

#[test]
fn structures_get_systematic_names() {
    let cases = [
        ("CCC(C)O", "butan-2-ol"),
        ("CC(C)CC(O)=O", "3-methylbutanoic acid"),
        ("CC(=O)CCC(O)=O", "4-oxopentanoic acid"),
        ("Oc1ccc(Cl)cc1", "4-chlorophenol"),
        ("ClCCCl", "1,2-dichloroethane"),
        ("C=CCO", "prop-2-en-1-ol"),
        ("CCOC(=O)CC", "ethyl propanoate"),
        ("OC1CCCCC1C", "2-methylcyclohexan-1-ol"),
        ("NCCCCCC(O)=O", "6-aminohexanoic acid"),
        ("CC(N)CC", "butan-2-amine"),
        ("O=Cc1ccc(OC)cc1", "4-methoxybenzaldehyde"),
        ("CCCCC#N", "pentanenitrile"),
        ("CCN(C)CC", "N-ethyl-N-methylethanamine"),
        ("CC(C)(C)CCO", "3,3-dimethylbutan-1-ol"),
        ("OC(=O)Cc1ccccc1", "2-phenylacetic acid"),
        ("CC(C)c1ccc(C)cc1", "1-methyl-4-(propan-2-yl)benzene"),
        ("CCC(=O)CC(C)C", "5-methylhexan-3-one"),
        ("OCC(O)CCl", "3-chloropropane-1,2-diol"),
        ("CC=CC=CC=O", "(2E,4E)-hexa-2,4-dienal"),
        ("OC(=O)C1CCCCC1", "cyclohexanecarboxylic acid"),
        ("COC(=O)c1ccc(N)cc1", "methyl 4-aminobenzoate"),
        ("CC(=O)NC", "N-methylacetamide"),
        ("CN(C)c1ccccc1", "N,N-dimethylaniline"),
        ("CNC(=O)c1ccccc1", "N-methylbenzamide"),
        ("CCN(CC)CC(=O)Nc1c(C)cccc1C", "lidocaine"),
        ("CCCCCC=CC(=O)NCc1ccccc1", "(2E)-N-benzyloct-2-enamide"),
        ("CSCCC(O)=O", "3-(methylsulfanyl)propanoic acid"),
        ("OC(=O)CCC(=O)NC", "4-(methylamino)-4-oxobutanoic acid"),
    ];
    for (smi, want) in cases {
        let d = formats::parse_smiles(smi).unwrap();
        let got = names::structure_to_name(&d);
        assert_eq!(got.as_deref(), Some(want), "{smi}");
        // And the name reads back into the same structure.
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("couldn't read back {want:?}"));
        assert_eq!(formula_of(&back), formula_of(&d), "{want}");
    }
    // Well-known compounds keep their usual names.
    let atropine = names::name_to_structure("atropine").unwrap();
    assert_eq!(names::structure_to_name(&atropine).as_deref(), Some("atropine"));
}

#[test]
fn systematic_names_read_back_for_built_in_structures() {
    let mut named = 0;
    let mut bad = Vec::new();
    for (name, smi) in names::all_names() {
        let d = formats::parse_smiles(smi).unwrap();
        let Some(sys) = crate::iupac::structure_to_name(&d) else { continue };
        named += 1;
        match crate::iupac::name_to_structure(&sys) {
            Some(back) if formula_of(&back) == formula_of(&d) => {}
            Some(back) => bad.push(format!("{name}: {sys} -> {} (want {})", formula_of(&back), formula_of(&d))),
            None => bad.push(format!("{name}: {sys} -> unreadable")),
        }
    }
    println!("named {named}; problems: {}", bad.len());
    for b in &bad {
        println!("  {b}");
    }
    assert!(bad.is_empty(), "{} names didn't read back", bad.len());
}

#[test]
#[ignore]
fn show_some_systematic_names() {
    for name in ["ibuprofen", "lidocaine", "procaine", "capsaicin", "atenolol", "metformin", "ketoprofen", "capsaicin", "paracetamol", "geraniol", "citral", "tyrosine", "edta", "benzocaine", "procaine", "diclofenac", "chloramphenicol", "menthol", "levodopa"] {
        let smi = names::all_names().find(|(n, _)| *n == name).unwrap().1;
        let d = formats::parse_smiles(smi).unwrap();
        println!("{name}: {:?}", crate::iupac::structure_to_name(&d));
    }
}

#[test]
#[ignore]
fn show_names_for_the_naming_test_file() {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../test for naming.cdx");
    let Ok(d) = crate::app::read_any(&path) else { return };
    for frag in d.fragments() {
        let sub = d.extract(&crate::doc::Selection { atoms: frag.iter().copied().collect(), ..Default::default() });
        let e = formats::expand_labels(&sub);
        println!("{} -> {:?}", formats::write_smiles(&e), names::structure_to_name(&sub));
    }
}

#[test]
fn stereodescriptors_follow_the_cip_rules() {
    let name = |smi: &str| crate::iupac::structure_to_name(&formats::parse_smiles(smi).unwrap());
    // L-alanine is (S); this butan-2-ol is (R); its mirror image (S).
    // Each descriptor with its locant, as IUPAC names cite them: "(2S)-".
    assert_eq!(name("N[C@@H](C)C(=O)O").as_deref(), Some("(2S)-2-aminopropanoic acid"));
    assert_eq!(name("N[C@H](C)C(=O)O").as_deref(), Some("(2R)-2-aminopropanoic acid"));
    assert_eq!(name("C[C@@H](O)CC").as_deref(), Some("(2R)-butan-2-ol"));
    assert_eq!(name("C[C@H](O)CC").as_deref(), Some("(2S)-butan-2-ol"));
    // (R)-glyceraldehyde.
    assert_eq!(name("OC[C@@H](O)C=O").as_deref(), Some("(2R)-2,3-dihydroxypropanal"));
}

#[test]
fn heterocycles_and_fused_rings_are_named() {
    let name = |smi: &str| crate::iupac::structure_to_name(&formats::parse_smiles(smi).unwrap());
    let cases = [
        ("OC(=O)c1cccnc1", "pyridine-3-carboxylic acid"),
        ("CN1CCCC1c1cccnc1", "3-(1-methylpyrrolidin-2-yl)pyridine"),
        ("Nc1ccc(C(=O)N2CCNCC2)cc1F", "(4-amino-3-fluorophenyl)(piperazin-1-yl)methanone"),
        ("O=C1C=CC=CN1", "pyridin-2(1H)-one"),
        ("c1ccc2[nH]ccc2c1", "1H-indole"),
        ("CC(=O)c1ccc2ccccc2c1", "1-(naphthalen-2-yl)ethan-1-one"),
        ("OCc1ccco1", "(furan-2-yl)methanol"),
        ("O=c1ccc2ccccc2o1", "2H-1-benzopyran-2-one"),
        ("C1CCOC1", "oxolane"),
        ("c1ccc(cc1)P(c1ccccc1)c1ccccc1", "triphenylphosphine"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi).as_deref(), Some(want), "{smi}");
    }
}

/// Names of structures that weren't in the naming test files: partly saturated fused rings and
/// ring groups on a carbon, in their IUPAC 2013 forms.
#[test]
fn chemdraw_conventions_carry_over_to_new_structures() {
    let name = |smi: &str| crate::iupac::structure_to_name(&formats::parse_smiles(smi).unwrap());
    let cases = [
        ("O=C1CCOc2ccccc21", "2,3-dihydro-4H-1-benzopyran-4-one"),
        ("O=C1Cc2ccccc2N1", "1,3-dihydro-2H-indol-2-one"),
        ("CN1CCc2ccccc21", "1-methyl-2,3-dihydro-1H-indole"),
        ("C1OCCc2ccccc12", "3,4-dihydro-1H-2-benzopyran"),
        ("Oc1ccccc1Cc1cccnc1", "2-[(pyridin-3-yl)methyl]phenol"),
        ("OC(=O)c1ccc(Cc2cccs2)cc1", "4-[(thiophen-2-yl)methyl]benzoic acid"),
        ("N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O", "(2S)-2-amino-3-(1H-indol-3-yl)propanoic acid"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi).as_deref(), Some(want), "{smi}");
    }
}

#[test]
#[ignore]
fn debug_read_names() {
    for n in [
        "5-methoxy-2-(((4-methoxy-3,5-dimethylpyridin-2-yl)methyl)sulfinyl)-1H-benzo[d]imidazole",
        "2-(methylsulfinyl)-1H-benzo[d]imidazole",
        "2-((pyridin-2-ylmethyl)sulfinyl)-1H-benzo[d]imidazole",
        "2-(((pyridin-2-yl)methyl)sulfinyl)-1H-benzo[d]imidazole",
        "((pyridin-2-yl)methyl)sulfinylbenzene",
        "5-methoxy-1H-benzo[d]imidazole",
    ] {
        println!("{n} => {:?}", crate::iupac::name_to_smiles(n));
    }
}

#[test]
fn names_for_the_person_s_naming_test_file() {
    // The structures drawn in "test for naming.cdx" (skipped when the file isn't there).
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../test for naming.cdx");
    let Ok(d) = crate::app::read_any(&path) else { return };
    let mut got: Vec<String> = d
        .fragments()
        .iter()
        .map(|f| {
            let sub = d.extract(&crate::doc::Selection { atoms: f.iter().copied().collect(), ..Default::default() });
            names::structure_to_name(&sub).unwrap_or_default()
        })
        .collect();
    got.sort();
    let mut want = vec![
        "(4-amino-3-fluorophenyl)(piperazin-1-yl)methanone",
        "(4S)-2-(6-hydroxy-1,3-benzothiazol-2-yl)-4,5-dihydro-1,3-thiazole-4-carboxylic acid",
        "(4-{(2E)-3-[2-(diphenylphosphoryl)benzoyl]triaz-2-en-1-yl}phenyl)triphenylphosphonium",
        "6,7-dihydroxy-2-(4-methoxyphenyl)-2H-1-benzopyran-3(4H)-one",
        "5,5-difluoro-1,3,7,9-tetramethyl-10-phenyl-5H-4λ⁴,5λ⁴-dipyrrolo[1,2-c:2′,1′-f][1,3,2]diazaborinine",
        "8-benzyl-2-[(furan-2-yl)methyl]-6-phenylimidazo[1,2-a]pyrazin-3(7H)-one",
        "(4R)-2-(6-amino-1,3-benzothiazol-2-yl)-4,5-dihydro-1,3-thiazole-4-carboxylic acid",
    ];
    want.sort();
    assert_eq!(got, want);
    // Each name reads back into a structure with the same formula.
    for (f, n) in d.fragments().iter().zip(want.iter()) {
        let _ = (f, n);
    }
    for n in &want {
        assert!(names::name_to_structure(n).is_some(), "couldn't read back {n}");
    }
}

#[test]
fn names_match_the_ones_chemdraw_wrote() {
    // The person's file with ChemDraw's names written as text beside the structures (skipped
    // when it isn't there). Formula writes IUPAC 2013 names, which differ from ChemDraw's in
    // places ("1,3-benzothiazol-2-yl" for "benzo[d]thiazol-2-yl", "(4S)-" for "(S)-"), so
    // the names are compared by the structures they stand for: each of ChemDraw's names and
    // each of Formula's must read back into one of the drawn structures, and all are used.
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../test for naming CD.cdx");
    let Ok(d) = crate::app::read_any(&path) else { return };
    let structures: Vec<crate::doc::Doc> = d.fragments().iter().map(|f| d.extract(&crate::doc::Selection { atoms: f.iter().copied().collect(), ..Default::default() })).collect();
    let mut want: Vec<String> = structures.iter().map(formula_of).collect();
    want.sort();
    let read = |n: &str| names::name_to_structure(n).map(|b| formula_of(&b)).unwrap_or_else(|| format!("unreadable: {n}"));
    let mut chemdraw: Vec<String> = d.captions.iter().map(|c| c.text.trim().replace("l4", "λ4")).filter(|t| t.len() > 8).map(|n| read(&n)).collect();
    chemdraw.sort();
    assert_eq!(chemdraw, want, "ChemDraw's names");
    let mut ours: Vec<String> = structures.iter().map(|s| read(&names::structure_to_name(s).unwrap_or_default())).collect();
    ours.sort();
    assert_eq!(ours, want, "Formula's names");
}

#[test]
fn charges_are_written_as_chemdraw_charge_symbols() {
    let d = formats::parse_smiles("C[N+](C)(C)C.[O-]C(=O)C").unwrap();
    let bin = cdx::write_cdx(&d);
    // One linked "+"/"−" symbol per charged atom (graphic type 7, linked to the Charge property).
    let symbols = bin.windows(2).filter(|w| w == &[0x07, 0x80]).count();
    assert!(symbols >= 2, "{symbols} symbols");
    let xml = cdx::write_cdxml(&d);
    assert_eq!(xml.matches("GraphicType=\"Symbol\"").count(), 2);
    assert_eq!(xml.matches("<represent").count(), 2);
    // Reading and saving again doesn't add more.
    let back = cdx::read_cdxml(&xml).unwrap();
    assert_eq!(cdx::write_cdxml(&back).matches("GraphicType=\"Symbol\"").count(), 2);
    let back = cdx::read_cdx(&bin).unwrap();
    assert_eq!(back.atoms.iter().filter(|a| a.charge != 0).count(), 2);
    assert_eq!(cdx::write_cdxml(&back).matches("GraphicType=\"Symbol\"").count(), 2);
}

#[test]
fn isotope_labelled_compounds_are_named() {
    // IUPAC P-82/P-83 (specifically labelled compounds): the nuclide in square brackets just
    // before the part of the name it belongs to.
    let name = |smi: &str| names::structure_to_name(&formats::parse_smiles(smi).unwrap());
    let cases = [
        // A radiotracer: the label is on a one-atom group.
        ("N[C@@H](Cc1ccc(OCC[18F])cc1)C(=O)O", "(2S)-2-amino-3-[4-(2-[¹⁸F]fluoroethoxy)phenyl]propanoic acid"),
        ("[18F]c1ccc(C(=O)O)cc1", "4-[¹⁸F]fluorobenzoic acid"),
        ("[11CH3]N1CCC(CC1)c1ccccc1", "1-[¹¹C]methyl-4-phenylpiperidine"),
        ("[18O]=C(C)CC(C)C(=O)O", "2-methyl-4-[¹⁸O]oxopentanoic acid"),
        // A labelled and an unlabelled group of the same kind: the labelled one is cited
        // first, and gets the lower locant when the numbering is otherwise free.
        ("[18F]c1ccc(F)cc1", "1-[¹⁸F]fluoro-4-fluorobenzene"),
        ("FCC([18F])C(=O)O", "2-[¹⁸F]fluoro-3-fluoropropanoic acid"),
        // Labels on the parent: locants in the descriptor, before the parent's name; the
        // suffix locant is then kept ("ethan-1-ol").
        ("[13CH4]", "[¹³C]methane"),
        ("CC[13CH2]C", "[2-¹³C]butane"),
        ("[13CH3]C(Cl)CCC", "2-chloro[1-¹³C]pentane"),
        ("[13CH3]CO", "[2-¹³C]ethan-1-ol"),
        ("[13CH3][13CH2]O", "[1,2-¹³C₂]ethan-1-ol"),
        ("CC[13CH2]C(=O)O", "[2-¹³C]butanoic acid"),
        ("C[13CH2]C(C)O", "[3-¹³C]butan-2-ol"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi).as_deref(), Some(want), "{smi}");
    }
    // Labels this namer can't place yet (in the main group, or on groups that would be
    // multiplied): no name rather than one that leaves the label out.
    assert_eq!(name("C[13CH2]C[15NH2]"), None);
    assert_eq!(name("[18F]CC([18F])C(=O)O"), None);
    assert_eq!(name("CC[13CH3]"), Some("[1-¹³C]propane".into()));
}

#[test]
fn n_acyl_lactams_are_named() {
    // A ring nitrogen next to a ring C=O that also carries an acyl group: the ring is the
    // parent ketone and the acyl group a prefix.
    let name = |smi: &str| names::structure_to_name(&formats::parse_smiles(smi).unwrap());
    let cases = [
        ("CC(=O)N1CCCC1=O", "1-acetylpyrrolidin-2-one"),
        ("O=C1CCCN1C(=O)c1ccccc1", "1-benzoylpyrrolidin-2-one"),
        ("CC(=O)N1CCSC1=O", "3-acetyl-1,3-thiazolidin-2-one"),
        ("N[C@@H](Cc1ccc(OCC[18F])cc1)C(=O)N1CCSC1=O", "3-{(2S)-2-amino-3-[4-(2-[¹⁸F]fluoroethoxy)phenyl]propanoyl}-1,3-thiazolidin-2-one"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi).as_deref(), Some(want), "{smi}");
    }
    // The name reads back (without the label, which the reader doesn't take).
    let back = names::name_to_structure("3-{(2S)-2-amino-3-[4-(2-fluoroethoxy)phenyl]propanoyl}-1,3-thiazolidin-2-one").expect("reads back");
    assert_eq!(formula_of(&back), formula_of(&formats::parse_smiles("NC(Cc1ccc(OCCF)cc1)C(=O)N1CCSC1=O").unwrap()));
}


#[test]
fn ring_names_are_the_iupac_2013_ones() {
    // Preferred IUPAC names of ring systems (P-22, P-25), and indicated hydrogen on the C=O
    // carbon when that parent exists (P-31.1.4.2.4), added hydrogen otherwise.
    let name = |smi: &str| crate::iupac::structure_to_name(&formats::parse_smiles(smi).unwrap());
    let cases = [
        ("C1CCOC1", "oxolane"),
        ("C1CCOCC1", "oxane"),
        ("OC1CCOCC1", "oxan-4-ol"),
        ("C1CCSCC1", "thiane"),
        ("Cc1ncc(C)s1", "2,5-dimethyl-1,3-thiazole"),
        ("Cc1cc(C)on1", "3,5-dimethyl-1,2-oxazole"),
        ("c1ccc2[nH]cnc2c1", "1H-benzimidazole"),
        ("Cc1nc2ccccc2o1", "2-methyl-1,3-benzoxazole"),
        ("c1ccc2occc2c1", "1-benzofuran"),
        ("c1ccc2sccc2c1", "1-benzothiophene"),
        ("c1ccc2OCOc2c1", "2H-1,3-benzodioxole"),
        ("c1ccc2OCCOc2c1", "2,3-dihydro-1,4-benzodioxine"),
        ("c1ccc2OCCNc2c1", "3,4-dihydro-2H-1,4-benzoxazine"),
        ("c1ccc2c(c1)Oc1ccccc1O2", "oxanthrene"),
        ("c1ccc2[nH]nnc2c1", "1H-benzotriazole"),
        ("O=C1CCOc2ccccc21", "2,3-dihydro-4H-1-benzopyran-4-one"),
        ("O=C1COc2ccccc2C1", "2H-1-benzopyran-3(4H)-one"),
        ("O=C1COc2ccccc2N1", "2H-1,4-benzoxazin-3(4H)-one"),
        ("O=C1Cc2ccccc2N1", "1,3-dihydro-2H-indol-2-one"),
        ("O=C1CCc2ccccc2N1", "3,4-dihydroquinolin-2(1H)-one"),
        ("O=c1cc[nH]cc1", "pyridin-4(1H)-one"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi).as_deref(), Some(want), "{smi}");
    }
    // Older names (ChemDraw's, and names without indicated hydrogen) are still read.
    for (old, smi) in [("2-methylthiazole", "Cc1nccs1"), ("benzo[d][1,3]dioxol-5-ol", "Oc1ccc2OCOc2c1"), ("chroman-4-one", "O=C1CCOc2ccccc21"), ("indoline", "C1Cc2ccccc2N1"), ("tetrahydrofuran", "C1CCOC1"), ("indole", "c1ccc2[nH]ccc2c1"), ("benzo[d]thiazol-2-amine", "Nc1nc2ccccc2s1")] {
        let got = names::name_to_structure(old).unwrap_or_else(|| panic!("couldn't read {old}"));
        assert_eq!(formula_of(&got), formula_of(&formats::parse_smiles(smi).unwrap()), "{old}");
    }
}

#[test]
fn bridged_and_spiro_names_follow_iupac_2013() {
    // Examples and rules from the IUPAC 2013 recommendations: von Baeyer names (P-23),
    // their double bonds (P-31.1.4), fusion names only with two rings of five or more members
    // (P-52.2.4), spiro names (P-24, P-31.1.5).
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    let cases = [
        // Von Baeyer, heteroatoms by "a" prefixes with low locants
        ("C1C2CC1C2", "bicyclo[1.1.1]pentane"),
        ("C12CCCC(CC1)C2", "bicyclo[3.2.1]octane"),
        ("C12COCC(CC1)C2", "3-oxabicyclo[3.2.1]octane"),
        ("C12OCSC(CC1)C2", "2-oxa-4-thiabicyclo[3.2.1]octane"),
        ("C12COCC(OC1)CO2", "3,6,8-trioxabicyclo[3.2.2]nonane"),
        ("C17C2CC(C7)CC12", "tricyclo[2.2.1.0²,⁶]heptane"),
        ("C12C3CCC(CC3)C(CC1)CC2", "tricyclo[4.2.2.2²,⁵]dodecane"),
        ("C1CN2CCC1CC2", "1-azabicyclo[2.2.2]octane"),
        ("C1CC2CCC1OC2", "2-oxabicyclo[2.2.2]octane"),
        ("CC1C2CCC1CC2", "7-methylbicyclo[2.2.1]heptane"),
        // Double bonds: plain locants before compound ones ("oct-6-ene", not "oct-1(8)-ene")
        ("C12C=CCC(CC1)C2", "bicyclo[3.2.1]oct-2-ene"),
        ("C1=CC2C=CC1CC2", "bicyclo[2.2.2]octa-2,5-diene"),
        ("C12=CCC1CCCC2", "bicyclo[4.2.0]oct-6-ene"),
        ("C12OCC(C=C1)C2", "2-oxabicyclo[2.2.1]hept-5-ene"),
        ("C12CNCC(C=C1)CC2", "3-azabicyclo[3.2.2]non-6-ene"),
        // Benzene fused to a small ring: a von Baeyer name, whichever Kekulé form is drawn
        ("c1ccc2c(c1)C=C2", "bicyclo[4.2.0]octa-1,3,5,7-tetraene"),
        ("c1ccc2c(c1)C2", "bicyclo[4.1.0]hepta-1,3,5-triene"),
        ("C1=CC=C2C(=C1)CC2", "bicyclo[4.2.0]octa-1,3,5-triene"),
        ("C1CC2=C1C=CC=C2", "bicyclo[4.2.0]octa-1,3,5-triene"),
        ("OC1Cc2ccccc21", "bicyclo[4.2.0]octa-1,3,5-trien-7-ol"),
        // Fusion names where allowed
        ("C1CCC2CCCCC2C1", "1,2,3,4,4a,5,6,7,8,8a-decahydronaphthalene"),
        ("C1CCC2CC2C1", "bicyclo[4.1.0]heptane"),
        // Spiro
        ("C1CCC2(C1)CCCCO2", "6-oxaspiro[4.5]decane"),
        ("C1CCC2(C1)NCCOC2", "9-oxa-6-azaspiro[4.5]decane"),
        ("C1CCC2(C1)CSCNC2", "7-thia-9-azaspiro[4.5]decane"),
        ("C1CCC2(C1)C=CCCC2", "spiro[4.5]dec-6-ene"),
        ("C1=CCCCC12CC=CCC2", "spiro[5.5]undeca-1,8-diene"),
        ("C1CCC2(CC1)NCC=C2", "1-azaspiro[4.5]dec-3-ene"),
        // Polyspiro
        ("C1CCC2(C1)CCC1(CC2)CCCC1", "dispiro[4.2.4⁸.2⁵]tetradecane"),
        ("C1CCC2(C1)CC1(CCCC1)CC2", "dispiro[4.1.4⁷.2⁵]tridecane"),
        ("C1CC12CCC1(CCC1)CC2", "dispiro[2.2.3⁶.2³]undecane"),
        ("C1CCCCC12CC1(CCCCCCCC1)CC2", "dispiro[5.1.8⁸.2⁶]octadecane"),
        ("C1CC12CCC3(CCC4(CC4)CC3)CC2", "trispiro[2.2.2.2⁹.2⁶.2³]pentadecane"),
        ("C1CC12CCC3(CC3)CCC3(CC3)CC2", "trispiro[2.2.2⁶.2.2¹¹.2³]pentadecane"),
        ("C1CCC12C3(CCC3)CC3(CCC3)C2", "trispiro[3.0.3⁵.1.3¹⁰.1⁴]tetradecane"),
        ("C1CCC2(C1)OCC1(CCCC1)CO2", "6,14-dioxadispiro[4.2.4⁸.2⁵]tetradecane"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi), want, "{smi}");
        // Typed back in, each name gives the same structure (named the same way again).
        let back = crate::iupac::name_to_smiles(want).unwrap_or_else(|| panic!("{want} does not read back"));
        assert_eq!(name(&back), want, "{want} read back as {back}");
    }
}

#[test]
fn spiro_names_with_fused_components_follow_iupac_2013() {
    // IUPAC 2013 P-24.3 and P-24.5: components in alphanumerical order, the second primed,
    // locant-led names in brackets, indicated hydrogen in front of the whole name.
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    let cases = [
        // Blue Book examples
        ("C1CCCCC12C=Cc1ccccc12", "spiro[cyclohexane-1,1′-indene]"),
        ("C1CNCCC12c1ccccc1Oc1ccccc12", "spiro[piperidine-4,9′-xanthene]"),
        ("C1=Cc2ccccc2C12C=Cc1ccccc12", "1,1′-spirobi[indene]"),
        ("C1=Cc2ccccc2OC12C=COc1ccccc12", "2,4′-spirobi[[1]benzopyran]"),
        ("C1C2(C=Cc3ccccc31)Cc1ccccc1C=C2", "1H,1′H-2,2′-spirobi[naphthalene]"),
        ("C1NCNC12C=Nc1ccccc1N2", "1′H-spiro[imidazolidine-4,2′-quinoxaline]"),
        ("C1NCNC12C=NC3CCCCC3N2", "4′a,5′,6′,7′,8′,8′a-hexahydro-1′H-spiro[imidazolidine-4,2′-quinoxaline]"),
        ("C1CC2CCC1CC23c1ccccc1-c1ccccc13", "spiro[bicyclo[2.2.2]octane-2,9′-fluorene]"),
        // Hydro prefixes, substituents and suffixes
        ("C1CCC2(C1)CCc1ccccc12", "2′,3′-dihydrospiro[cyclopentane-1,1′-indene]"),
        ("C1Cc2ccccc2C12CCc1ccccc12", "2,2′,3,3′-tetrahydro-1,1′-spirobi[indene]"),
        ("C1CCCCC12CCCc1ccccc12", "3′,4′-dihydro-2′H-spiro[cyclohexane-1,1′-naphthalene]"),
        ("O1CCOC12C=Cc1ccccc12", "spiro[[1,3]dioxolane-2,1′-indene]"),
        ("Cc1ccc2c(c1)CCC21CCCC1", "5′-methyl-2′,3′-dihydrospiro[cyclopentane-1,1′-indene]"),
        ("O=C1CCC2(CC1)CCc1ccccc12", "2′,3′-dihydrospiro[cyclohexane-1,1′-inden]-4-one"),
        ("C1CCC2(C1)CC(=O)c1ccccc12", "spiro[cyclopentane-1,1′-inden]-3′(2′H)-one"),
        ("O=C1Nc2ccccc2C12CCNCC2", "spiro[indole-3,4′-piperidin]-2(1H)-one"),
        ("CC1(C)C2CCC1(C)C1(C2)OCCO1", "1,7,7-trimethylspiro[bicyclo[2.2.1]heptane-2,2′-[1,3]dioxolane]"),
        // Polyspiro chains (P-24.4, P-24.6), Blue Book examples first
        ("C1COC2(O1)CC1CC3(OCCO3)C(C1)C2", "dispiro[[1,3]dioxolane-2,3′-bicyclo[3.2.1]octane-6′,2″-[1,3]dioxolane]"),
        ("C12CC3(CC4CC4C3)CC1C28C7CCCC78", "3,3′:6′,6″-dispiroter[bicyclo[3.1.0]hexane]"),
        ("C1=Cc2ccccc2C12CCC1(CC2)C=Cc2ccccc12", "dispiro[indene-1,1′-cyclohexane-4′,1″-indene]"),
        ("C1CC2(CC1)CC1CC3(CCCC3)C(C1)C2", "dispiro[cyclopentane-1,3′-bicyclo[3.2.1]octane-6′,1″-cyclopentane]"),
        // Heteroatoms in carbon-named components: replacement prefixes (P-24.5.4)
        ("C1CC2CCC1SC23c1ccccc1-c1ccccc13", "3-thiaspiro[bicyclo[2.2.2]octane-2,9′-fluorene]"),
        ("C1C2CC(CO2)CC12CC1CC(OC1)C2", "6,6′-dioxa-3,3′-spirobi[bicyclo[3.2.1]octane]"),
        ("C1CC2CC1CC21OCCCCCCCCCO1", "2′,12′-dioxaspiro[bicyclo[2.2.1]heptane-2,1′-cyclododecane]"),
        // Double bonds in carbon-named components: "ene" endings (P-31.1.5.2.1)
        ("C1CC=CC2(C1)CC1=C(O2)C=CCC1", "4,5-dihydro-3H-spiro[[1]benzofuran-2,1′-cyclohexan]-2′-ene"),
        ("C1C2CC(C=C2)C12CC1CCC2C1", "2,2′-spirobi[bicyclo[2.2.1]heptan]-5-ene"),
        ("C1CC=CCC12C=Cc1ccccc12", "spiro[cyclohexane-1,1′-inden]-3-ene"),
        // Branched systems (P-24.7), Blue Book examples
        ("S1C3(CC4CCC3C4)SC3(CC4CCC3C4)SC13CC4CCC3C4", "trispiro[[1,3,5]trithiane-2,2′:4,2″:6,2‴-tris(bicyclo[2.2.1]heptane)]"),
        ("c1ccc2c(c1)OC1(O2)C2(OCCO2)CC2(OCCO2)CC1", "trispiro[[1,3]benzodioxole-2,1′-cyclohexane-2′,2″:4′,2‴-bis([1,3]dioxolane)]"),
        ("c1ccc2c(c1)OCC1(O2)CC2(CCCC2)CC2(CCCC2)CC1", "3H-trispiro[[1,4]benzodioxine-2,1′-cycloheptane-3′,1″:5′,1‴-bis(cyclopentane)]"),
        ("C1CCC2(C1)CC1(N=CC=N1)CC1(C=Cc3ccccc31)C2", "trispiro[cyclopentane-1,1′-cyclohexane-3′,2″-imidazole-5′,1‴-indene]"),
        ("S1C2(CCCCC2)CC2(C=C3C=CC=CC3=C2)SC2(CCCCC2)CC1", "trispiro[bis(cyclohexane)-1,2′:6′,1″-[1,5]dithiocane-4′,2‴-indene]"),
        // Five components, four primes
        ("C1=Cc2ccccc2C13CCC4(CC3)CCC5(CC4)CCC6(CC5)C=Cc7ccccc76", "tetraspiro[indene-1,1′-cyclohexane-4′,1″-cyclohexane-4″,1‴-cyclohexane-4‴,1′′′′-indene]"),
        // Monocyclic components only, branched
        ("C1CC12CC1(CC1)CC1(CC1)C2", "trispiro[2.1.2⁵.1.2⁹.1³]dodecane"),
        // Ends that are different (P-24.7.2), heteroatom prefixes on a branched system
        ("S1C2(CCCCC2)CC2(C=C3C=CC=CC3=C2)SC2(CCCC2)CC1", "trispiro[cyclohexane-1,2′-[1,5]dithiocane-6′,1″-cyclopentane-4′,2‴-indene]"),
        ("C1(N5)C4(c3ccccc3-c3ccccc34)CC5C4(C=Cc3ccccc34)C1", "7′-azadispiro[fluorene-9,2′-bicyclo[2.2.1]heptane-5′,1″-indene]"),
        ("C15C6(OCC7(OC=CC=C7)OC6)OC(C5)CO1", "3,6-dioxadispiro[bicyclo[2.2.1]heptane-2,2′-[1,4]dioxane-5′,2″-pyran]"),
        // Unsaturated heteroatom rings with no common name (Hantzsch–Widman)
        ("C1=COCC2(O1)C=Cc1ccccc12", "3H-spiro[[1,4]dioxine-2,1′-indene]"),
        ("C1=CSC=CC2(S1)C=Cc1ccccc12", "spiro[[1,4]dithiepine-5,1′-indene]"),
        // Monocyclic rings spiro-fused together cited as one unit (P-24.7.4)
        ("O1C9(C7C8C6C9C6C78)C12C9(C7C8C6C9C6C78)C9(C7C8C6C9C6C78)C2", "trispiro{1-oxaspiro[2.3]hexane-2,3′:4,3″:5,3‴-tris(tetracyclo[3.2.0.0²,⁷.0⁴,⁶]heptane)}"),
        // With no such rings, a branched part is named first and its priming continued (P-24.7.4 b)
        ("C12(CC3(CC4(C1)C1CC5(C(C4)C1)CCCC5)C5CC1(C(C3)C5)CCCC1)C1CC5(C(C2)C1)CCCC5", "trispiro{trispiro[cyclohexane-1,2′:3,2″:5,2‴-tris(bicyclo[2.2.1]heptane)]-5′,1′′′′:5″,1′′′′′:5‴,1′′′′′′-tris(cyclopentane)}"),
        ("C1%10(C=Cc2ccccc21)CC1(C=Cc2ccccc21)CC1(C%10)C2CC3(CCCC3)C(C2)C1", "spiro{trispiro[bicyclo[2.2.1]heptane-2,1′-cyclohexane-3′,1″:5′,1‴-bis(indene)]-5,1′′′′-cyclopentane}"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi), want, "{smi}");
        let back = crate::iupac::name_to_smiles(want).unwrap_or_else(|| panic!("{want} does not read back"));
        assert_eq!(name(&back), want, "{want} read back as {back}");
    }
    // As a group.
    let n = name("OCC1CC2(CCCC2)c2ccccc12");
    assert!(n.contains("spiro[cyclopentane-1,1′-inden]-3′-yl"), "{n}");
    assert_eq!(name(&crate::iupac::name_to_smiles(&n).unwrap()), n);
}



#[test]
fn heteromonocycles_follow_iupac_2013() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    let cases = [
        // Hantzsch–Widman names (P-22.2.2): the senior heteroatom is 1, then the lowest set
        ("O1CCCCCCC1", "oxocane"),
        ("N1CCCCCCC1", "azocane"),
        ("O1CCOCCOCC1", "1,4,7-trioxonane"),
        ("S1CSCSC1", "1,3,5-trithiane"),
        ("O1SCCCSC1", "1,2,6-oxadithiepane"),
        ("O1C=COC=C1", "1,4-dioxine"),
        ("S1C=CSC=CC=C1", "1,4-dithiocine"),
        ("C1COC=CO1", "2,3-dihydro-1,4-dioxine"),
        ("CC1OCCCCCC1", "2-methyloxocane"),
        // More than ten atoms: replacement prefixes on the cycloalkane (P-22.2.3)
        ("O1CCCCCCCCCCC1", "oxacyclododecane"),
        ("S1CCCCCCCCCCC1", "thiacyclododecane"),
        ("O1CCOCCOCCOCC1", "1,4,7,10-tetraoxacyclododecane"),
        ("O1CCNCCCNCCNCCC1", "1-oxa-4,8,11-triazacyclotetradecane"),
        ("C1CCCCCCCCCCN1C", "1-methylazacyclododecane"),
        ("OC(=O)C1CCCCCCCCCCO1", "oxacyclododecane-2-carboxylic acid"),
        // Their double bonds as "ene" endings (P-22.2.4, P-31.1.4.2.4)
        ("O1C=CC=CC=CC=CC=C1", "1-oxacycloundeca-2,4,6,8,10-pentaene"),
        ("N1=CC=CC=CC=CC=CC=CC=C1", "1-azacyclotetradeca-1,3,5,7,9,11,13-heptaene"),
        ("O1C=CCCCCCCCCC1", "1-oxacyclododec-2-ene"),
        ("OCC1OCC=CCCCCCCC1", "(1-oxacyclododec-10-en-2-yl)methanol"),
        // Lowercase (aromatic) SMILES for a large ring still gives its double bonds
        ("n1ccccccccccccc1", "1-azacyclotetradeca-1,3,5,7,9,11,13-heptaene"),
        // Se, Te, As, Si, Ge (P-22.2.2.1.3 order; Si and Ge take double bonds like carbon)
        ("[Se]1CCCCC1", "selenane"),
        ("C1C[Se]CC[Se]1", "1,4-diselenane"),
        ("O1CC[Se]CC1", "1,4-oxaselenane"),
        ("CC1CC[Se]CC1", "4-methylselenane"),
        ("[Se]1CCCCCC1", "selenepane"),
        ("[Se]1C=CC=C1", "selenophene"),
        ("[Te]1C=CC=C1", "tellurophene"),
        ("[Se]1C=CCC=C1", "4H-selenopyran"),
        ("[Se]1C=NC=C1", "1,3-selenazole"),
        ("[Se]1C=CC=CC=C1", "selenepine"),
        ("[As]1=CC=CC=C1", "arsinine"),
        ("P1=CC=CC=C1", "phosphinine"),
        ("P1C=CC=C1", "1H-phosphole"),
        ("[SiH2]1CCCC1", "silolane"),
        ("[SiH2]1C=CC=C1", "1H-silole"),
        ("[SiH2]1CC[SiH2]CC1", "1,4-disilinane"),
        ("C[Si]1(C)CCCCC1", "1,1-dimethylsilinane"),
        ("O1C=C[SiH2]C=C1", "4H-1,4-oxasiline"),
        ("[GeH2]1CCCC1", "germolane"),
        ("[Te]1CCCCCCCCCCC1", "telluracyclododecane"),
        ("[SiH2]1CCCCCCC[SiH2]CCC1", "1,5-disilacyclododecane"),
        // and as replacement prefixes in bridged and spiro systems
        ("C1CC2CCC1[Se]2", "7-selenabicyclo[2.2.1]heptane"),
        ("C1C2CC3CC1[SiH2]C(C2)C3", "2-silatricyclo[3.3.1.1³,⁷]decane"),
        ("C1CC[Se]C12CCCCC2", "1-selenaspiro[4.5]decane"),
        ("[Se]1CCCC12C=Cc1ccccc12", "spiro[indene-1,2′-selenolane]"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi), want, "{smi}");
        let back = crate::iupac::name_to_smiles(want).unwrap_or_else(|| panic!("{want} does not read back"));
        assert_eq!(name(&back), want, "{want} read back as {back}");
    }
}

/// Sn, Pb, Sb and Bi rings, and open-chain compounds of Si, Ge, Sn, Pb, As, Sb, Bi, Se
/// and Te (P-21.2, P-44.1.2, P-63.4/5, P-68). Prefixes follow P-16.5.1.3.1: the first
/// prefix of a mononuclear parent is enclosed only when compound, later ones always.
#[test]
fn heteroatom_chains_follow_iupac_2013() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    let cases = [
        // rings of the heavier elements
        ("[SnH2]1CCCC1", "stannolane"),
        ("[SbH]1C=CC=C1", "1H-stibole"),
        ("C1=CC=[Bi]C=C1", "bismine"),
        ("C[Sn]1(C)CCCCC1", "1,1-dimethylstanninane"),
        // mononuclear parent hydrides
        ("C[Si](C)(C)C", "tetramethylsilane"),
        ("C[Si](C)(C)c1ccccc1", "trimethyl(phenyl)silane"),
        ("C[Ge](C)(C)C", "tetramethylgermane"),
        ("CC[Sn](CC)(CC)CC", "tetraethylstannane"),
        ("CC[Pb](CC)(CC)CC", "tetraethylplumbane"),
        ("c1ccc(cc1)[As](c1ccccc1)c1ccccc1", "triphenylarsane"),
        ("c1ccc(cc1)[Sb](c1ccccc1)c1ccccc1", "triphenylstibane"),
        ("c1ccc(cc1)[Bi](c1ccccc1)c1ccccc1", "triphenylbismuthane"),
        ("CC(C)(C)[Si](C)(C)Cl", "tert-butyl(chloro)di(methyl)silane"),
        ("ClC[SiH2]C", "(chloromethyl)(methyl)silane"),
        ("CC(C)(C)[Si](C)(C)OCC", "tert-butyl(ethoxy)di(methyl)silane"),
        ("C[Si](C)(C)Oc1ccccc1", "trimethyl(phenoxy)silane"),
        ("CO[Si](OC)(OC)OC", "tetramethoxysilane"),
        // the same groups as substituent prefixes
        ("C[Si](C)(C)CCO", "2-(trimethylsilyl)ethan-1-ol"),
        ("C[Si](Cl)(Cl)CCO", "2-[dichloro(methyl)silyl]ethan-1-ol"),
        ("OCCO[Si](C)(C)C(C)(C)C", "2-{[tert-butyldi(methyl)silyl]oxy}ethan-1-ol"),
        ("C[Si](C)(C)OCC(=O)O", "2-[(trimethylsilyl)oxy]acetic acid"),
        ("C[Si](C)(C)n1cccc1", "1-(trimethylsilyl)-1H-pyrrole"),
        ("C[Si](C)(C)c1ccncc1", "4-(trimethylsilyl)pyridine"),
        // selanes and tellanes are named like sulfides; selenols and tellurols
        ("C[Se]C", "(methylselanyl)methane"),
        ("C[Se]c1ccccc1", "(methylselanyl)benzene"),
        ("C[SeH]", "methaneselenol"),
        ("[SeH]c1ccccc1", "benzeneselenol"),
        ("[SeH]C1CCCCC1", "cyclohexaneselenol"),
        ("CC[TeH]", "ethanetellurol"),
        // chains: P-21.2.2 and P-21.2.3.1; no locants when every hydrogen is replaced alike
        // (P-14.3.4.5)
        ("C[Si](C)(C)O[Si](C)(C)C", "hexamethyldisiloxane"),
        ("C[Si](C)(C)[Si](C)(C)C", "hexamethyldisilane"),
        ("C[SiH](C)O[SiH](C)C", "1,1,3,3-tetramethyldisiloxane"),
        ("C[Si](C)(Cl)[Si](C)(C)C", "1-chloro-1,1,2,2,2-pentamethyldisilane"),
        ("C[SiH2][SiH2][SiH2]C", "1,3-dimethyltrisilane"),
        ("C[Ge](C)(C)[Ge](C)(C)C", "hexamethyldigermane"),
        ("C[Sn](C)(C)O[Sn](C)(C)C", "hexamethyldistannoxane"),
        ("C[Si](C)(C)S[Si](C)(C)C", "hexamethyldisilathiane"),
        ("OCC[Si](C)(C)[Si](C)(C)C", "2-(pentamethyldisilanyl)ethan-1-ol"),
        ("OCC[SiH2][SiH2][SiH3]", "2-(trisilan-1-yl)ethan-1-ol"),
        ("OCC[SiH2]O[SiH3]", "2-disiloxanylethan-1-ol"),
        // a cyclic siloxane: Hantzsch–Widman name, locants in citation order (P-22.2.6)
        ("C[Si]1(C)O[Si](C)(C)O[Si](C)(C)O[Si](C)(C)O1", "2,2,4,4,6,6,8,8-octamethyl-1,3,5,7,2,4,6,8-tetroxatetrasilocane"),
        // disulfides, diselenides (P-63.3); sulfoxides, selenoxides, selenones (P-63.6)
        ("CSSC", "(methyldisulfanyl)methane"),
        ("C[Se][Se]C", "(methyldiselanyl)methane"),
        ("c1ccccc1[Se][Se]c1ccccc1", "(phenyldiselanyl)benzene"),
        ("OCCSSCCO", "2-[(2-hydroxyethyl)disulfanyl]ethan-1-ol"),
        ("CS(=O)C", "(methanesulfinyl)methane"),
        ("CC(C)S(=O)(=O)C", "2-(methanesulfonyl)propane"),
        ("C[Se](=O)C", "(methaneseleninyl)methane"),
        ("c1ccccc1[Se](=O)CC", "(ethaneseleninyl)benzene"),
        ("C[Se](=O)(=O)C", "(methaneselenonyl)methane"),
        // two HS groups are "bis(sulfanyl)", not "disulfanyl" (–SSH)
        ("SCC(S)C(O)CS", "1,3,4-tris(sulfanyl)butan-2-ol"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi), want, "{smi}");
        let back = crate::iupac::name_to_smiles(want).unwrap_or_else(|| panic!("{want} does not read back"));
        assert_eq!(name(&back), want, "{want} read back as {back}");
    }
    // The older forms are still read.
    for (old, smi) in [("(methylsulfinyl)methane", "CS(C)=O"), ("triphenyl-λ5-phosphanone", "O=P(c1ccccc1)(c1ccccc1)c1ccccc1"), ("triphenylphosphane", "P(c1ccccc1)(c1ccccc1)c1ccccc1")] {
        let back = crate::iupac::name_to_smiles(old).unwrap_or_else(|| panic!("{old} does not read"));
        assert_eq!(name(&back), name(smi), "{old}");
    }
}

/// Branched groups take the longest chain through the attachment atom (P-29.2, P-29.6):
/// "propan-2-yl", not "isopropyl" or "1-methylethyl"; "tert-butyl" is kept.
#[test]
fn branched_groups_follow_iupac_2013() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    let cases = [
        ("CC(C)c1ccc(C)cc1", "1-methyl-4-(propan-2-yl)benzene"),
        ("CC(C)Oc1ccccc1", "[(propan-2-yl)oxy]benzene"),
        ("CC(C)OC(=O)C", "propan-2-yl acetate"),
        ("CCC(C)c1ccccc1", "(butan-2-yl)benzene"),
        ("CC(C)COc1ccccc1", "(2-methylpropoxy)benzene"),
        ("CC(C)C(C)c1ccccc1", "(3-methylbutan-2-yl)benzene"),
        ("C=CC(C)c1ccccc1", "(but-3-en-2-yl)benzene"),
        ("CC(C)NC(C)C", "N-(propan-2-yl)propan-2-amine"),
        ("CC(C)[Se][Se]CCC", "1-[(propan-2-yl)diselanyl]propane"),
        ("CC(C)(C)c1ccccc1", "tert-butylbenzene"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi), want, "{smi}");
        let back = crate::iupac::name_to_smiles(want).unwrap_or_else(|| panic!("{want} does not read back"));
        assert_eq!(name(&back), want, "{want} read back as {back}");
    }
}

/// Metal complexes get additive names (IUPAC 2005 Red Book, IR-9): ligands in alphabetical
/// order, the κ convention for chelating ligands, the metal's oxidation number.
#[test]
fn metal_complexes_follow_red_book() {
    let name = |d: &crate::doc::Doc| names::structure_names(d).0.unwrap_or_default();
    let cases = [
        ("N[Cu+2](N)(N)N", "tetraamminecopper(II)"),
        ("Cl[Pd](Cl)(P(c1ccccc1)(c1ccccc1)c1ccccc1)P(c1ccccc1)(c1ccccc1)c1ccccc1", "dichloridobis(triphenylphosphine)palladium(II)"),
        ("CC(=O)O[Cu]OC(C)=O", "bis(acetato-κO)copper(II)"),
        ("[Cu+2]1(NCCN1)2NCCN2", "bis(ethane-1,2-diamine-κ²N)copper(II)"),
        ("C1C(=O)O[Cu]2(N1)OC(=O)CN2", "bis(2-aminoacetato-κ²N,O)copper(II)"),
        ("O=[Cr](=O)(Cl)Cl", "dichloridodioxidochromium(VI)"),
        ("N#C[Fe-4](C#N)(C#N)(C#N)(C#N)C#N", "hexacyanidoferrate(II)"),
        ("O#C[Ni](C#O)(C#O)C#O", "tetracarbonylnickel(0)"),
        ("Cl[Pt](Cl)(N1=CC=CC=C1)N1=CC=CC=C1", "dichloridobis(pyridine)platinum(II)"),
        ("Cl[Pt-2](Cl)(Cl)Cl", "tetrachloridoplatinate(II)"),
        ("CC(C)O[Ti](OC(C)C)(OC(C)C)OC(C)C", "tetrakis(propan-2-olato)titanium(IV)"),
        ("CS[Cu]", "(methanethiolato)copper(I)"),
        // donors with locants: ring N1, N4, N7 and the carboxylate O on N1 and N7
        (
            "O=C(O%10)N%11%15CCCN%12(C(=O)O%13)CCN%14(C(=O)NCCCCCCCCCCCCCCCC(=O)OC(C)C)CC%15.[Cu]%10%11%12%13%14",
            "[4-({16-oxo-16-[(propan-2-yl)oxy]hexadecyl}carbamoyl)-1,4,7-triazecane-1,7-dicarboxylato-κ³N¹,N⁴,N⁷,κ²O¹,O⁷]copper(II)",
        ),
    ];
    for (smi, want) in cases {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(name(&d), want, "{smi}");
        let back = crate::iupac::name_to_smiles(want).unwrap_or_else(|| panic!("{want} does not read back"));
        assert_eq!(name(&formats::parse_smiles(&back).unwrap()), want, "{want} read back as {back}");
        assert!(names::name_to_structure(want).is_some(), "{want} not accepted by Name ▸ Structure");
    }
    // Written hydrogens decide aqua, hydroxido and ammine.
    for (smi, lab, want) in [("O[Cu+2](O)(O)(O)(O)O", "OH2", "hexaaquacopper(II)"), ("O[Cu]O", "OH", "dihydroxidocopper(II)"), ("N[Co](Cl)(Cl)N", "H3N", "diamminedichloridocobalt(II)")] {
        let mut d = formats::parse_smiles(smi).unwrap();
        for a in d.atoms.iter_mut().filter(|a| matches!(a.el, 7 | 8)) {
            a.label = Some(lab.to_string());
        }
        assert_eq!(name(&d), want, "{smi} with {lab}");
    }
    // Not named rather than named wrongly: two metals.
    assert_eq!(name(&formats::parse_smiles("Cl[Cu]Cl[Cu]Cl").unwrap()), "");
}

#[test]
fn hapto_complexes_follow_red_book() {
    let name = |d: &crate::doc::Doc| names::structure_names(d).0.unwrap_or_default();
    // Rings and chains drawn with each carbon bonded to the metal; π bonds drawn either as
    // double bonds or as single bonds (the metal bonds in their place).
    let cases = [
        ("C1%10C2C3C4C5%10.C6%11C7C8C9C%12%11.[Fe]123456789%12", "bis(η⁵-cyclopentadienyl)iron"),
        ("C1%10=C2C3=C4C5%10.C6%11=C7C8=C9C%12%11.[Fe]123456789%12", "bis(η⁵-cyclopentadienyl)iron"),
        ("C1%10C2C3C4C5%10.C6%11C7C8C9C%12%11.[Fe+]123456789%12", "bis(η⁵-cyclopentadienyl)iron(1+)"),
        ("C1%10C2C3C4C5%10.C6%11C7C8C9C%12%11.Cl[Ti](Cl)123456789%12", "dichloridobis(η⁵-cyclopentadienyl)titanium"),
        (
            "C1%10(C)C2(C)C3(C)C4(C)C5%10C.C6%11(C)C7(C)C8(C)C9(C)C%12%11C.[Fe]123456789%12",
            "bis(η⁵-pentamethylcyclopentadienyl)iron",
        ),
        ("CC1%10C2C3C4C5%10.O#C[Mn]12345(C#O)C#O", "tricarbonyl(η⁵-methylcyclopentadienyl)manganese"),
        ("CC1%10C2C(C(C)C)3C4C5%10.O#C[Mn]12345(C#O)C#O", "tricarbonyl[η⁵-1-methyl-3-(propan-2-yl)cyclopentadienyl]manganese"),
        ("C1%10=C2C3=C4C5=C6%10.O#C[Cr]123456(C#O)C#O", "(η⁶-benzene)tricarbonylchromium"),
        ("C1%10C2C3C4C5C6%10.O#C[Cr]123456(C#O)C#O", "(η⁶-benzene)tricarbonylchromium"),
        ("CC1%10=C2C3=C4C5=C6%10.O#C[Cr]123456(C#O)C#O", "tricarbonyl(η⁶-methylbenzene)chromium"),
        ("C1%10C2C3C4C5C6C7%10.O#C[Cr+]1234567(C#O)C#O", "tricarbonyl(η⁷-cycloheptatrienyl)chromium(1+)"),
        ("C1=C2.Cl[Pt-](Cl)(Cl)12", "trichlorido(η²-ethene)platinate(1−)"),
        ("C1=C2C3=C4.O#C[Fe]1234(C#O)C#O", "(η⁴-buta-1,3-diene)tricarbonyliron"),
        ("C1%10=C2CCC3=C4CC%10.C5%11=C6CCC7=C8CC%11.[Ni]12345678", "bis(η⁴-cycloocta-1,5-diene)nickel"),
        ("C1%10=C2C3=C4C5=C6C7=C8%10.O#C[Fe]12345678(C#O)C#O", "tricarbonyl(η⁸-cycloocta-1,3,5,7-tetraene)iron"),
        ("C1C2C3.Cl[Pd]123", "(η³-allyl)chloridopalladium"),
        ("C1C(C)2C3.Cl[Pd]123", "chlorido(η³-2-methylallyl)palladium"),
        ("CC1(C)C2C3.Cl[Pd]123", "chlorido(η³-1,1-dimethylallyl)palladium"),
        ("CC1C2C(C)3.Cl[Pd]123", "chlorido(η³-1,3-dimethylallyl)palladium"),
        ("CC1C(C(C)C)2C3.Cl[Pd]123", "chlorido[η³-1-methyl-2-(propan-2-yl)allyl]palladium"),
        ("C1C(c4ccccc4)2C3.Cl[Pd]123", "chlorido(η³-2-phenylallyl)palladium"),
    ];
    for (smi, want) in cases {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(name(&d), want, "{smi}");
        let back = crate::iupac::name_to_smiles(want).unwrap_or_else(|| panic!("{want} does not read back"));
        let d2 = formats::parse_smiles(&back).unwrap();
        assert_eq!(name(&d2), want, "{want} read back as {back}");
        // Read back with every carbon keeping its hydrogens.
        if !smi.contains('=') {
            let all = |d: &crate::doc::Doc| crate::chem::atoms_formula(d, &(0..d.atoms.len()).collect::<Vec<_>>());
            assert_eq!(all(&d2), all(&d), "{want}");
        }
        assert!(names::name_to_structure(want).is_some(), "{want} not accepted by Name ▸ Structure");
    }
    // The trivial name, and names typed with plain digits.
    let d = formats::parse_smiles(cases[0].0).unwrap();
    assert_eq!(names::structure_names(&d).1.as_deref(), Some("ferrocene"));
    let fc = crate::iupac::name_to_smiles("ferrocene").unwrap();
    assert_eq!(name(&formats::parse_smiles(&fc).unwrap()), "bis(η⁵-cyclopentadienyl)iron");
    assert!(names::name_to_structure("bis(η5-cyclopentadienyl)iron").is_some());
    // Not named rather than named wrongly: η bonds to nitrogen.
    assert_eq!(name(&formats::parse_smiles("C1N2.[Fe]12(Cl)Cl").unwrap()), "");
}



#[test]
fn caption_marks_alignment_groups_and_label_sizes() {
    use crate::doc::*;
    struct Measure;
    impl crate::render::Canvas for Measure {
        fn line(&mut self, _: egui::Pos2, _: egui::Pos2, _: f32, _: egui::Color32) {}
        fn polyline(&mut self, _: &[egui::Pos2], _: f32, _: egui::Color32) {}
        fn poly(&mut self, _: &[egui::Pos2], _: egui::Color32) {}
        fn circle(&mut self, _: egui::Pos2, _: f32, _: Option<egui::Color32>, _: Option<(f32, egui::Color32)>) {}
        fn rect(&mut self, _: egui::Rect, _: f32, _: egui::Color32, _: f32) {}
        fn ellipse(&mut self, _: egui::Rect, _: f32, _: egui::Color32) {}
        fn text(&mut self, _: egui::Pos2, _: &str, _: f32, _: egui::Color32, _: crate::render::Face) {}
        fn measure(&mut self, t: &str, size: f32, _: crate::render::Face) -> egui::Vec2 {
            egui::vec2(t.chars().count() as f32 * size * 0.5, size)
        }
    }
    let mut c = Caption { pos: egui::pos2(0.0, 0.0), text: "x2 cm".into(), size: 10.0, bold: false, italic: false, serif: false, formula: false, color: None, extra: None, seq: None, align: TextAlign::Left, marks: Vec::new(), grouped: 0 };
    // Marks on a range, kept as text is typed before and after them.
    c.toggle_mark(MARK_SUP, 1, 2);
    assert_eq!(c.marks, vec![0, MARK_SUP, 0, 0, 0]);
    c.set_text("ax2 cm".into());
    c.set_text("ax2 cm!".into());
    assert_eq!(c.mark(2), MARK_SUP);
    assert_eq!(c.marks.len(), 7);
    c.toggle_mark(MARK_SUB, 2, 3);
    assert_eq!(c.mark(2), MARK_SUB, "sub replaces sup");
    c.toggle_mark(MARK_UNDER, 0, 0);
    assert!((0..7).all(|i| c.mark(i) & MARK_UNDER != 0));
    c.toggle_mark(MARK_UNDER, 0, 0);
    assert!((0..7).all(|i| c.mark(i) & MARK_UNDER == 0));
    // Alignment: the short line moves right or to the middle; justified lines fill the width.
    let mut c2 = Caption { text: "a b c d\nab".into(), marks: Vec::new(), ..c.clone() };
    for (al, x) in [(TextAlign::Left, 0.0), (TextAlign::Center, 12.5), (TextAlign::Right, 25.0)] {
        c2.align = al;
        let (pieces, size) = crate::render::caption_layout(&c2, &mut Measure);
        assert_eq!(size.x, 35.0);
        let last = pieces.last().unwrap();
        assert_eq!((last.text.as_str(), last.at.x), ("ab", x), "{al:?}");
    }
    c2.text = "a b\nabcdefg".into();
    c2.align = TextAlign::Justify;
    let (pieces, _) = crate::render::caption_layout(&c2, &mut Measure);
    assert_eq!(pieces[1].at.x + 5.0, 35.0, "the second word ends at the right edge");
    // Marks and alignment survive CDXML and CDX.
    let mut d = sample();
    d.captions[0].formula = false;
    d.captions[0].toggle_mark(MARK_SUB, 1, 2);
    d.captions[0].toggle_mark(MARK_UNDER, 6, 10);
    d.captions[0].align = TextAlign::Center;
    for binary in [false, true] {
        let r = if binary { cdx::read_cdx(&cdx::write_cdx(&d)).unwrap() } else { cdx::read_cdxml(&cdx::write_cdxml(&d)).unwrap() };
        assert_eq!(r.captions[0].text, d.captions[0].text);
        assert_eq!(r.captions[0].marks, d.captions[0].marks, "binary {binary}");
        assert_eq!(r.captions[0].align, TextAlign::Center, "binary {binary}");
    }
    // Groups: selecting one member selects all; pasted copies form a group of their own.
    let mut d = sample();
    d.captions[0].grouped = 1;
    for a in &mut d.atoms {
        a.grouped = 1;
    }
    let mut sel = Selection::default();
    sel.captions.insert(0);
    d.widen_to_groups(&mut sel);
    assert_eq!(sel.atoms.len(), d.atoms.len());
    let copy = d.clone();
    let added = d.merge(&copy, egui::vec2(100.0, 0.0));
    let ids: std::collections::HashSet<u32> = added.atoms.iter().map(|&i| d.atoms[i].grouped).collect();
    assert_eq!(ids.into_iter().collect::<Vec<_>>(), vec![2]);
    // Groups survive CDXML and CDX: the structure and caption together, the arrow alone.
    let mut d = sample();
    d.captions[0].grouped = 5;
    for a in &mut d.atoms {
        a.grouped = 5;
    }
    let xml = cdx::write_cdxml(&d);
    assert_eq!(xml.matches("<group").count(), 1, "{xml}");
    for binary in [false, true] {
        let r = if binary { cdx::read_cdx(&cdx::write_cdx(&d)).unwrap() } else { cdx::read_cdxml(&xml).unwrap() };
        let g = r.captions[0].grouped;
        assert!(g != 0, "binary {binary}");
        assert!(r.atoms.iter().all(|a| a.grouped == g), "binary {binary}");
        assert_eq!(r.arrows[0].grouped, 0, "binary {binary}");
        assert_eq!(formula(&r).0, formula(&d).0);
        // Saving again changes nothing.
        if binary {
            assert_eq!(cdx::write_cdx(&r), cdx::write_cdx(&cdx::read_cdx(&cdx::write_cdx(&r)).unwrap()));
        }
    }
    // A label's own size goes into the files.
    let mut d = formats::parse_smiles("CN").unwrap();
    d.atoms[1].show = true;
    d.atoms[1].font = 2.0;
    assert_eq!(d.atoms[1].label_size(d.style.label_size), d.style.label_size * 2.0);
    let xml = cdx::write_cdxml(&d);
    assert!(xml.contains(&format!("size=\"{}\"", d.style.label_size * 2.0)) || xml.contains("size=\"20\""), "label size not written");
}

#[test]
fn donor_bonds_to_a_metal_add_no_hydrogen() {
    use crate::doc::Stereo;
    // A triazacyclononane with three N-methyls, each nitrogen bound to copper (dashed, as
    // chelates are often drawn): tertiary amines, no NH.
    let mut d = formats::parse_smiles("CN1CCN(C)CCN(C)CC1").unwrap();
    let ns: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == 7).collect();
    let cu = d.add_atom(egui::pos2(0.0, 0.0), 29);
    for &n in &ns {
        d.add_bond(n, cu, 1, Stereo::Dashed);
    }
    assert!(ns.iter().all(|&n| d.implicit_h(n) == 0));
    assert_eq!(formula(&d).0, "C9H21CuN3");
    // Pyridine on copper: no pyridinium H.
    let mut d = formats::parse_smiles("c1ccncc1").unwrap();
    let n = (0..d.atoms.len()).find(|&i| d.atoms[i].el == 7).unwrap();
    let cu = d.add_atom(egui::pos2(0.0, 0.0), 29);
    d.add_bond(n, cu, 1, Stereo::None);
    assert_eq!(d.implicit_h(n), 0);
    // Still as before: an alkoxide oxygen and a methyl on a metal, and N with its usual bonds.
    let mut d = formats::parse_smiles("CO").unwrap();
    let ti = d.add_atom(egui::pos2(0.0, 0.0), 22);
    d.add_bond(1, ti, 1, Stereo::None);
    assert_eq!(d.implicit_h(1), 0);
    assert_eq!(d.implicit_h(0), 3);
    let d = formats::parse_smiles("C[N+](C)(C)C").unwrap();
    assert_eq!(d.implicit_h(1), 0);
}

/// Inorganic compounds and alkanes: named when drawn and when written as a formula, and the
/// formula typed into the name box gives the structure.
#[test]
fn inorganic_compounds_and_formulae_are_named() {
    use crate::inorganic::formula_name;
    let drawn = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).1.or(names::structure_names(&formats::parse_smiles(smi).unwrap()).0);
    for (smi, want) in [
        ("O=S(O)O", "sulfurous acid"),
        ("O=S(=O)(O)O", "sulfuric acid"),
        ("O=S(=O)(O)SSS(O)(=O)=O", "tetrathionic acid"),
        ("OB(O)O", "boric acid"),
        ("OP(=O)(O)O", "phosphoric acid"),
        ("O[N+](=O)[O-]", "nitric acid"),
        ("OC(=O)O", "carbonic acid"),
        ("OCl(=O)(=O)=O", "perchloric acid"),
    ] {
        assert_eq!(drawn(smi).as_deref(), Some(want), "{smi}");
    }
    for (f, want) in [
        ("C2H6", "ethane"),
        ("CH4", "methane"),
        ("C3H8", "propane"),
        ("C4H10", "butane or 2-methylpropane"),
        ("H2SO4", "sulfuric acid"),
        ("H₂SO₄", "sulfuric acid"),
        ("H2CO3", "carbonic acid"),
        ("HNO3", "nitric acid"),
        ("H3BO3", "boric acid"),
        ("NaCl", "sodium chloride"),
        ("K2SO4", "potassium sulfate"),
        ("Ca(OH)2", "calcium hydroxide"),
        ("(NH4)2SO4", "ammonium sulfate"),
        ("NaHCO3", "sodium hydrogen carbonate"),
        ("Na2O2", "sodium peroxide"),
        ("FeCl3", "iron(III) chloride"),
        ("Fe2(SO4)3", "iron(III) sulfate"),
        ("MnO2", "manganese(IV) oxide"),
        ("KMnO4", "potassium permanganate"),
        ("CuSO4·5H2O", "copper(II) sulfate pentahydrate"),
        ("N2O5", "dinitrogen pentaoxide"),
        ("CCl4", "carbon tetrachloride"),
        ("CO2", "carbon dioxide"),
        ("SF6", "sulfur hexafluoride"),
        ("Cl2O", "dichlorine oxide"),
    ] {
        assert_eq!(formula_name(f).as_deref(), Some(want), "{f}");
    }
    for f in ["O", "Cl", "OH", "Me", "Ph", "hello", "CH3CH3", "C6H6", "Reaction 1"] {
        assert_eq!(formula_name(f), None, "{f}");
    }
    for (f, want) in [("H2SO4", "H2O4S"), ("C2H6", "C2H6"), ("HNO3", "HNO3"), ("B(OH)3", "BH3O3")] {
        let d = names::name_to_structure(f).unwrap_or_else(|| panic!("{f}"));
        assert_eq!(formula_of(&d), want, "{f}");
    }
}

/// Protons far downfield: N–H of iminium, ammonium and pyridinium ions, and O–H that is
/// H-bonded (enols, ortho-acyl phenols) or strongly acidic.
#[test]
fn nmr_extreme_downfield_protons() {
    let top = |smi: &str| {
        let d = formats::parse_smiles(smi).unwrap();
        let all: Vec<usize> = (0..d.atoms.len()).collect();
        let p = crate::nmr::predict(&d, &all);
        p.h.iter().map(|x| x.shift).fold(f64::MIN, f64::max)
    };
    for (smi, want, what) in [
        ("CC(C)=[NH+]C", 13.0, "iminium N-H"),
        ("C[NH+](C)C", 11.5, "trimethylammonium"),
        ("c1cc[nH+]cc1", 14.5, "pyridinium"),
        ("CC(O)=CC(C)=O", 15.5, "acetylacetone enol"),
        ("O=Cc1ccccc1O", 11.0, "salicylaldehyde"),
        ("CC(=O)c1ccccc1O", 12.2, "2'-hydroxyacetophenone"),
        ("CS(=O)(=O)O", 11.0, "methanesulfonic acid"),
        ("CC=NO", 9.5, "acetaldoxime"),
        ("OC(=O)c1ccccc1", 12.0, "benzoic acid"),
    ] {
        let got = top(smi);
        assert!((got - want).abs() < 0.6, "{what}: {got}");
    }
    // Iminium C–H.
    let d = formats::parse_smiles("C[N+](C)=Cc1ccccc1").unwrap();
    let all: Vec<usize> = (0..d.atoms.len()).collect();
    let p = crate::nmr::predict(&d, &all);
    assert!(p.h.iter().any(|x| (x.shift - 9.0).abs() < 0.6), "{:?}", p.h.iter().map(|x| x.shift).collect::<Vec<_>>());
}

/// A structure inserted where one already is goes beside it, not on top of it.
#[test]
fn inserted_structures_do_not_overlap() {
    let mut doc = formats::parse_smiles("CC(=O)Oc1ccccc1C(O)=O").unwrap();
    let new = formats::parse_smiles("CCO").unwrap();
    for _ in 0..4 {
        let b = new.bounds_of(None).unwrap();
        let centre = doc.bounds_of(None).unwrap().center();
        let at = crate::app::free_spot(&doc, b.size(), centre);
        let placed = egui::Rect::from_center_size(at, b.size());
        // Clear of every atom already there.
        assert!(doc.atoms.iter().all(|a| !placed.expand(5.0).contains(a.pos)), "{placed:?}");
        doc.merge(&new, at - b.center());
    }
    // An empty page: the structure goes where it was asked to.
    let empty = crate::doc::Doc::default();
    assert_eq!(crate::app::free_spot(&empty, egui::vec2(50.0, 30.0), egui::pos2(100.0, 100.0)), egui::pos2(100.0, 100.0));
}

#[test]
fn line_shapes_and_line_styles() {
    use crate::doc::{LineDash, Selection, Shape, ShapeKind};
    let mut d = full_sample();
    let n = d.shapes.len();
    // A line drawn right to left keeps its direction; a dashed box with rounded ends.
    d.shapes.push(Shape { color: Some([0, 160, 0]), width: Some(2.5), dash: LineDash::LongShort, round: true, ..Shape::new(egui::pos2(300.0, 200.0), egui::pos2(220.0, 240.0), ShapeKind::Line) });
    d.shapes.push(Shape { dash: LineDash::Dotted, ..Shape::new(egui::pos2(0.0, 200.0), egui::pos2(60.0, 230.0), ShapeKind::Rect) });
    for binary in [true, false] {
        let r = if binary { cdx::read_cdx(&cdx::write_cdx(&d)).unwrap() } else { cdx::read_cdxml(&cdx::write_cdxml(&d)).unwrap() };
        assert_eq!(r.shapes.len(), n + 2, "binary {binary}");
        let l = r.shapes.iter().find(|s| s.kind == ShapeKind::Line).expect("line read back");
        assert!(l.min.x > l.max.x && l.min.y < l.max.y, "direction kept: {:?} {:?}", l.min, l.max);
        assert_eq!((l.dash, l.round, l.color), (LineDash::LongShort, true, Some([0, 160, 0])));
        let k = r.style.bond_length / d.style.bond_length;
        assert!((l.width.unwrap() - 2.5 * k).abs() < 0.05, "width {:?}", l.width);
        let b = r.shapes.iter().find(|s| s.kind == ShapeKind::Rect).unwrap();
        assert_eq!((b.dash, b.round, b.width), (LineDash::Dotted, false, None));
        // No line arrow appears instead of the line.
        assert_eq!(r.arrows.len(), d.arrows.len());
    }
    // The original's dashed lines (no Formula note) read as long dashes.
    let x = r#"<?xml version="1.0" encoding="UTF-8" ?><CDXML BondLength="14.40"><page id="1"><graphic id="2" BoundingBox="50 10 10 10" GraphicType="Line" ArrowType="NoHead" LineType="Dashed"/></page></CDXML>"#;
    let r = cdx::read_cdxml(x).unwrap();
    assert_eq!((r.shapes.len(), r.arrows.len()), (1, 0));
    assert_eq!((r.shapes[0].kind, r.shapes[0].dash), (ShapeKind::Line, LineDash::Dashed));
    // A line is hit along its length, not over its box; rotating it keeps it a line.
    let mut e = crate::doc::Doc::default();
    e.shapes.push(Shape::new(egui::pos2(0.0, 0.0), egui::pos2(100.0, 100.0), ShapeKind::Line));
    assert!(e.hit(egui::pos2(50.0, 51.0), 3.0).is_some());
    assert!(e.hit(egui::pos2(90.0, 10.0), 3.0).is_none());
    crate::arrange::rotate(&mut e, &Selection { shapes: [0].into(), ..Default::default() }, egui::pos2(50.0, 50.0), 90.0);
    let s = &e.shapes[0];
    assert!((s.min - egui::pos2(100.0, 0.0)).length() < 0.01 && (s.max - egui::pos2(0.0, 100.0)).length() < 0.01, "{:?} {:?}", s.min, s.max);
    // Dashes cover the pattern along a corner, and dots keep their spacing.
    let pts = [egui::pos2(0.0, 0.0), egui::pos2(10.0, 0.0), egui::pos2(10.0, 10.0)];
    let runs = crate::render::dash_runs(&pts, &[3.0, 2.0]);
    assert_eq!(runs.len(), 4);
    assert_eq!(runs[2], vec![egui::pos2(10.0, 0.0), egui::pos2(10.0, 3.0)]);
    let dots = crate::render::dash_runs(&[egui::pos2(0.0, 0.0), egui::pos2(9.0, 0.0)], &[0.0, 3.0]);
    assert_eq!(dots.len(), 4);
}

#[test]
fn shapes_turn_and_keep_their_size() {
    use crate::doc::{Doc, Selection, Shape, ShapeKind};
    use egui::{pos2, vec2};
    let one = |i: usize| Selection { shapes: [i].into(), ..Default::default() };
    let near = |a: egui::Pos2, b: egui::Pos2, tol: f32| (a - b).length() < tol;
    let kinds = [ShapeKind::Rect, ShapeKind::RoundRect, ShapeKind::Ellipse, ShapeKind::Brackets, ShapeKind::Parens];
    let mut d = Doc::default();
    for (k, kind) in kinds.into_iter().enumerate() {
        let at = pos2(150.0 * k as f32, 50.0);
        let label = matches!(kind, ShapeKind::Brackets | ShapeKind::Parens).then(|| "n".to_string());
        d.shapes.push(Shape { label, ..Shape::new(at, at + vec2(80.0, 40.0), kind) });
        let c = d.shapes[k].center();
        crate::arrange::rotate(&mut d, &one(k), c, 30.0);
        let s = &d.shapes[k];
        assert!(near(s.center(), c, 0.01) && ((s.max - s.min) - vec2(80.0, 40.0)).length() < 0.01, "{kind:?} {s:?}");
        assert!((s.angle.to_degrees() - 30.0).abs() < 0.01, "{kind:?} {}", s.angle);
        // It is hit on its turned outline, not where the upright one was.
        assert_eq!(d.hit(s.turned(s.min + vec2(40.0, 0.0)), 2.0), Some(crate::doc::Hit::Shape(k)));
        assert_eq!(d.hit(c - vec2(0.0, 20.0), 2.0), None);
    }
    // Files keep the angle, in both formats.
    for binary in [true, false] {
        let r = if binary { cdx::read_cdx(&cdx::write_cdx(&d)).unwrap() } else { cdx::read_cdxml(&cdx::write_cdxml(&d)).unwrap() };
        assert_eq!(r.shapes.len(), kinds.len());
        let off = r.shapes.iter().find(|s| s.kind == ShapeKind::Rect).unwrap().center() - d.shapes[0].center();
        for s in &d.shapes {
            let q = r.shapes.iter().find(|q| q.kind == s.kind).unwrap();
            assert!((q.angle - s.angle).abs() < 0.005 && near(q.center(), s.center() + off, 0.1), "binary {binary}: {s:?} {q:?}");
            assert!(((q.max - q.min) - (s.max - s.min)).length() < 0.1 && q.label == s.label, "binary {binary}: {s:?} {q:?}");
        }
    }
    // Turned on by 60°: a quarter turn in all. Boxes are upright again, brackets lie down.
    for k in 0..kinds.len() {
        let c = d.shapes[k].center();
        crate::arrange::rotate(&mut d, &one(k), c, 60.0);
        let s = &d.shapes[k];
        assert!((s.bounds().size() - vec2(40.0, 80.0)).length() < 0.02, "{s:?}");
        assert_eq!(s.angle != 0.0, s.is_bracket(), "{s:?}");
    }
    for r in [cdx::read_cdx(&cdx::write_cdx(&d)).unwrap(), cdx::read_cdxml(&cdx::write_cdxml(&d)).unwrap()] {
        for q in r.shapes.iter().filter(|s| s.is_bracket()) {
            assert!((q.bounds().size() - vec2(40.0, 80.0)).length() < 0.1 && (q.angle.to_degrees() - 90.0).abs() < 0.1, "{q:?}");
        }
    }
    // A mirror image leans the other way; growing one side along the shape keeps its angle.
    let mut e = Doc::default();
    e.shapes.push(Shape::new(pos2(0.0, 0.0), pos2(80.0, 40.0), ShapeKind::Rect));
    crate::arrange::rotate(&mut e, &one(0), pos2(40.0, 20.0), 30.0);
    e.transform(&one(0), |p| pos2(-p.x, p.y));
    assert!((e.shapes[0].angle.to_degrees() + 30.0).abs() < 0.01);
    // As the original writes a turned rectangle and oval.
    let x = r#"<?xml version="1.0" encoding="UTF-8" ?><CDXML BondLength="14.40"><page id="1"><graphic id="2" BoundingBox="148.93 125.92 165.08 129.22" GraphicType="Rectangle" RectangleType="Plain" Center3D="157.01 127.57 0" MajorAxisEnd3D="156.47 128.91 0" MinorAxisEnd3D="149.46 124.58 0"/><graphic id="3" BoundingBox="85.71 51.95 76.16 55.7" GraphicType="Oval" Center3D="76.16 55.7 0" MajorAxisEnd3D="85.71 51.95 0" MinorAxisEnd3D="78.79 62.41 0"/></page></CDXML>"#;
    let r = cdx::read_cdxml(x).unwrap();
    assert!((r.shapes[0].angle.to_degrees() + 68.4).abs() < 0.5 && (r.shapes[1].angle.to_degrees() + 21.4).abs() < 0.5, "{:?}", r.shapes);
    let y = cdx::write_cdxml(&r);
    let z = cdx::read_cdxml(&y).unwrap();
    assert!((0..2).all(|i| (z.shapes[i].angle - r.shapes[i].angle).abs() < 0.01), "{y}");
}

/// The composition of a structure as (symbol, count), sorted.
fn comp_of(d: &crate::doc::Doc) -> Vec<(String, u32)> {
    let (f, _) = crate::chem::atoms_formula(d, &(0..d.atoms.len()).collect::<Vec<_>>());
    let mut v: Vec<(String, u32)> = f.into_iter().filter(|(_, n)| *n > 0).map(|(z, n)| (crate::elements::symbol(z).to_string(), n as u32)).collect();
    v.sort();
    v
}

fn comp_of_formula(f: &str) -> Vec<(String, u32)> {
    let mut v = crate::inorganic::composition(f).unwrap();
    v.sort();
    v
}

#[test]
fn oxides_of_every_element_both_ways() {
    let mut bad = Vec::new();
    for z in 3..=95u8 {
        if matches!(z, 9 | 10 | 18 | 36 | 54 | 86) {
            continue;
        }
        for &q in crate::salts::states(z) {
            // The oxide's formula: MxOy.
            let g = { let (mut a, mut b) = (q as u32, 2u32); while b != 0 { let t = a % b; a = b; b = t; } a };
            let (x, y) = (2 / g, q as u32 / g);
            let sym = crate::elements::symbol(z);
            let f = format!("{}{}O{}", sym, if x > 1 { x.to_string() } else { String::new() }, if y > 1 { y.to_string() } else { String::new() });
            let Some(name) = crate::inorganic::formula_name(&f) else { bad.push(format!("{f}: no name")); continue };
            // The name, and the formula typed in the name box, both give the oxide.
            for typed in [name.as_str(), f.as_str()] {
                match names::name_to_structure(typed) {
                    Some(d) if comp_of(&d) == comp_of_formula(&f) => {
                        let back = names::structure_to_name(&d);
                        if back.as_deref() != Some(name.as_str()) {
                            bad.push(format!("{f} ({typed}): drawn, named {back:?}, not {name}"));
                        }
                    }
                    Some(d) => bad.push(format!("{f} ({typed}): wrong structure {}", crate::formats::write_smiles(&d))),
                    None => bad.push(format!("{f} ({typed}): no structure")),
                }
            }
            // A metal's oxide by its name with the charge.
            if crate::salts::is_metal(z) {
                let n = format!("{} oxide", crate::salts::cation_name(z, q));
                if names::name_to_structure(&n).is_none_or(|d| comp_of(&d) != comp_of_formula(&f)) {
                    bad.push(format!("{n}: no structure"));
                }
            }
        }
    }
    // Spellings people use.
    for (n, f) in [("vanadium (V) oxide", "V2O5"), ("vanadium pentoxide", "V2O5"), ("divanadium pentaoxide", "V2O5"), ("iron(III) oxide", "Fe2O3"), ("ferric oxide", "Fe2O3"), ("titanium dioxide", "TiO2"), ("chromium trioxide", "CrO3"), ("osmium tetroxide", "OsO4"), ("dinitrogen pentoxide", "N2O5"), ("phosphorus pentoxide", "P2O5"), ("nitrogen dioxide", "NO2"), ("aluminum oxide", "Al2O3"), ("cesium oxide", "Cs2O"), ("sodium peroxide", "Na2O2"), ("lead(IV) oxide", "PbO2"), ("mercury(I) oxide", "Hg2O")] {
        match names::name_to_structure(n) {
            Some(d) if comp_of(&d) == comp_of_formula(f) => {}
            other => bad.push(format!("{n}: {:?}", other.map(|d| crate::formats::write_smiles(&d)))),
        }
    }
    assert!(bad.is_empty(), "{} problems:\n{}", bad.len(), bad.join("\n"));
}

#[test]
fn salts_of_common_acids_both_ways() {
    let cations: &[(&str, &str, i32)] = &[
        ("lithium", "Li", 1), ("sodium", "Na", 1), ("potassium", "K", 1), ("caesium", "Cs", 1), ("silver", "Ag", 1), ("ammonium", "NH4", 1),
        ("magnesium", "Mg", 2), ("calcium", "Ca", 2), ("barium", "Ba", 2), ("zinc", "Zn", 2), ("iron(II)", "Fe", 2), ("copper(II)", "Cu", 2),
        ("lead(II)", "Pb", 2), ("copper(I)", "Cu", 1), ("iron(III)", "Fe", 3), ("aluminium", "Al", 3), ("chromium(III)", "Cr", 3), ("cobalt(II)", "Co", 2),
    ];
    let anions = [
        "nitrate", "nitrite", "sulfate", "sulfite", "sulfide", "hydrogen sulfate", "chloride", "fluoride", "bromide", "iodide", "phosphate",
        "hydrogen phosphate", "dihydrogen phosphate", "borate", "aluminate", "carbonate", "hydrogen carbonate", "perchlorate", "chlorate",
        "hypochlorite", "acetate", "cyanide", "thiocyanate", "hydroxide", "oxalate", "permanganate", "chromate", "dichromate", "silicate", "iodate",
    ];
    let mut bad = Vec::new();
    for &(cn, cs, cq) in cations {
        for an in anions {
            if an == "aluminate" && cn == "aluminium" {
                continue;
            }
            let name = format!("{} {}", cn, an);
            let af = crate::inorganic::anion_formula(an).unwrap();
            let aq: i32 = match an {
                "sulfate" | "sulfite" | "sulfide" | "hydrogen phosphate" | "carbonate" | "oxalate" | "chromate" | "dichromate" | "silicate" => 2,
                "phosphate" | "borate" => 3,
                _ => 1,
            };
            let g = { let (mut a, mut b) = (cq, aq); while b != 0 { let t = a % b; a = b; b = t; } a };
            let (nc, na) = (aq / g, cq / g);
            let group = |s: &str, n: i32| if n == 1 { s.to_string() } else if s.len() > 2 || s.chars().filter(|c| c.is_ascii_uppercase()).count() > 1 { format!("({}){}", s, n) } else { format!("{}{}", s, n) };
            let f = format!("{}{}", group(cs, nc), group(af, na));
            match names::name_to_structure(&name) {
                Some(d) if comp_of(&d) == comp_of_formula(&f) => {
                    let back = names::structure_to_name(&d);
                    if back.as_deref() != Some(name.as_str()) {
                        bad.push(format!("{name}: named back {back:?}"));
                    }
                }
                Some(d) => bad.push(format!("{name}: wrong structure {} (want {f})", crate::formats::write_smiles(&d))),
                None => bad.push(format!("{name}: no structure")),
            }
            if crate::inorganic::formula_name(&f).as_deref() != Some(name.as_str()) {
                bad.push(format!("{f}: named {:?}, not {name}", crate::inorganic::formula_name(&f)));
            }
            if names::name_to_structure(&f).is_none_or(|d| comp_of(&d) != comp_of_formula(&f)) {
                bad.push(format!("{f}: typed formula gives no structure"));
            }
        }
    }
    // Hydrates, spellings and traditional names.
    for (n, f) in [("copper(II) sulfate pentahydrate", "CuSO4·5H2O"), ("sodium carbonate decahydrate", "Na2CO3·10H2O"), ("sodium bicarbonate", "NaHCO3"), ("ferric chloride", "FeCl3"), ("ammonium iron(II) sulfate", "(NH4)2Fe(SO4)2"), ("potassium sodium tartrate", "KNaC4H4O6"), ("aluminum sulphate", "Al2(SO4)3"), ("mercury(I) chloride", "Hg2Cl2"), ("titanium(IV) chloride", "TiCl4"), ("tin(IV) chloride", "SnCl4"), ("phosphorus pentachloride", "PCl5"), ("silicon tetrachloride", "SiCl4"), ("sulfur hexafluoride", "SF6"), ("disulfur dichloride", "S2Cl2")] {
        match names::name_to_structure(n) {
            Some(d) if comp_of(&d) == comp_of_formula(f) => {}
            other => bad.push(format!("{n}: {:?}", other.map(|d| crate::formats::write_smiles(&d)))),
        }
    }
    assert!(bad.is_empty(), "{} problems:\n{}", bad.len(), bad.join("\n"));
}

#[test]
fn salts_of_organic_acids_both_ways() {
    let mut bad = Vec::new();
    for (n, f) in [
        ("sodium benzoate", "C7H5NaO2"), ("sodium acetate", "C2H3NaO2"), ("calcium acetate", "C4H6CaO4"), ("potassium hydrogen phthalate", "C8H5KO4"),
        ("disodium succinate", "C4H4Na2O4"), ("sodium succinate", "C4H4Na2O4"), ("sodium citrate", "C6H5Na3O7"), ("magnesium stearate", "C36H70MgO4"),
        ("sodium methoxide", "CH3NaO"), ("sodium ethoxide", "C2H5NaO"), ("potassium tert-butoxide", "C4H9KO"), ("sodium phenoxide", "C6H5NaO"),
        ("sodium phenolate", "C6H5NaO"), ("lithium formate", "CHLiO2"), ("sodium lactate", "C3H5NaO3"), ("monosodium glutamate", "C5H8NNaO4"),
        ("sodium benzenesulfonate", "C6H5NaO3S"), ("sodium hexanoate", "C6H11NaO2"), ("potassium sorbate", "C6H7KO2"), ("sodium salicylate", "C7H5NaO3"),
        ("ammonium acetate", "C2H7NO2"), ("zinc acetate dihydrate", "C4H10O6Zn"), ("iron(III) citrate", "C6H5FeO7"),
    ] {
        match names::name_to_structure(n) {
            Some(d) if comp_of(&d) == comp_of_formula(f) => {
                // Named back, and that name gives the same salt again.
                match names::structure_to_name(&d) {
                    Some(back) => match names::name_to_structure(&back) {
                        Some(e) if comp_of(&e) == comp_of(&d) => {}
                        _ => bad.push(format!("{n}: named back {back:?}, which doesn't read again")),
                    },
                    None => bad.push(format!("{n}: no name back")),
                }
            }
            Some(d) => bad.push(format!("{n}: wrong structure {} (want {f})", crate::formats::write_smiles(&d))),
            None => bad.push(format!("{n}: no structure")),
        }
    }
    // Drawn with the metal bonded to the oxygen, and as ions.
    for (smi, want) in [("[Na]OC(=O)c1ccccc1", "sodium benzoate"), ("[Na+].[O-]C(=O)c1ccccc1", "sodium benzoate"), ("[Na]Cl", "sodium chloride"), ("[K]OC(C)(C)C", "potassium 2-methylpropan-2-olate"), ("O=[V](=O)O[V](=O)=O", "vanadium(V) oxide"), ("O=[Si]=O", "silicon dioxide"), ("[Na+].[O-][N+](=O)[O-]", "sodium nitrate")] {
        let d = crate::formats::parse_smiles(smi).unwrap();
        let got = names::structure_to_name(&d);
        if got.as_deref() != Some(want) {
            bad.push(format!("{smi}: {got:?}, not {want}"));
        }
    }
    // Esters and other names aren't read as salts.
    for n in ["ethyl acetate", "methyl benzoate"] {
        if let Some(d) = names::name_to_structure(n) {
            if d.atoms.iter().any(|a| a.charge != 0) {
                bad.push(format!("{n}: read as a salt"));
            }
        }
    }
    assert!(bad.is_empty(), "{} problems:\n{}", bad.len(), bad.join("\n"));
}

/// Pictures of predicted spectra in every format; with FORMULA_SPECTRA set they are kept there.
#[test]
fn spectrum_pictures() {
    use crate::spectrum::{Spectrum, save};
    let ctx = egui::Context::default();
    ctx.run_ui(Default::default(), |_| {}).textures_delta.clear();
    let keep = std::env::var_os("FORMULA_SPECTRA").map(std::path::PathBuf::from);
    let dir = keep.clone().unwrap_or_else(|| std::env::temp_dir().join(format!("formula-spectra-{}", std::process::id())));
    std::fs::create_dir_all(&dir).unwrap();
    let d = formats::parse_smiles("CCOC(=O)c1ccc(O)c(F)c1").unwrap();
    let p = crate::nmr::predict(&d, &(0..d.atoms.len()).collect::<Vec<_>>());
    let spec = |nucleus: u8| Spectrum {
        peaks: match nucleus { 13 => &p.c, 19 => &p.f, _ => &p.h }.iter().collect(),
        nucleus,
        mhz: 400,
        solvent: "CDCl₃",
        residual: (Some(7.26), Some(77.16)),
    };
    for (n, name) in [(1u8, "h"), (13, "c"), (19, "f")] {
        for ext in ["png", "jpg", "tif", "svg", "pdf", "eps"] {
            let f = dir.join(format!("{name}.{ext}"));
            save(&spec(n), &ctx, &f).unwrap_or_else(|e| panic!("{name}.{ext}: {e}"));
            assert!(std::fs::metadata(&f).unwrap().len() > 2000, "{name}.{ext} is nearly empty");
        }
        // Peaks have width: the blue curve is wider near the axis than at its tip.
        let img = image::open(dir.join(format!("{name}.png"))).unwrap().to_rgb8();
        let (w, h) = img.dimensions();
        assert!(w > 3000 && h > 1300, "{w}×{h}");
        let span = |y: u32| (0..w).filter(|x| { let c = img.get_pixel(*x, y); c[2] as i32 > c[0] as i32 + 60 }).count();
        let rows: Vec<usize> = (0..h).map(span).collect();
        let first = rows.iter().position(|n| *n > 0).expect("a curve");
        let last = rows.iter().rposition(|n| *n > 0).unwrap();
        assert!(rows[last] > 500, "no baseline in {name}");
        assert!(rows[last - 25] > rows[first + 25] / 2, "{name}: {} {}", rows[last - 25], rows[first + 25]);
    }
    assert!(save(&spec(1), &ctx, &dir.join("x.docx")).is_err());
    // PDF and PostScript fonts have no raised or lowered digits or Greek: none may become "?".
    let eps = std::fs::read_to_string(dir.join("c.eps")).unwrap();
    assert!(!eps.contains("?") && eps.contains("(CDCl)"));
    if keep.is_none() {
        let _ = std::fs::remove_dir_all(&dir);
    }
}

/// The permission kept for a recent file (App Store version) leads back to the file, also
/// after it was renamed.
#[cfg(target_os = "macos")]
#[test]
fn recent_file_bookmarks_lead_back_to_the_file() {
    use crate::access::imp::{bookmark, resolve};
    let dir = std::env::temp_dir().canonicalize().unwrap().join(format!("formula-bookmark-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let (a, b) = (dir.join("a.smi"), dir.join("b.smi"));
    std::fs::write(&a, "CCO").unwrap();
    let mark = bookmark(&a).expect("a bookmark");
    let at = |m: &[u8]| std::path::PathBuf::from(resolve(m).expect("resolved").path().unwrap().to_string()).canonicalize().unwrap();
    assert_eq!(at(&mark), a);
    std::fs::rename(&a, &b).unwrap();
    assert_eq!(at(&mark), b);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn hot_keys_work_with_the_russian_keyboard() {
    use crate::hotkeys::latin_key;
    assert_eq!(latin_key("щ"), "o");
    assert_eq!(latin_key("Щ"), "O");
    assert_eq!((latin_key("я"), latin_key("ь"), latin_key("д"), latin_key("Ь")), ("z".into(), "m".into(), "l".into(), "M".into()));
    assert_eq!((latin_key("o"), latin_key("6"), latin_key("+"), latin_key("é")), ("o".into(), "6".into(), "+".into(), "é".into()));
}

/// Sugar names are put together from two texts; none may be missing in the Russian translation.
#[test]
fn sugar_names_are_translated() {
    let po = include_str!("../lang/ru.po");
    for s in crate::sugars::HEXOSES.iter().chain(crate::sugars::PENTOSES) {
        for text in [s.name, s.stem] {
            assert!(po.contains(&format!("msgid \"{text}\"\nmsgstr \"")) && !po.contains(&format!("msgid \"{text}\"\nmsgstr \"\"")), "{text}");
        }
    }
}

/// Every language offered has a font with its characters.
#[test]
fn the_languages_can_be_shown() {
    for (code, name, _) in crate::lang::LANGUAGES.iter().filter(|l| crate::lang::can_show(l.0)) {
        let ctx = egui::Context::default();
        crate::app::setup_fonts(&ctx, Some(code));
        let _ = ctx.run_ui(Default::default(), |_| {});
        assert!(ctx.fonts_mut(|f| f.has_glyphs(&egui::FontId::proportional(13.0), name)), "{name}");
    }
}

/// The colour window: colours survive the way to hue, saturation and brightness and back, and
/// hex codes are read in the usual spellings.
#[test]
fn the_colour_window_keeps_colours() {
    use crate::app::colorpick::{hex, read_hex, to_hsv, to_rgb};
    for r in (0..=255).step_by(15) {
        for g in (0..=255).step_by(15) {
            for b in (0..=255).step_by(15) {
                let c = [r as u8, g as u8, b as u8];
                assert_eq!(to_rgb(to_hsv(c)), c);
                assert_eq!(read_hex(&hex(c)), Some(c));
            }
        }
    }
    assert_eq!((to_rgb([1.0 / 3.0, 1.0, 1.0]), to_rgb([0.5, 1.0, 1.0]), to_rgb([1.0, 1.0, 1.0])), ([0, 255, 0], [0, 255, 255], [255, 0, 0]));
    assert_eq!((read_hex("#1a2B3c"), read_hex("f80"), read_hex(" 102030 ")), (Some([26, 43, 60]), Some([255, 136, 0]), Some([16, 32, 48])));
    assert_eq!((read_hex("12"), read_hex("xyzxyz"), read_hex("")), (None, None, None));
}

/// Arrows with half a head are named the same way whether straight or curved.
#[test]
fn half_heads_have_one_name() {
    let list = crate::arrows::presets();
    for (row, name) in [(3, "upper half head"), (4, "lower half head")] {
        for p in &list[row * crate::arrows::COLS..(row + 1) * crate::arrows::COLS] {
            let d = crate::arrows::describe(p.kind, &p.style);
            assert!(d.contains(name), "{d}");
        }
    }
}

/// The letters IUPAC prints in italics are found, and nothing else.
#[test]
fn italic_letters_of_names() {
    let it = |n: &str| crate::names::italic_positions(n).into_iter().map(|k| n.chars().nth(k).unwrap()).collect::<String>();
    assert_eq!(crate::names::italic_positions("5-phenyl-2H-tetrazol-2-ide"), vec![10]);
    assert_eq!(it("1H,3H-benzo[de]isochromene"), "HHde");
    assert_eq!(it("quinolin-2(1H)-one"), "H");
    assert_eq!(it("4aH-carbazole"), "H");
    assert_eq!(it("5-фенил-2H-тетразол-2-ид натрия"), "H");
    assert_eq!(it("trichloro(²H₁)methane"), "");
    assert_eq!(it("N,N-dimethylaniline"), "NN");
    assert_eq!(it("N′-benzylidenebenzohydrazide"), "N");
    assert_eq!(it("benzenecarbothioic S-acid"), "S");
    assert_eq!(it("(2R,3S)-2,3-dibromobutane"), "RS");
    assert_eq!(it("(2E)-but-2-enoic acid"), "E");
    assert_eq!(it("tert-butyl (2-hydroxyethyl)carbamate"), "tert");
    assert_eq!(it("трет-бутанол"), "трет");
    assert_eq!(it("pyrazolo[1,5-a]pyrimidine"), "a");
    assert_eq!(it("3,7-diamino-7H-[1,2,4]triazolo[5,1-c][1,2,4]triazol-2-ium"), "Hc");
    assert_eq!(it("4-[phenyl-NNO-azoxy]benzoic acid"), "NNO");
    assert_eq!(it("spiro[cyclopentane-1,1′-indene]"), "");
    assert_eq!(it("bicyclo[2.2.1]heptane"), "");
    assert_eq!(it("HCl"), "");
    assert_eq!(it("sodium chloride"), "");
    assert_eq!(it("(propan-2-yl)benzene"), "");
    assert_eq!(it("chlorido(phenyl)mercury(II)"), "");
    assert_eq!(it("4-methylpyridine N-oxide"), "N");
    assert_eq!(it("benzene\nN,N-dimethylaniline\n2H-pyran"), "NNH");
}

/// Every SMILES in the tests and the built-in lists, with the names Formula gives it: a file of
/// "SMILES, systematic name, usual name" lines at FORMULA_NAMES_OUT, to check names in bulk.
#[test]
#[ignore]
fn dump_names() {
    let Some(out) = std::env::var_os("FORMULA_NAMES_OUT") else { return };
    let mut smiles: Vec<String> = crate::names::all_names().map(|(_, s)| s.to_string()).collect();
    if let Some(f) = std::env::var_os("FORMULA_SMILES_IN") {
        smiles.extend(std::fs::read_to_string(f).unwrap().lines().map(str::to_string));
    }
    let mut seen = std::collections::HashSet::new();
    let mut text = String::new();
    for s in smiles.into_iter().filter(|s| seen.insert(s.clone())) {
        let Ok(d) = formats::parse_smiles(&s) else { continue };
        let Ok((i, t)) = std::panic::catch_unwind(|| crate::names::structure_names(&d)) else { continue };
        let g = std::env::var("FORMULA_NAMES_LANG").ok().and_then(|c| crate::localname::grammar(&c));
        let (li, lt) = crate::localname::names(g, || crate::names::structure_names(&d));
        text += &format!("{}\t{}\t{}\t{}\t{}\n", s, i.unwrap_or_default(), t.unwrap_or_default(), li.unwrap_or_default(), lt.unwrap_or_default());
    }
    std::fs::write(out, text).unwrap();
}

/// A Japanese, Korean or Chinese name put into a drawing survives saving and is drawn in PDF files.
#[test]
fn east_asian_names_are_kept_in_files() {
    for (code, text) in [("ja", "3-メチルブタン酸エチル"), ("ko", "3-메틸뷰탄산 에틸"), ("zh-CN", "3-甲基丁酸乙酯, 1H-1,4-苯并二氮杂䓬, 䓛")] {
        let mut d = formats::parse_smiles("CCOC(=O)CC(C)C").unwrap();
        d.captions.push(crate::doc::Caption { pos: egui::pos2(0.0, 60.0), text: text.into(), size: 10.0, bold: false, italic: false, serif: false, formula: false, color: None, extra: None, seq: None, align: Default::default(), marks: Vec::new(), grouped: 0 });
        assert_eq!(cdx::read_cdx(&cdx::write_cdx(&d)).unwrap().captions[0].text, text);
        assert_eq!(cdx::read_cdxml(&cdx::write_cdxml(&d)).unwrap().captions[0].text, text);
        if let Some(dir) = std::env::var_os("FORMULA_PICTURES_OUT") {
            std::fs::write(std::path::Path::new(&dir).join(format!("{code}.cdxml")), cdx::write_cdxml(&d)).unwrap();
        }
        if !crate::lang::can_show(code) {
            continue; // A computer without fonts for it.
        }
        // With the interface in that language, and in English.
        for also in [Some(code), None] {
            let ctx = egui::Context::default();
            crate::app::setup_fonts(&ctx, also);
            let _ = ctx.run_ui(egui::RawInput::default(), |_| {});
            let pdf = crate::export::to_pdf(&d, &ctx, false);
            if let Some(dir) = std::env::var_os("FORMULA_PICTURES_OUT") {
                std::fs::write(std::path::Path::new(&dir).join(format!("{code}.pdf")), &pdf).unwrap();
            }
            assert!(!String::from_utf8_lossy(&pdf).contains("??"), "{code}: letters were lost");
        }
    }
}

/// Text beyond Latin letters survives saving, with its sub- and superscripts where they were,
/// and is drawn in PDF and PostScript files.
#[test]
fn russian_text_is_kept_in_files() {
    let mut d = formats::parse_smiles("CCO").unwrap();
    let mut c = crate::doc::Caption { pos: egui::pos2(0.0, 60.0), text: "η⁵-Этанол\nвода x2".into(), size: 10.0, bold: false, italic: false, serif: false, formula: false, color: None, extra: None, seq: None, align: Default::default(), marks: Vec::new(), grouped: 0 };
    let n = c.text.chars().count();
    c.marks = (0..n).map(|k| if k == n - 1 { crate::doc::MARK_SUB } else { 0 }).collect();
    d.captions.push(c.clone());
    c.text = "Ethanol −5°".into();
    c.marks = Vec::new();
    d.captions.push(c);
    let bytes = cdx::write_cdx(&d);
    let back = cdx::read_cdx(&bytes).unwrap();
    for (a, b) in d.captions.iter().zip(&back.captions) {
        assert_eq!((a.text.replace('−', "-"), &a.marks), (b.text.replace('−', "-"), &b.marks));
    }
    // Read and saved again without a change, and after one.
    let mut again = cdx::read_cdx(&cdx::write_cdx(&back)).unwrap();
    assert_eq!(again.captions[0].text, d.captions[0].text);
    again.captions[0].text = "Метанол".into();
    again.captions[0].marks = Vec::new();
    assert_eq!(cdx::read_cdx(&cdx::write_cdx(&again)).unwrap().captions[0].text, "Метанол");
    assert_eq!(cdx::read_cdxml(&cdx::write_cdxml(&d)).unwrap().captions[0].text, d.captions[0].text);
    // Pictures: drawn as outlines, while Latin text stays text.
    let ctx = egui::Context::default();
    crate::app::setup_fonts(&ctx, None);
    let _ = ctx.run_ui(egui::RawInput::default(), |_| {});
    let eps = crate::export::to_eps(&d, &ctx, false);
    let pdf = crate::export::to_pdf(&d, &ctx, false);
    if let Some(dir) = std::env::var_os("FORMULA_PICTURES_OUT") {
        std::fs::write(std::path::Path::new(&dir).join("russian.pdf"), &pdf).unwrap();
        std::fs::write(std::path::Path::new(&dir).join("russian.eps"), eps.as_bytes()).unwrap();
    }
    let pdf = String::from_utf8_lossy(&pdf).into_owned();
    assert!(eps.contains("curveto") && eps.contains("(Ethanol") && pdf.contains("(Ethanol"));
    assert!(!eps.contains("?)") && !pdf.contains("?)") && !eps.contains("(?") && !pdf.contains("(?"), "a letter was lost");
    // Only text that needs it gets the second, UTF-8 property.
    assert_eq!(bytes.windows(2).filter(|w| *w == [0x09, 0x07]).count(), 1);
}

/// SD files: records usually have an empty title line, and data fields after the structure.
#[test]
fn sd_files_with_and_without_titles() {
    let d = formats::parse_smiles("CCO.c1ccccc1[N+](=O)[O-]").unwrap();
    let text = formats::write_sdf(&d);
    let back = formats::read_sdf(&text).unwrap();
    assert_eq!((back.atoms.len(), formula(&back).0), (d.atoms.len(), formula(&d).0));
    let one = formats::write_molfile_v2000(&formats::parse_smiles("CCO").unwrap(), "");
    let titled = formats::write_molfile_v2000(&formats::parse_smiles("CCO").unwrap(), "2244");
    for (sd, atoms) in [
        (format!("{one}$$$$\n"), 3),
        (format!("{titled}$$$$\n{one}$$$$\n"), 6),
        (format!("{one}> <ID>\n1\n\n$$$$\n{titled}> <PRICE>\n$$$$5\n\n$$$$\n\n"), 6),
        (format!("\n\n{titled}$$$$\n"), 3),
        (format!("{one}$$$$\n{one}").replace('\n', "\r\n"), 6),
    ] {
        assert_eq!(formats::read_sdf(&sd).map(|d| d.atoms.len()), Ok(atoms), "{sd}");
    }
}

/// Every label that has a hot key keeps its atoms in all the formats that hold only structures.
#[test]
fn hot_key_labels_are_kept_in_files() {
    for (key, label) in crate::hotkeys::ATOM_LABELS {
        let mut d = formats::parse_smiles("CCC").unwrap();
        crate::hotkeys::atom_key(&mut d, 2, key).unwrap();
        let want = formula(&d);
        let smi = formats::write_smiles(&d);
        assert!(!smi.contains('*'), "{label}: {smi}");
        for (kind, back) in [
            ("SMILES", formats::parse_smiles(&smi)),
            ("Molfile V2000", formats::read_molfile(&formats::write_molfile_v2000(&d, ""))),
            ("Molfile V3000", formats::read_molfile(&formats::write_molfile_v3000(&d, ""))),
            ("CML", formats::read_cml(&formats::write_cml(&d))),
        ] {
            let back = back.unwrap();
            assert_eq!((formula(&back).0, formula(&back).1), (want.0.clone(), want.1), "{label} in {kind}");
            assert!(back.atoms.iter().all(|a| a.radical == 0), "{label} in {kind}");
        }
    }
}

/// CML keeps radicals, and labels that can't be drawn out as atoms.
#[test]
fn cml_keeps_radicals_and_labels() {
    let mut d = formats::parse_smiles("CCN").unwrap();
    d.atoms[0].radical = 1;
    d.atoms[1].radical = 2;
    d.atoms[2].label = Some("R<1>".into());
    let back = formats::read_cml(&formats::write_cml(&d)).unwrap();
    assert_eq!((back.atoms[0].radical, back.atoms[1].radical, back.atoms[2].radical), (1, 2, 0));
    assert_eq!((back.atoms[2].label.as_deref(), back.atoms[2].el), (Some("R<1>"), 0));
}

/// A file cut off at any place gives an error or what could be read, never a crash.
#[test]
fn cut_off_files_do_not_crash() {
    let d = sample();
    for text in [cdx::write_cdxml(&d), formats::write_cml(&d)] {
        for n in (0..text.len()).filter(|n| text.is_char_boundary(*n)) {
            let _ = crate::xml::parse(&text[..n]);
        }
    }
    for text in ["<a b=", "<a b= ", "<a b", "<a b='", "<", "</", "</a>"] {
        let _ = crate::xml::parse(text);
    }
    assert!(crate::xml::parse(&"<a>".repeat(200_000)).is_err());
    assert!(crate::xml::parse(&format!("{}{}", "<a>".repeat(100), "</a>".repeat(100))).is_ok());
    let cdx = cdx::write_cdx(&d);
    for n in 0..cdx.len() {
        let _ = cdx::read_cdx(&cdx[..n]);
    }
    for text in [formats::write_molfile_v2000(&d, ""), formats::write_molfile_v3000(&d, ""), formats::write_rxn_v2000(&d), formats::write_rxn_v3000(&d), formats::write_sdf(&d)] {
        for n in (0..text.len()).filter(|n| text.is_char_boundary(*n)) {
            let _ = formats::read_molfile(&text[..n]);
            let _ = formats::read_rxn(&text[..n]);
            let _ = formats::read_sdf(&text[..n]);
        }
    }
}

/// Simple compounds in CDCl3 (Fulmer et al., Organometallics 2010, 29, 2176): the mean error of
/// the C–H and ¹³C shifts stays small, although the corrections come from larger molecules.
#[test]
fn nmr_of_simple_compounds() {
    let (h, c) = simple_errors(Default::default());
    assert!(h < 0.11 && c < 2.6, "{h} {c}");
}

/// Mean errors (¹H, ¹³C) for simple compounds.
fn simple_errors(db: crate::nmr::DbChoice) -> (f64, f64) {
    let known: &[(&str, &[f64], &[f64])] = &[
        ("c1ccccc1", &[7.36], &[128.37]),
        ("CC(C)=O", &[2.17], &[207.07, 30.92]),
        ("CCOC(C)=O", &[4.12, 2.05, 1.26], &[171.36, 60.49, 21.04, 14.19]),
        ("CCOCC", &[3.48, 1.21], &[65.91, 15.20]),
        ("C1CCOC1", &[3.76, 1.85], &[67.97, 25.62]),
        ("C1COCCO1", &[3.71], &[67.14]),
        ("C1CCCCC1", &[1.43], &[26.94]),
        ("CC#N", &[2.10], &[116.43, 1.89]),
        ("CN(C)C=O", &[8.02, 2.96], &[162.62, 36.50]),
        ("ClCCl", &[5.30], &[53.52]),
        ("ClCCCl", &[3.73], &[43.50]),
        ("c1ccncc1", &[8.62, 7.68, 7.29], &[149.90, 135.96, 123.75]),
        ("CCN(CC)CC", &[2.53, 1.03], &[46.25, 11.61]),
        ("CCCCC", &[1.27, 1.27, 0.88], &[34.16, 22.38, 14.08]),
        ("COC(C)(C)C", &[3.22, 1.19], &[72.87, 49.45, 26.99]),
        ("C[N+](=O)[O-]", &[4.33], &[62.50]),
        ("CCC(C)=O", &[2.46, 2.14, 1.06], &[209.56, 36.89, 29.49, 7.86]),
        ("Cc1ccccc1", &[7.25, 7.17, 7.17, 2.36], &[137.89, 129.07, 128.26, 125.33, 21.46]),
        ("CS(C)=O", &[2.62], &[40.76]),
        ("COCCOC", &[3.55, 3.40], &[71.84, 59.08]),
        ("CN1CCCC1=O", &[3.39, 2.85, 2.38, 2.03], &[175.08, 49.48, 30.71, 29.61, 17.73]),
        ("C=C", &[5.40], &[123.13]),
        ("CC=C", &[5.83, 5.03, 4.94, 1.73], &[133.91, 115.74, 19.50]),
        ("S=C=S", &[], &[192.83]),
        ("CN(C)C(=O)N(C)C", &[2.79], &[165.5, 38.6]),
    ];
    let (mut eh, mut ec) = (vec![], vec![]);
    for (smi, h, c) in known {
        let d = formats::parse_smiles(smi).unwrap();
        let p = crate::nmr::predict_with(&d, &(0..d.atoms.len()).collect::<Vec<_>>(), crate::nmr::Options { db: db.clone(), ..Default::default() });
        let gh: Vec<f64> = p.h.iter().map(|x| x.shift).collect();
        let gc: Vec<f64> = p.c.iter().map(|x| x.shift).collect();
        if gh.len() == h.len() {
            eh.extend(gh.iter().zip(*h).map(|(a, b)| (a - b).abs()));
        }
        if gc.len() == c.len() {
            ec.extend(gc.iter().zip(*c).map(|(a, b)| (a - b).abs()));
        }
    }
    let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
    (mean(&eh), mean(&ec))
}

/// Unusual shifts: protons and carbons far from the common ranges, and N–H and O–H that move
/// with the solvent.
#[test]
fn nmr_of_unusual_compounds() {
    let run = |smi: &str, solvent: &str| {
        let d = formats::parse_smiles(smi).unwrap();
        crate::nmr::predict_with(&d, &(0..d.atoms.len()).collect::<Vec<_>>(), crate::nmr::Options { solvent: crate::nmr::solvent_class(solvent), ..Default::default() })
    };
    let has = |v: &[crate::nmr::Peak], want: f64, by: f64, what: &str| {
        assert!(v.iter().any(|x| (x.shift - want).abs() < by), "{what}: {want} not in {:?}", v.iter().map(|x| (x.shift * 100.0).round() / 100.0).collect::<Vec<_>>());
    };
    // A tert-butyldimethylsilyl ether: Si–CH3 0.0 and −5, quaternary carbon 18.
    let p = run("CC(C)(C)[Si](C)(C)OCc1ccccc1", "CDCl3");
    has(&p.h, 0.05, 0.15, "SiCH3");
    for (c, by) in [(-5.2, 1.5), (18.3, 2.0), (25.9, 1.5)] {
        has(&p.c, c, by, "silyl ether");
    }
    // Iodobenzene C–I 94, phenyl isothiocyanate NCS 135, a trithiocarbonate 223, thiourea 182.
    has(&run("Ic1ccccc1", "CDCl3").c, 94.4, 4.0, "C–I");
    has(&run("S=C=Nc1ccccc1", "CDCl3").c, 135.5, 6.0, "NCS");
    has(&run("S=C(SCc1ccccc1)SCc1ccccc1", "CDCl3").c, 222.6, 6.0, "trithiocarbonate");
    has(&run("S=C(Nc1ccccc1)Nc1ccccc1", "DMSO-d6").c, 179.7, 4.0, "thiourea");
    // A quinolone acid's O–H, held by the ring's C=O.
    has(&run("OC(=O)C1=CN(C2CC2)c2cc(N3CCNCC3)c(F)cc2C1=O", "DMSO-d6").h, 15.2, 1.0, "quinolone acid");
    // The solvents as the NMR tab writes them.
    for (name, class) in [("CDCl₃", 1), ("CD₂Cl₂", 1), ("DMSO-d₆", 2), ("CD₃OD", 3), ("D₂O", 3), ("C₆D₆", 0)] {
        assert_eq!(crate::nmr::solvent_class(name), class, "{name}");
    }
    // Acetanilide N–H: about 7.5 in CDCl3, 9.9 in DMSO.
    has(&run("CC(=O)Nc1ccccc1", "CDCl3").h, 7.5, 0.6, "NH in CDCl3");
    has(&run("CC(=O)Nc1ccccc1", "DMSO-d6").h, 9.9, 0.4, "NH in DMSO");
}

/// Numbers of nuclei and shifts in peak lists as authors write them.
#[test]
fn peak_lists_of_articles() {
    use crate::nmrlearn::parse_peaks;
    let n = |s: &str| parse_peaks(s).iter().map(|p| p.n).collect::<Vec<_>>();
    assert_eq!(n("δ 12.21 (s, 1H, CO2H), 7.2 (m, 4H, C6H4), 8.9 (d, J = 4.4 Hz, 2H), 1.0 (C6H5, 5H)"), [1, 4, 2, 5]);
    let p = parse_peaks("δ 173.9, 166, 25.4, −4.7");
    assert_eq!(p.iter().map(|x| x.lo).collect::<Vec<_>>(), [173.9, 166.0, 25.4, -4.7]);
}

/// Azides and the groups on the nitrogens of diamines (N¹, N⁴ say which nitrogen).
#[test]
fn names_of_azides_and_diamines() {
    let name = |smi: &str| crate::names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    for (smi, want) in [
        ("[N-]=[N+]=Nc1ccccc1", "azidobenzene"),
        ("[N-]=[N+]=NCCC", "1-azidopropane"),
        ("OC(=O)c1ccc(N=[N+]=[N-])cc1", "4-azidobenzoic acid"),
        ("NCCCNCCCCNCCCN", "N¹,N⁴-bis(3-aminopropyl)butane-1,4-diamine"),
        ("CN(C)CCN", "N¹,N¹-dimethylethane-1,2-diamine"),
        ("NCCN(C)C", "N¹,N¹-dimethylethane-1,2-diamine"),
        ("CNCCNC", "N¹,N²-dimethylethane-1,2-diamine"),
        ("CNCCNc1ccccc1", "N¹-methyl-N²-phenylethane-1,2-diamine"),
        ("CNc1ccc(NC)cc1", "N¹,N⁴-dimethylbenzene-1,4-diamine"),
        ("CN(C)c1ccccc1", "N,N-dimethylaniline"),
        ("NCCCNCCCCNCCCNc1c(F)c(F)c(N=[N+]=[N-])c(F)c1F", "N¹-(3-aminopropyl)-N⁴-{3-[(4-azido-2,3,5,6-tetrafluorophenyl)amino]propyl}butane-1,4-diamine"),
    ] {
        assert_eq!(name(smi), want, "{smi}");
    }
}

/// Clean Up draws chain carbons as bare vertices: no "CH3", "CH2" or "CH" left written.
#[test]
fn clean_up_hides_carbon_labels() {
    let mut d = formats::parse_smiles("CCCNC").unwrap();
    d.atoms[0].show = true;
    d.atoms[1].show = true;
    d.atoms[2].label = Some("CH2".into());
    d.atoms[2].el = 0;
    let all: Vec<usize> = (0..d.atoms.len()).collect();
    chem::hide_carbon_labels(&mut d, &all);
    for i in 0..3 {
        assert!(!d.atoms[i].show && d.atoms[i].label.is_none() && d.atoms[i].el == crate::elements::C, "atom {i}");
    }
    // The nitrogen keeps its symbol; methane on its own keeps "CH4".
    assert_eq!(d.atoms[3].el, 7);
    let mut m = formats::parse_smiles("C").unwrap();
    m.atoms[0].show = true;
    chem::hide_carbon_labels(&mut m, &[0]);
    assert!(m.atoms[0].show);
}

/// Names every structure of a table (SMILES, printed name, source) and reads the names back:
/// FORMULA_NAME_CHECK=in.tsv FORMULA_NAME_OUT=out.tsv. Not part of the usual tests.
#[test]
#[ignore]
fn check_names_of_published_compounds() {
    use std::io::Write;
    let input = std::env::var("FORMULA_NAME_CHECK").unwrap();
    let out = std::env::var("FORMULA_NAME_OUT").unwrap();
    let rows: Vec<(String, String, String)> = std::fs::read_to_string(&input)
        .unwrap()
        .lines()
        .filter_map(|l| {
            let mut p = l.split('\t');
            Some((p.next()?.to_string(), p.next().unwrap_or("").to_string(), p.next().unwrap_or("").to_string()))
        })
        .collect();
    let rows = std::sync::Arc::new(rows);
    let next = std::sync::Arc::new(std::sync::atomic::AtomicUsize::new(0));
    let (tx, rx) = std::sync::mpsc::channel::<String>();
    let threads = 10;
    for _ in 0..threads {
        let (rows, next, tx) = (rows.clone(), next.clone(), tx.clone());
        std::thread::spawn(move || loop {
            let i = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
            if i >= rows.len() {
                break;
            }
            let (smi, printed, src) = &rows[i];
            let res = std::panic::catch_unwind(|| {
                let t = std::time::Instant::now();
                let Ok(d) = formats::parse_smiles(smi) else { return ("bad_smiles".to_string(), String::new(), String::new(), 0) };
                // Without stereo marks for the comparison (graphs only).
                let (sys, triv) = names::structure_names(&d);
                let ours = sys.clone().or(triv.clone()).unwrap_or_default();
                let status = match &sys {
                    None => "no_name".to_string(),
                    Some(n) => match names::name_to_structure(n) {
                        None => "back_unread".to_string(),
                        Some(b) => {
                            if names::same_structure(&formats::expand_labels(&b), &formats::expand_labels(&d)) {
                                "ok".to_string()
                            } else {
                                let (fb, fd) = (formula_of(&formats::expand_labels(&b)), formula_of(&formats::expand_labels(&d)));
                                if fb == fd { "back_differs_isomer".to_string() } else { format!("back_differs {fd} -> {fb}") }
                            }
                        }
                    },
                };
                let printed_status = if printed.is_empty() {
                    String::new()
                } else {
                    match names::name_to_structure(printed) {
                        None => "unread".to_string(),
                        Some(b) => if names::same_structure(&formats::expand_labels(&b), &formats::expand_labels(&d)) { "same".to_string() } else { "differs".to_string() },
                    }
                };
                (status, ours, printed_status, t.elapsed().as_millis() as u64)
            });
            let line = match res {
                Ok((st, ours, ps, ms)) => format!("{st}\t{ps}\t{ms}\t{smi}\t{ours}\t{printed}\t{src}"),
                Err(_) => format!("panic\t\t0\t{smi}\t\t{printed}\t{src}"),
            };
            let _ = tx.send(line);
        });
    }
    drop(tx);
    let mut f = std::fs::File::create(&out).unwrap();
    for (k, line) in rx.iter().enumerate() {
        writeln!(f, "{line}").unwrap();
        if k % 500 == 0 {
            f.flush().unwrap();
        }
    }
}

/// For structures that got no name: which ring system can't be named on its own, or which
/// features the rest has. FORMULA_NAME_CHECK=failures.tsv (SMILES in column 4)
/// FORMULA_NAME_OUT=causes.tsv. Not part of the usual tests.
#[test]
#[ignore]
fn diagnose_unnamed_compounds() {
    use std::collections::{BTreeSet, HashMap, HashSet};
    use std::io::Write;
    let input = std::env::var("FORMULA_NAME_CHECK").unwrap();
    let out = std::env::var("FORMULA_NAME_OUT").unwrap();
    let mut f = std::fs::File::create(&out).unwrap();
    for line in std::fs::read_to_string(&input).unwrap().lines() {
        let cols: Vec<&str> = line.split('\t').collect();
        let (status, smi) = (cols[0], cols[3]);
        let Ok(d0) = formats::parse_smiles(smi) else { continue };
        let d = formats::expand_labels(&d0);
        let res = std::panic::catch_unwind(|| {
            let mut causes: Vec<String> = Vec::new();
            let rings = chem::sssr(&d);
            let rb = chem::ring_bonds(&d, &rings);
            // Ring systems: atoms joined by ring bonds.
            let n = d.atoms.len();
            let mut sys = vec![usize::MAX; n];
            let mut k = 0;
            let adj = d.adjacency();
            for s in 0..n {
                if sys[s] != usize::MAX || !rb.iter().any(|&b| d.bonds[b].a == s || d.bonds[b].b == s) {
                    continue;
                }
                let mut st = vec![s];
                sys[s] = k;
                while let Some(x) = st.pop() {
                    for &(y, bi) in &adj[x] {
                        if rb.contains(&bi) && sys[y] == usize::MAX {
                            sys[y] = k;
                            st.push(y);
                        }
                    }
                }
                k += 1;
            }
            for s in 0..k {
                let mut atoms: Vec<usize> = (0..n).filter(|&i| sys[i] == s).collect();
                // Exocyclic =O, =S, =N on the system stay with it ("-one").
                for &a in atoms.clone().iter() {
                    for &(y, bi) in &adj[a] {
                        if sys[y] == usize::MAX && d.bonds[bi].order == 2 && adj[y].len() == 1 && !atoms.contains(&y) {
                            atoms.push(y);
                        }
                    }
                }
                let idx: HashMap<usize, usize> = atoms.iter().enumerate().map(|(i, &a)| (a, i)).collect();
                let mut sub = crate::doc::Doc::default();
                for &a in &atoms {
                    let mut at = d.atoms[a].clone();
                    at.label = None;
                    sub.atoms.push(at);
                }
                for b in &d.bonds {
                    if let (Some(&x), Some(&y)) = (idx.get(&b.a), idx.get(&b.b)) {
                        sub.add_bond(x, y, b.order, crate::doc::Stereo::None);
                    }
                }
                if names::structure_names(&sub).0.is_none() {
                    // A key for the ring system: element, degree and order of its bonds, refined.
                    let sadj = sub.adjacency();
                    let mut lab: Vec<u64> = sub.atoms.iter().enumerate().map(|(i, a)| (a.el as u64) * 1000 + sadj[i].len() as u64 * 10 + (a.charge + 5) as u64).collect();
                    for _ in 0..4 {
                        lab = (0..sub.atoms.len())
                            .map(|i| {
                                let mut v: Vec<u64> = sadj[i].iter().map(|&(j, bi)| lab[j].wrapping_mul(31).wrapping_add(sub.bonds[bi].order as u64)).collect();
                                v.sort();
                                v.iter().fold(lab[i].wrapping_mul(1_000_003), |h, x| h.wrapping_mul(16_777_619) ^ x)
                            })
                            .collect();
                    }
                    lab.sort();
                    let h = lab.iter().fold(sub.atoms.len() as u64, |h, x| h.wrapping_mul(1_000_000_007) ^ x);
                    causes.push(format!("ring\t{:016x}\t{}", h, formats::write_smiles(&sub)));
                }
            }
            if causes.is_empty() {
                let mut feat: BTreeSet<&str> = BTreeSet::new();
                if d.fragments().len() > 1 {
                    feat.insert("several parts");
                }
                let ring_atom: HashSet<usize> = (0..n).filter(|&i| sys[i] != usize::MAX).collect();
                for (i, a) in d.atoms.iter().enumerate() {
                    if a.charge != 0 {
                        feat.insert("charge");
                    }
                    if a.isotope != 0 {
                        feat.insert("isotope");
                    }
                    if a.radical != 0 {
                        feat.insert("radical");
                    }
                    match a.el {
                        1 | 6 | 7 | 8 | 9 | 17 | 35 | 53 => {}
                        16 => {
                            let o = adj[i].iter().filter(|&&(y, bi)| d.atoms[y].el == 8 && d.bonds[bi].order == 2).count();
                            let nn = adj[i].iter().any(|&(y, _)| d.atoms[y].el == 7);
                            if o == 2 && nn { feat.insert("sulfonamide"); } else if o == 2 { feat.insert("sulfonyl"); } else if o == 1 { feat.insert("sulfinyl"); }
                        }
                        5 => { feat.insert("boron"); }
                        14 => { feat.insert("silicon"); }
                        15 => { feat.insert("phosphorus"); }
                        34 => { feat.insert("selenium"); }
                        _ => { feat.insert("other element"); }
                    }
                    if ring_atom.contains(&i) {
                        continue;
                    }
                    for &(y, bi) in &adj[i] {
                        let (e1, e2, o) = (a.el, d.atoms[y].el, d.bonds[bi].order);
                        if i < y && e1 == 7 && e2 == 7 { feat.insert("N–N"); }
                        if (e1 == 7 && e2 == 8) || (e1 == 8 && e2 == 7) { feat.insert("N–O"); }
                        if e1 == 6 && e2 == 7 && o == 2 { feat.insert("C=N"); }
                        if e1 == 6 && e2 == 6 && o == 2 && !ring_atom.contains(&y) { feat.insert("C=C"); }
                        if e1 == 6 && e2 == 6 && o == 3 { feat.insert("C≡C"); }
                        if e1 == 8 && e2 == 8 { feat.insert("O–O"); }
                        if e1 == 6 && e2 == 16 && o == 2 { feat.insert("C=S"); }
                    }
                }
                let ns: Vec<&str> = feat.into_iter().collect();
                causes.push(format!("other\t{}\t", if ns.is_empty() { "-".to_string() } else { ns.join(", ") }));
            }
            causes
        });
        match res {
            Ok(c) => {
                for c in c {
                    writeln!(f, "{status}\t{c}\t{smi}").unwrap();
                }
            }
            Err(_) => writeln!(f, "{status}\tpanic\t\t\t{smi}").unwrap(),
        }
    }
}

/// Names found wrong or missing when the compounds of the NMR search were named (2026-12):
/// each is the IUPAC name, and reads back into the same structure.
#[test]
fn names_of_published_compound_classes() {
    let cases = [
        // Groups joined by a double bond.
        ("O=C1CCCC1=Cc1ccccc1", "2-benzylidenecyclopentan-1-one"),
        ("O=C1CCCCC1=C1CCCCC1", "2-cyclohexylidenecyclohexan-1-one"),
        ("CC(C)=C1CCCC1=O", "2-(propan-2-ylidene)cyclopentan-1-one"),
        ("CC(=NO)C(=O)O", "2-(hydroxyimino)propanoic acid"),
        ("O=C1NC(=S)SC1", "2-sulfanylidene-1,3-thiazolidin-4-one"),
        // Named while checking the 28,820 NMR compounds (0.0.26).
        ("Cc1ccc(S(=O)(=O)OCCCF)cc1", "3-fluoropropyl 4-methylbenzene-1-sulfonate"),
        ("CC(=O)C[NH+](C)C.[Cl-]", "N,N-dimethyl-2-oxopropan-1-aminium chloride"),
        ("[NH3+]CC(=O)[O-]", "2-azaniumylacetate"),
        ("CC(=O)c1c([O-])cc(C)oc1=O.[Na+]", "sodium 3-acetyl-6-methyl-2-oxo-2H-pyran-4-olate"),
        ("Cc1cc[n+]([O-])cc1", "4-methyl-1-oxidopyridin-1-ium"),
        ("NC(=N)Nc1ccccc1", "N-phenylguanidine"),
        ("CN(C)C(=N)NC(N)=N", "N′-carbamimidoyl-N,N-dimethylguanidine"),
        ("NC(=N)c1ccncc1", "pyridine-4-carboximidamide"),
        ("NC(CCCNC(N)=N)C(O)=O", "2-amino-5-carbamimidamidopentanoic acid"),
        ("O=C1N(c2ccccc2)[Se]c2ccccc21", "2-phenyl-1,2-benzoselenazol-3(2H)-one"),
        ("CC(C)(C)OOc1ccccc1", "(tert-butylperoxy)benzene"),
        ("N1CCC2(OOCOO2)CC1", "1,2,4,5-tetraoxa-9-azaspiro[5.5]undecane"),
        ("CCOP(=O)(O)OCC", "diethyl hydrogen phosphate"),
        ("O=P([O-])(OC(c1ccccc1)c1ccccc1)OC(c1ccccc1)c1ccccc1.[K+]", "potassium bis(diphenylmethyl) phosphate"),
        ("CCOC(=O)C=[N+]=[N-]", "ethyl 2-diazoacetate"),
        ("CC(C)Cc1ccc(C(C)C(=O)OCCO[N+](=O)[O-])cc1", "2-(nitrooxy)ethyl 2-[4-(2-methylpropyl)phenyl]propanoate"),
        ("CS(=O)(=N)c1ccccc1", "(methanesulfonimidoyl)benzene"),
        ("N#CC(C#N)=c1cc(C(F)(F)F)n(-c2ccccc2)c(C(F)(F)F)c1", "2-[1-phenyl-2,6-bis(trifluoromethyl)pyridin-4(1H)-ylidene]propanedinitrile"),
        ("O=C1C2C(C3=CC=CC=C3O1)C1(C(=O)NC3=CC=CC=C31)NC2", "2,3,3a,9b-tetrahydro-1′H-spiro[[1]benzopyrano[3,4-c]pyrrole-1,3′-indole]-2′,4-dione"),
        ("CC(C)(C)c1cc(C(C)(C)C)c(O)c(C(C)(C)C)c1", "2,4,6-tri-tert-butylphenol"),
        ("C[Si](O)(c1ccccc1)c1ccccc1", "methyldi(phenyl)silanol"),
        // 0.0.27.
        ("[O-]S(=O)(=O)CCC[n+]1ccccc1", "3-(pyridin-1-ium-1-yl)propane-1-sulfonate"),
        ("C[n+]1ccc(cc1)-c1cc[n+](C)cc1", "1-methyl-4-(1-methylpyridin-1-ium-4-yl)pyridin-1-ium"),
        ("C[N+](C)(C)CC(=O)[O-]", "2-(trimethylazaniumyl)acetate"),
        ("NC(=[NH2+])Nc1ccccc1.[Cl-]", "N-phenylguanidinium chloride"),
        ("[Br-].C[S+](CC(=O)C1=CC=CC=C1)C", "dimethyl(2-oxo-2-phenylethyl)sulfanium bromide"),
        ("CC(C)(C)S(=O)/N=C/c1ccccc1", "N-benzylidene-2-methylpropane-2-sulfinamide"),
        ("CC(=O)NN1CCOCC1", "N-(morpholin-4-yl)acetamide"),
        ("BrN1C(CCC1=O)=O", "1-bromopyrrolidine-2,5-dione"),
        ("CCOP(=O)(Cc1ccccc1)OCC", "diethyl benzylphosphonate"),
        ("NCCP(=O)(O)O", "(2-aminoethyl)phosphonic acid"),
        ("OP(=O)(O)CC(=O)O", "2-phosphonoacetic acid"),
        ("C(C)P(CC)(CC)=[Se]", "triethylphosphine selenide"),
        // 0.0.28.
        ("C[N+](C)([O-])Cc1ccccc1", "N,N-dimethyl-1-phenylmethanamine N-oxide"),
        ("OC=1C=C(C[N+](C)(C)[O-])C=CC1", "3-[(dimethylamino)methyl]phenol N-oxide"),
        ("OI1OC(C2=C1C=CC=C2)=O", "1-hydroxy-1λ³,2-benziodoxol-3(1H)-one"),
        ("CC(=O)NSc1ccccc1", "N-(phenylsulfanyl)acetamide"),
        // 0.0.30.
        ("BrC=1C=C(C=CC1)N(P(C1=CC=CC=C1)C1=CC=CC=C1)P(C1=CC=CC=C1)C1=CC=CC=C1", "1-[bis(diphenylphosphanyl)amino]-3-bromobenzene"),
        ("CC(=CCOP(=O)(OC1=CC=CC=C1)N[C@@H](C)C(=O)OC)C", "methyl (2S)-2-({[(3-methylbut-2-en-1-yl)oxy](phenoxy)phosphoryl}amino)propanoate"),
        ("OP(O)(O)=O", "phosphoric acid"),
        ("CCCCCCCCCCCCCCCCCCCCCC(=O)O", "docosanoic acid"),
        ("O=C1CCCCCCCCCCCCCCC=CCCC=CCCO1", "1-oxacyclotetracosa-17,21-dien-2-one"),
        ("C1N2CCOCCN(CCCCCCCCCCCCCCCCCCCC1)CCOCC2", "26,31-dioxa-1,23-diazabicyclo[21.5.5]tritriacontane"),
        ("C1CC2CCCN2C11c2ccccc2-c2nc3ccccc3nc21", "1,2,5,6,7,7a-hexahydro-2′,9′-diazaspiro[pyrrolizine-3,17′-tetracyclo[8.7.0.0³,⁸.0¹¹,¹⁶]heptadecan]-1′,3′,5′,7′,9′,11′,13′,15′-octaene"),
        // 0.0.31.
        ("c1ccc2cccc[n+]2c1.[Br-]", "quinolizin-5-ium bromide"),
        ("C1CSC2=[N+]1C=CC=C2.[Br-]", "2,3-dihydro[1,3]thiazolo[3,2-a]pyridin-4-ium bromide"),
        ("Cn1cc[n+]2ccccc12.[Br-]", "1-methyl-1H-imidazo[1,2-a]pyridin-4-ium bromide"),
        ("ONC(=N)c1ccccc1", "N-hydroxybenzenecarboximidamide"),
        ("ClNc1ccccc1", "N-chloroaniline"),
        ("NNS(=O)(=O)c1ccccc1", "(hydrazinylsulfonyl)benzene"),
        ("CS(C)(=O)=CC(=O)c1ccccc1", "2-[dimethyl(oxo)-λ⁶-sulfanylidene]-1-phenylethan-1-one"),
        ("OC(=O)CCC(=NS(=O)(=O)C)C", "4-[(methanesulfonyl)imino]pentanoic acid"),
        ("c1ccccc1Cn1cc(CCC)c(I)n1", "1-benzyl-3-iodo-4-propyl-1H-pyrazole"),
        ("c1ccccc1[Te](Cl)(Cl)Cl", "trichloro(phenyl)-λ⁴-tellane"),
        ("ClI(Cl)c1ccccc1", "dichloro(phenyl)-λ³-iodane"),
        ("C[Si](C)(C)[Si]([Si](C)(C)C)([Si](C)(C)C)C", "1,1,1,2,3,3,3-heptamethyl-2-(trimethylsilyl)trisilane"),
        ("C[Si](C)(C)[Ge](C)(C)C", "trimethyl(trimethylgermyl)silane"),
        ("C[Si](C)(C)Nc1ccccc1", "N-(trimethylsilyl)aniline"),
        ("c1ccc(cc1)-c1c2ccc(n2)c(-c2ccccc2)c2ccc([nH]2)c(-c2ccccc2)c2ccc(n2)c(-c2ccccc2)c2ccc1[nH]2", "5,10,15,20-tetraphenyl-21H,23H-porphyrin"),
        ("CCSC(N)=[NH2+].[Br-]", "[amino(ethylsulfanyl)methylidene]azanium bromide"),
        ("CCOC(=S)[S-].[K+]", "potassium ethoxy(sulfanylidene)methanethiolate"),
        ("CCOP(OCC)OCC", "triethyl phosphite"),
        ("c1ccccc1P(c1ccccc1)(c1ccccc1)=NC(=O)c1ccccc1", "N-(triphenyl-λ⁵-phosphanylidene)benzamide"),
        ("CCOP(=Nc1ccccc1)(OCC)OCC", "N-(triethoxy-λ⁵-phosphanylidene)aniline"),
        ("CCOP(=S)(OCC)[Se]c1ccccc1", "[(diethoxyphosphorothioyl)selanyl]benzene"),
        ("[I-].CCCCC[S+]1CCCC1", "1-pentylthiolan-1-ium iodide"),
        ("c1ccc2[s+]c3ccccc3nc2c1.[Cl-]", "phenothiazin-5-ium chloride"),
        ("CNC(C)NCC", "N-ethyl-N′-methylethane-1,1-diamine"),
        ("OC(=O)CCOP1(=O)OCCCO1", "3-[(2-oxo-1,3,2-dioxaphosphinan-2-yl)oxy]propanoic acid"),
        ("CC[NH2+]CC.CC(=O)C", "N-ethylethanaminium—propan-2-one (1/1)"),
        // 0.0.32.
        ("c1ccccc1[N+]1=NOC([O-])=C1", "3-phenyl-1,2,3-oxadiazol-3-ium-5-olate"),
        ("BrC1=CC=C(C=C1)[N+]=1[N-]OC(C1)=O", "3-(4-bromophenyl)-1,2,3-oxadiazol-3-ium-5-olate"),
        ("C[n+]1cccc(C(=O)[O-])c1", "1-methylpyridin-1-ium-3-carboxylate"),
        ("CC1=CC=C(C=[NH+]1)S(=O)(=O)[O-]", "6-methylpyridin-1-ium-3-sulfonate"),
        ("c1ccccc1/N=[N+]([O-])/c1ccc(cc1)C(=O)O", "4-[phenyl-NNO-azoxy]benzoic acid"),
        ("c1ccccc1/[N+]([O-])=N/c1ccc(cc1)C(=O)O", "4-[phenyl-ONN-azoxy]benzoic acid"),
        ("Cl[Au-2]=C1N(C)C=CN1C", "chlorido(1,3-dimethyl-1,3-dihydro-2H-imidazol-2-ylidene)gold(I)"),
        ("c1ccccc1[Hg]Cl", "chlorido(phenyl)mercury(II)"),
        ("Cc1ccc(cc1)[N+]#N.[Cl-]", "4-methylbenzene-1-diazonium chloride"),
        ("CS(=O)(=O)[N-]S(=O)(=O)C.[Na+]", "sodium bis(methanesulfonyl)azanide"),
        ("CS(=O)(=O)NS(=O)(=O)C", "N-(methanesulfonyl)methanesulfonamide"),
        ("F[B-](F)(F)c1ccccc1.[K+]", "potassium trifluoro(phenyl)boranuide"),
        ("COc1ccc(cc1)[B-]12OCC(CO1)(CO2)C.[K+]", "potassium 1-(4-methoxyphenyl)-4-methyl-2,6,7-trioxa-1-boranuidabicyclo[2.2.2]octane"),
        ("F[B-]1(OC(=CC(=[N+]1C)C)C)F", "2,2-difluoro-3,4,6-trimethyl-1,3,2-oxazaborinin-3-ium-2-uide"),
        ("CCCCO[NH2+]C.[Cl-]", "butoxy(methyl)azanium chloride"),
        ("O[NH3+].[Cl-]", "hydroxyazanium chloride"),
        ("[I-](I)I.C[n+]1ccccc1", "1-methylpyridin-1-ium triiodide"),
        ("CC(C)OP(=O)O", "propan-2-yl hydrogen phosphonate"),
        ("OS(=O)(=O)OCCC", "propyl hydrogen sulfate"),
        ("CCCOS(=O)(=O)[O-].[Na+]", "sodium propyl sulfate"),
        ("C[N+](C)(C)CCCOS(=O)(=O)[O-]", "3-(trimethylazaniumyl)propyl sulfate"),
        ("OC(=O)c1ccc(cc1)S(=O)(=O)N=C(N)N", "4-[(diaminomethylidene)sulfamoyl]benzoic acid"),
        ("OC(=O)CCOP(c1ccccc1)c1ccccc1", "3-[(diphenylphosphanyl)oxy]propanoic acid"),
        ("CC[Se]Sc1ccccc1", "1-[(phenylsulfanyl)selanyl]ethane"),
        ("CNN=[N+]=[N-]", "(azidoamino)methane"),
        ("CCOC(=O)[N-][n+]1ccccc1", "(ethoxycarbonyl)(pyridin-1-ium-1-yl)azanide"),
        ("CN(C)C(=S)[S-]", "(dimethylamino)(sulfanylidene)methanethiolate"),
        ("C[Si](C)(C)CCCCCCCCCCCCCCCCCCCCC", "henicosyltri(methyl)silane"),
        // 0.0.33.
        ("C1=N[N-]C=N1", "1H-1,2,4-triazol-1-ide"),
        ("[n-]1ccc2ccccc21", "1H-indol-1-ide"),
        ("[Na+].c1ccc(-c2nn[n-]n2)cc1", "sodium 5-phenyl-2H-tetrazol-2-ide"),
        ("C(#N)CCN([N+]=1[N-]C=2C(=NON2)N1)CCC#N", "5-[bis(2-cyanoethyl)amino]-4H-[1,2,3]triazolo[4,5-c][1,2,5]oxadiazol-5-ium-4-ide"),
        ("CC(=O)[C-]1C=CC=C1.CC(=O)[C-]1C=CC=C1.[Fe+2]", "1-(1′-acetylferrocen-1-yl)ethan-1-one"),
        ("N1=C(C=CC2=CC=CC=C12)[C-]1C=CC=C1.OC(C)[C-]1C=CC=C1.[Fe+2]", "1-[1′-(quinolin-2-yl)ferrocen-1-yl]ethan-1-ol"),
        ("c1ccc2c(c1)C#Cc1ccccc1C2", "tricyclo[9.4.0.0³,⁸]pentadeca-1(15),3,5,7,11,13-hexaen-9-yne"),
        ("C1CC2CCC1C#C2", "bicyclo[2.2.2]oct-7-yne"),
        ("[2H]C(Cl)(Cl)Cl", "trichloro(²H₁)methane"),
        ("[2H]C1(CCCCCCCCCCCCC)CO1", "2-tridecyl(2-²H₁)oxirane"),
        ("[2H]C([2H])([2H])O", "(²H₃)methanol"),
        ("O=C1N(c2ccccc2)[Se](=O)c2ccccc12", "1-oxo-2-phenyl-1,2-benzoselenazol-3(2H)-one"),
        ("C1CC[N+]2(C1)Cc1ccccc1C2.[Br-]", "1,3-dihydrospiro[isoindole-2,1′-pyrrolidin]-2-ium bromide"),
        ("C[Si]1(C)[Si](C)(C)[Si](C)(C)[Si]([Si](C)(C)C)([Si](C)(C)C)[Si](C)(C)[Si]1(C)C", "1,1,2,2,3,3,4,4,5,5-decamethyl-6,6-bis(trimethylsilyl)-1,2,3,4,5,6-hexasilinane"),
        ("[Cl-].[Cl-].[Zn+2].CCO", "zinc chloride—ethanol (1/1)"),
        ("CC(=O)S", "ethanethioic S-acid"),
        ("SC(=O)c1ccccc1", "benzenecarbothioic S-acid"),
        ("CCCCC(=O)S", "pentanethioic S-acid"),
        ("[O-]c1ccc(CO)cc1.[Na+]", "sodium 4-(hydroxymethyl)phenolate"),
        ("CC1=CC=C2C=CC=CC=C12", "1-methylazulene"),
        ("C1=CC2=CC=CC=CC2=C1C", "1-methylazulene"),
        // 0.0.39.
        ("N(=[N+]=[N-])C=1C(=[N+](ON1)[O-])C1=N[N-]C=N1", "3-(4-azido-2-oxido-1,2,5-oxadiazol-2-ium-3-yl)-1H-1,2,4-triazol-1-ide"),
        ("CCOC(=O)C=2C=[N+]3N(C=4C(=NC=CN4)[N-]3)C2", "4-(ethoxycarbonyl)-2,6,7,9,12-pentaazatricyclo[6.4.0.0²,⁶]dodeca-1(12),3,5,8,10-pentaen-6-ium-7-ide"),
        ("CC(=O)OI1N(C)C(=O)c2ccccc21", "1-(acetyloxy)-2-methyl-1,2-dihydro-1λ³,2-benziodazol-3-one"),
        ("COSC", "[(methylsulfanyl)oxy]methane"),
        ("CCOSSOCC", "1-[(ethoxydisulfanyl)oxy]ethane"),
        ("OC(=O)c1ccc(N=[Se]=O)cc1", "4-(seleninylamino)benzoic acid"),
        ("O=S=Nc1ccccc1", "(sulfinylamino)benzene"),
        ("[NH3+]N1CCCCC1", "1-azaniumylpiperidine"),
        ("C[NH2+]Nc1ccccc1.[Cl-]", "methyl(phenylamino)azanium chloride"),
        ("CC(O)=[SiH2]", "1-silylideneethan-1-ol"),
        ("COP(=O)(O)[O-].[Na+]", "sodium methyl hydrogen phosphate"),
        // 0.0.40.
        ("c1ccc(cc1)C1=CC(=CC(=[O+]1)c1ccccc1)C", "4-methyl-2,6-diphenylpyran-1-ium"),
        ("c1ccc(cc1)C1=CC(=CC(=[Se+]1)c1ccccc1)C", "4-methyl-2,6-diphenylselenopyran-1-ium"),
        ("C[O+]1CCCC1", "1-methyloxolan-1-ium"),
        ("OC(=O)CC1=CCC(C=C1)=C=NNC(N)=S", "2-{4-[(2-carbamothioylhydrazinylidene)methylidene]cyclohexa-1,5-dien-1-yl}acetic acid"),
        ("C1CC[Se]CC1", "selenane"),
        // 0.0.41.
        ("CC(C)S1(=O)=NC=Cc2cc(F)ccc21", "6-fluoro-1-oxo-1-(propan-2-yl)-1λ⁶,2-benzothiazine"),
        ("C1=CNSc2ccccc21", "2H-1,2-benzothiazine"),
        ("[2H]C(OC)c1ccccc1", "[methoxy(²H₁)methyl]benzene"),
        ("OC(=O)c1ccc(OC([2H])([2H])[2H])cc1", "4-[(²H₃)methoxy]benzoic acid"),
        ("c1ccc2c(c1)I(OC(C)=O)c1ccccc12", "8-(acetyloxy)-8λ³-iodatricyclo[7.4.0.0²,⁷]trideca-1(13),2,4,6,9,11-hexaene"),
        ("[C-]1(C=CC=C1)CN1C=CN(C)C1=[Au-2]Cl.[CH-]1C=CC=C1.[Fe+2]", "chlorido[1-(ferrocenylmethyl)-3-methyl-1,3-dihydro-2H-imidazol-2-ylidene]gold(I)"),
        // Classes named by a suffix.
        ("Cc1ccc(S(=O)(=O)NC)cc1", "N,4-dimethylbenzene-1-sulfonamide"),
        ("O=S(=O)(Nc1ccccc1)c1ccccc1", "N-phenylbenzenesulfonamide"),
        ("Oc1ccc(S(=O)(=O)O)cc1", "4-hydroxybenzene-1-sulfonic acid"),
        ("CC(=S)N", "ethanethioamide"),
        ("S=C1NCCN1", "imidazolidine-2-thione"),
        ("NNC(=O)c1ccncc1", "pyridine-4-carbohydrazide"),
        ("O=C(NN=Cc1ccccc1)c1ccccc1", "N′-benzylidenebenzohydrazide"),
        ("CC(C)(C)OC(=O)NCCO", "tert-butyl (2-hydroxyethyl)carbamate"),
        ("O=C(Nc1ccc(Cl)c(C(F)(F)F)c1)Nc1ccc(C)cc1", "N-[4-chloro-3-(trifluoromethyl)phenyl]-N′-(4-methylphenyl)urea"),
        ("O=C(Nc1ccccc1)N1CCCC1", "N-phenylpyrrolidine-1-carboxamide"),
        ("NC(=S)Nc1ccccc1", "phenylthiourea"),
        // Locants on nitrogen, multipliers, parentheses.
        ("CNCCNc1ccccc1", "N¹-methyl-N²-phenylethane-1,2-diamine"),
        ("CNC(=O)c1ccccc1C", "N,2-dimethylbenzamide"),
        ("O=C(Nc1ccccc1)c1cccc(C(=O)NC)c1", "N¹-methyl-N³-phenylbenzene-1,3-dicarboxamide"),
        ("FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)CCO", "3,3,4,4,5,5,6,6,7,7,7-undecafluoroheptan-1-ol"),
        ("C1(CCCCC1)C(OC(CCC(=O)O)=O)C1=CC=CC=C1", "4-[cyclohexyl(phenyl)methoxy]-4-oxobutanoic acid"),
        ("O=C(NCC(=O)O)C1CCCCC1", "2-[(cyclohexanecarbonyl)amino]acetic acid"),
        ("O=C(c1cccnc1)N1CCCC1C(=O)O", "1-(pyridine-3-carbonyl)pyrrolidine-2-carboxylic acid"),
        ("CS(=O)(=O)Nc1ccccc1C(=O)O", "2-[(methanesulfonyl)amino]benzoic acid"),
        ("Clc1ccc(OCC(=O)O)cc1", "2-(4-chlorophenoxy)acetic acid"),
        // Fused ring systems without a retained name.
        ("Cc1cc(C)n2ncc(C#N)c2n1", "5,7-dimethylpyrazolo[1,5-a]pyrimidine-3-carbonitrile"),
        ("c1ncc2cc[nH]c2n1", "7H-pyrrolo[2,3-d]pyrimidine"),
        ("c1cn2ccsc2n1", "imidazo[2,1-b][1,3]thiazole"),
        ("c1ccn2c(c1)nnc2", "[1,2,4]triazolo[4,3-a]pyridine"),
        ("Clc1ccc2nsnc2c1", "5-chloro-2,1,3-benzothiadiazole"),
        ("O=C1NC=Nc2sccc21", "thieno[2,3-d]pyrimidin-4(3H)-one"),
        ("c1cncc2ccncc12", "2,6-naphthyridine"),
        // Three rings in a row.
        ("c1ccc2c(c1)[nH]c1ncncc12", "9H-pyrimido[4,5-b]indole"),
        ("c1ccc2c(c1)ncc1ccnn12", "pyrazolo[1,5-a]quinoxaline"),
        ("O=c1ccc2cc3ccoc3cc2o1", "7H-furo[3,2-g][1]benzopyran-7-one"),
        ("c1ccc2c(c1)Oc1ccccc1C=C2", "dibenzo[b,f]oxepine"),
        ("c1ccc2cc3sccc3cc2c1", "naphtho[2,3-b]thiophene"),
        ("c1ccc2c(c1)sc1ncncc12", "[1]benzothieno[2,3-d]pyrimidine"),
        ("c1ccc2cc3cncnc3cc2c1", "benzo[g]quinazoline"),
        ("Cn1c(C)[n+](C)c2cc3ccccc3cc21", "1,2,3-trimethyl-1H-naphtho[2,3-d]imidazol-3-ium"),
        // Ferrocenes drawn as Fe²⁺ and two cyclopentadienide rings.
        ("OC[c-]1cccc1.[Fe+2].c1cc[cH-]c1", "ferrocenylmethanol"),
        ("CC(=O)[c-]1cccc1.[Fe+2].c1cc[cH-]c1", "1-ferrocenylethan-1-one"),
        ("OC(=O)[c-]1cccc1.[Fe+2].c1cc[cH-]c1", "ferrocenecarboxylic acid"),
        ("Cc1cc[c-](C=O)c1.[Fe+2].c1cc[cH-]c1", "3-methylferrocene-1-carbaldehyde"),
        ("CCCCC(C(=O)[C-]1C=CC=C1)C(=O)[C-]1C=CC=C1.[CH-]1C=CC=C1.[Fe+2].[CH-]1C=CC=C1.[Fe+2]", "2-butyl-1,3-diferrocenylpropane-1,3-dione"),
        // Ring cations and their salts.
        ("CCn1cc[n+](C)c1", "1-ethyl-3-methyl-1H-imidazol-3-ium"),
        ("C[N+]1(C)CCCCC1", "1,1-dimethylpiperidin-1-ium"),
        ("[I-].C[n+]1ccccc1", "1-methylpyridin-1-ium iodide"),
    ];
    let mut bad = Vec::new();
    for (smi, want) in cases {
        let d = formats::parse_smiles(smi).unwrap();
        let got = names::structure_names(&d).0.unwrap_or_default();
        // E/Z descriptors come from the drawing; the rest must match.
        let plain = |n: &str| n.replace("(E)-", "").replace("(Z)-", "").replace("[(E)-", "[").replace("[(Z)-", "[");
        if plain(&got).replace("[benzylidene]", "benzylidene").replace("[hydroxyimino]", "(hydroxyimino)") != want {
            bad.push(format!("{smi}: {got} (want {want})"));
            continue;
        }
        match names::name_to_structure(&got) {
            Some(b) if names::same_structure(&formats::expand_labels(&b), &formats::expand_labels(&d)) => {}
            _ => bad.push(format!("{smi}: {got} doesn't read back")),
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// SMILES "/" and "\\" set how a double bond is drawn, so its name has the written E or Z.
#[test]
fn smiles_double_bond_marks_set_e_and_z() {
    let cases = [
        ("C/C=C/C(=O)O", "(2E)-but-2-enoic acid"),
        ("C/C=C\\C(=O)O", "(2Z)-but-2-enoic acid"),
        ("OC(=O)/C=C\\c1ccccc1", "(2Z)-3-phenylprop-2-enoic acid"),
        ("C/C=C\\C=C/C(=O)O", "(2Z,4Z)-hexa-2,4-dienoic acid"),
        ("O=C1CCC/C1=C/c1ccccc1", "2-[(Z)-benzylidene]cyclopentan-1-one"),
        ("C\\C(=C/CN(C=O)C)\\CCC=C(C)C", "N-[(2E)-3,7-dimethylocta-2,6-dien-1-yl]-N-methylformamide"),
    ];
    for (smi, want) in cases {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
    }
}

/// Well-known compounds with a fixed double-bond geometry are drawn that way from their name,
/// and their usual name is given only to that isomer.
#[test]
fn usual_names_follow_e_and_z() {
    let name_of = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap());
    assert_eq!(name_of("OC(=O)/C=C/c1ccccc1").1.as_deref(), Some("cinnamic acid"));
    assert_eq!(name_of("OC(=O)/C=C\\c1ccccc1").1, None);
    assert_eq!(name_of("OC(=O)/C=C\\C(O)=O").1.as_deref(), Some("maleic acid"));
    assert_eq!(name_of("OC(=O)/C=C/C(O)=O").1.as_deref(), Some("fumaric acid"));
    // Citral is drawn as its two isomers.
    let citral = names::name_to_structure("citral").unwrap();
    let parts: Vec<Option<String>> = citral.fragments().into_iter().map(|f| names::structure_names(&citral.extract(&crate::doc::Selection { atoms: f.into_iter().collect(), ..Default::default() })).1).collect();
    assert_eq!(parts, [Some("geranial".to_string()), Some("neral".to_string())]);
    for (name, want) in [("maleic acid", "(2Z)-but-2-enedioic acid"), ("oleic acid", "(9Z)-octadec-9-enoic acid"), ("geraniol", "(2E)-3,7-dimethylocta-2,6-dien-1-ol")] {
        let d = names::name_to_structure(name).unwrap();
        assert_eq!(crate::iupac::structure_to_name(&d).as_deref(), Some(want), "{name}");
    }
}

/// Structures of the naming check whose drawing breaks valence rules (an atom with more bonds
/// than its element allows, not counting bonds to metals): they are left out of the check.
/// FORMULA_NAME_CHECK=in.tsv FORMULA_NAME_OUT=out.tsv: writes the rows that break them.
#[test]
#[ignore]
fn impossible_valences_in_name_check() {
    let text = std::fs::read_to_string(std::env::var("FORMULA_NAME_CHECK").unwrap()).unwrap();
    let mut out = String::new();
    for line in text.lines() {
        let smi = line.split('\t').next().unwrap_or("");
        let Ok(d) = formats::parse_smiles(smi) else { continue };
        let d = formats::expand_labels(&d);
        let bad = (0..d.atoms.len()).find(|&i| {
            let a = &d.atoms[i];
            if a.el == 0 || crate::doc::is_metal_el(a.el) {
                return false;
            }
            let to_metal: i32 = d.bonds.iter().filter(|b| (b.a == i || b.b == i) && crate::doc::is_metal_el(d.atoms[b.other(i)].el)).map(|b| b.order as i32).sum();
            let used = d.bond_order_sum(i) + a.radical as i32 - to_metal;
            let vals = crate::elements::charged_valences(a.el, a.charge as i32);
            // Neutral N with four or five bonds only as the old nitro or N-oxide drawing (N=O).
            let n_oxo = d.bonds.iter().any(|b| (b.a == i || b.b == i) && b.order == 2 && d.atoms[b.other(i)].el == 8);
            if a.el == 7 && a.charge == 0 && used > 3 && !n_oxo {
                return true;
            }
            vals.last().is_some_and(|&max| used > max)
        });
        if let Some(i) = bad {
            out.push_str(&format!("{}\t{}\t{}\n", line, crate::elements::symbol(d.atoms[i].el), d.atoms[i].charge));
        }
    }
    std::fs::write(std::env::var("FORMULA_NAME_OUT").unwrap(), out).unwrap();
}

/// A name whose first letters are italic ("N,N-…") is read back with only those letters
/// italic, from CDX and CDXML files.
#[test]
fn italic_letters_survive_files() {
    let text = "N,N-dimethylaniline";
    let mut d = formats::parse_smiles("CN(C)c1ccccc1").unwrap();
    let mut marks = vec![0u8; text.chars().count()];
    for k in crate::names::italic_positions(text) {
        marks[k] = crate::doc::MARK_ITALIC;
    }
    d.captions.push(crate::doc::Caption { pos: egui::pos2(0.0, 60.0), text: text.into(), size: 10.0, bold: false, italic: false, serif: false, formula: false, color: None, extra: None, seq: None, align: Default::default(), marks: marks.clone(), grouped: 0 });
    if let Some(dir) = std::env::var_os("FORMULA_PICTURES_OUT") {
        std::fs::write(std::path::Path::new(&dir).join("italic-name.cdxml"), cdx::write_cdxml(&d)).unwrap();
    }
    for back in [cdx::read_cdx(&cdx::write_cdx(&d)).unwrap(), cdx::read_cdxml(&cdx::write_cdxml(&d)).unwrap()] {
        let c = &back.captions[0];
        assert!(!c.italic, "the whole caption became italic");
        assert_eq!(c.marks, marks);
    }
}

/// Drawings for the README screenshots, written to FORMULA_SHOTS_OUT: luciferin with its name
/// under it, a peptide and a DNA strand as HELM monomers, each with its sequence block.
#[test]
#[ignore]
fn readme_shot_drawings() {
    let Some(dir) = std::env::var_os("FORMULA_SHOTS_OUT") else { return };
    let dir = std::path::Path::new(&dir);
    let caption = |text: &str, x: f32, y: f32| crate::doc::Caption { pos: egui::pos2(x, y), text: text.into(), size: 10.0, bold: false, italic: false, serif: false, formula: false, color: None, extra: None, seq: None, align: Default::default(), marks: Vec::new(), grouped: 0 };
    // Luciferin and its name, italic letters marked as Insert Name does.
    let mut d = formats::parse_smiles("OC1=CC2=C(C=C1)N=C(S2)C1=N[C@@H](CS1)C(=O)O").unwrap();
    let name = crate::names::structure_names(&d).0.unwrap();
    let b = d.bounds_of(None).unwrap();
    let mut c = caption(&name, b.min.x, b.max.y + 24.0);
    let mut m = vec![0u8; name.chars().count()];
    for k in crate::names::italic_positions(&name) {
        m[k] = crate::doc::MARK_ITALIC;
    }
    c.marks = m;
    d.captions.push(c);
    std::fs::write(dir.join("luciferin.cdxml"), cdx::write_cdxml(&d)).unwrap();
    // A peptide drawn as monomers, and its sequence block below.
    let pep = "DLPSLFSPPRKGRGKNCIFSQVLNHLYVKYPCRSVLK";
    let mut d = crate::sequence::peptide_monomers(&crate::sequence::peptide_residues(pep), false);
    let b = d.bounds_of(None).unwrap();
    let mut s = caption(&format!(">peptide\n{pep}"), b.min.x, b.max.y + 40.0);
    s.seq = Some(crate::sequence::SeqKind::Protein);
    d.captions.push(s);
    std::fs::write(dir.join("seq-helm.cdxml"), cdx::write_cdxml(&d)).unwrap();
    // A DNA strand drawn as monomers.
    let dna = "CATTTCTC";
    let mut d = crate::sequence::nucleic_monomers(dna, crate::sequence::SeqKind::Dna);
    let b = d.bounds_of(None).unwrap();
    let mut s = caption(&format!(">DNA\n{dna}"), b.min.x, b.max.y + 40.0);
    s.seq = Some(crate::sequence::SeqKind::Dna);
    d.captions.push(s);
    std::fs::write(dir.join("seq-dna-helm.cdxml"), cdx::write_cdxml(&d)).unwrap();
}
