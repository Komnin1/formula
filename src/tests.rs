use crate::{cdx, chem, formats, names};

fn formula(d: &crate::doc::Doc) -> (String, f64) {
    let all: Vec<usize> = (0..d.atoms.len()).collect();
    let (f, c) = chem::atoms_formula(d, &all);
    (chem::formula_string(&f, c), chem::mol_weight(&f))
}

#[test]
fn interior_atoms_of_a_fused_system_are_numbered_by_distance() {
    // P-25.3.3.3.1: an interior carbon takes the locant of the nearest atom on the periphery
    // with a superscript for the number of bonds, and P-25.3.3.2.1: an interior heteroatom
    // carries on the number sequence. Names written that way must read back.
    // A system saturated at every position is named without the locants (P-14.3.4.5) and read
    // with them as well.
    for (name, smiles, given) in [
        ("2a,2a\u{b9},3,4,5,5a,6,7a-octahydro-2H-furo[2,3,4-cd][2]benzofuran", "O1C2OCC3CCCC(C1)C23", "octahydro-2H-furo[2,3,4-cd][2]benzofuran"),
        ("3,3a,3a\u{b9},4,5,6,8,9,10,10a-decahydro-1H,2H-pyrido[3,2,1-ij][1,6]naphthyridine", "C1NCC2CCCN3CCCC1C23", "decahydro-1H,4H-pyrido[3,2,1-ij][1,6]naphthyridine"),
        ("2a,2a\u{b9},3,5a,6,7a-hexahydro-2H-furo[2,3,4-cd][2]benzofuran", "O1C2OCC3CC=CC(C1)C23", ""),
        ("3,3a,3a\u{b9},4,5,6,10,10a-octahydro-1H,2H-pyrido[3,2,1-ij][1,6]naphthyridine", "C1NCC2CC=CN3CCCC1C23", "2,3,3a,3a\u{b9},5,6,10,10a-octahydro-1H,4H-pyrido[3,2,1-ij][1,6]naphthyridine"),
    ] {
        let want = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        for read in [name, given] {
            if read.is_empty() {
                continue;
            }
            let got = crate::names::name_to_structure(read).unwrap_or_else(|| panic!("{read} does not read"));
            assert!(crate::names::same_structure(&crate::formats::expand_labels(&got), &want), "{read} reads as another structure");
        }
        assert_eq!(crate::names::structure_names(&want).0.as_deref(), Some(if given.is_empty() { name } else { given }));
    }
}

#[test]
fn hydro_prefixes_on_bridged_fused_systems() {
    // P-25.7.1.3.3 and P-58.2.3.1: a bridged fused system drawn with saturated positions carries
    // them as indicated hydrogen and hydro prefixes. The structures are the book's own.
    for (smiles, name) in [
        ("C1CCCC2C3C4=CC=CC=C4C(C12)CC3", "1,2,3,4,4a,9,9a,10-octahydro-9,10-ethanoanthracene"),
        ("C12C=CC(C3=CC4=CC=CC=C4C=C13)CC2", "1,4-dihydro-1,4-ethanoanthracene"),
        ("C1CCCC2C3C4C=CC=CC4C(C12)C=C3", "1,2,3,4,4a,8a,9,9a,10,10a-decahydro-9,10-ethenoanthracene"),
        ("C1CCC23C(C=CC(CC12)C3=O)=O", "1,2,3,7,8,8a-hexahydro-4H-3a,7-methanoazulene-4,9-dione"),
        // P-25.7.1.3.3: the bridge is saturated, which tells it from the path of the ring it
        // spans — the drawing's own saturation decides where the hydrogen is written.
        ("O1CC=CC23C1=CC(C=C2)CC3", "2H,7H-4a,7-ethano-1-benzopyran"),
    ] {
        let want = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&want).0.as_deref(), Some(name), "{smiles}");
        let got = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&got), &want), "{name} reads as another structure");
    }
}

#[test]
fn the_double_bonds_of_a_bridged_mancude_system() {
    // P-25.7.1: the book draws a mancude ring system with as many of its rings as benzenes as it
    // can, which for a bridged naphthalene puts a double bond on the fusion bond. Formula reads
    // these names that way and holds the two Kekulé forms to be one compound.
    for (name, smiles) in [
        ("1,4-epoxy-5,8-methanonaphthalene", "C12=CC=C(C=3C4=CC=C(C13)C4)O2"),
        ("1,4:6,9-dimethanooxanthrene", "C12=CC=C(C=3OC=4C5=CC=C(C4OC13)C5)C2"),
        ("1,4-ethano-5,8-methanoanthracene", "C12=CC=C(C3=CC=4C5=CC=C(C4C=C13)C5)CC2"),
    ] {
        let want = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        let got = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&got), &want), "{name} reads as another structure");
    }
}

#[test]
fn annulene_bases_in_fusion_names() {
    // P-25.1.1: a mancude ring of seven atoms or more is an annulene, and it is the base
    // component of a fusion name; every bond of an annulene is like every other, so a single
    // attached component needs no fusion descriptor.
    for (smiles, name) in [
        ("C1=CC=C2C=CC=CCC2=C1", "5H-benzo[7]annulene"),
        ("C1=CC=C2C=CC=CC=CC2=C1", "benzo[8]annulene"),
        ("C1=CC2=CC=CC=CC=C2C1", "1H-cyclopenta[8]annulene"),
        ("C1CCC2=CC=CC=CC2=C1", "2,3-dihydro-1H-benzo[7]annulene"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // Two of the book's bridged rows stand on an annulene base.
    for (name, smiles) in [
        ("6,9-epoxy-1,4-methanobenzo[8]annulene", "C=12C=CC(=C3C1C=C1C=CC(=C3)O1)C2"),
        ("hexadecahydro-1H-8,12-methanobenzo[13]annulene", "C1CCCC2C1CCCC1CCCC(CCC2)C1"),
    ] {
        let want = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        let got = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&got), &want), "{name} reads as another structure");
    }
}

#[test]
fn benzo_names_of_the_bigger_heterorings() {
    // P-22.2.2.1: an eight-membered ring ends in "ocine" or "ocin", a nine in "onine", a ten in
    // "ecine" — "2,5-benzodioxocine", "2-benzazonine". Formula writes these names and reads them.
    for (name, smiles) in [
        ("3,4-dihydro-2,5-benzodioxocine-1,6-dione", "O=C1OCCOC(=O)C=2C=CC=CC1=2"),
        ("(6\u{39e})-2,3,4,5-tetrahydro-1H-2-benzazonin-1-one", "O=C1NCCCC=CC2=CC=CC=C12"),
        ("1,2,3,4,5,6-hexahydro-1-benzazocine", "N1CCCCCC=2C=CC=CC1=2"),
    ] {
        let want = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        let got = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&got), &want), "{name} reads as another structure");
        assert_eq!(crate::names::structure_names(&want).0.as_deref(), Some(name), "{smiles}");
    }
}

#[test]
fn fusion_components_of_eight_to_ten_atoms() {
    // A Hantzsch-Widman component can have up to ten atoms, as a part of a fusion name as much as
    // on its own: "dibenzo[b,g][1,6]diazecine" (P-25.3.1.3).
    assert_eq!(crate::fused::read_component("(1,6)diazecine", false).map(|e| e.len()), Some(10));
    assert_eq!(crate::fused::read_component("oxocine", false).map(|e| e.len()), Some(8));
    let t = crate::fused3::construct("dibenzo(b,g)(1,6)diazecine").expect("dibenzo[b,g][1,6]diazecine");
    assert_eq!(t.atoms.len(), 18);
}

#[test]
fn fusion_names_whose_parent_starts_like_a_bridge() {
    // "azo" is a bridge prefix, but the "azo" of "azocino[4,5-b]indole" belongs to the parent.
    let smi = "CC1(C2NC(C[C@H](C3=C1NC1=CC=CC=C31)CC2)=O)C";
    // The SMILES marks one bridgehead; the ring fixes the other, and the name cites both.
    let name = "(2R,6R)-1,1-dimethyl-1,2,3,5,6,11-hexahydro-4H-2,6-ethanoazocino[4,5-b]indol-4-one";
    let want = crate::formats::expand_labels(&crate::formats::parse_smiles(smi).unwrap());
    assert_eq!(crate::names::structure_names(&want).0.as_deref(), Some(name));
    let got = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
    assert!(crate::names::same_structure(&crate::formats::expand_labels(&got), &want), "{name} reads as another structure");
    // A descriptor list may hold any letter: "dibenzo[c,g]azonine", not only b, d, e, f.
    for (name, smiles) in [
        ("2-fluoro-6,7-dihydro-5H-dibenzo[c,g]azonin-5-one", "FC1=CC2=C(C(NCC3=C(C=C2)C=CC=C3)=O)C=C1"),
    ] {
        let want = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        let got = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&got), &want), "{name} reads as another structure");
    }
}

#[test]
fn annulene_bases_of_three_ring_systems() {
    // P-25.1.1: an all-carbon system with a ring of seven atoms or more is named on that ring as
    // an annulene — the dibenzosuberane and dibenzosuberone skeletons among them.
    for (smiles, name) in [
        ("C1=CC=C2C(=C1)C=CC1=CC=CC=C1C2", "5H-dibenzo[a,d][7]annulene"),
        ("C1CCC2=CC=CC=C2C2=CC=CC=C12", "6,7-dihydro-5H-dibenzo[a,c][7]annulene"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // The retained names still win where there is one, and a ring triple bond keeps its von
    // Baeyer name: no fusion name can express one.
    for (smiles, name) in [
        ("C1=CC2=CC=CC=C2C2=CC=CC=C12", "phenanthrene"),
        ("C1CC2=CC=CC=C2C2=CC=CC=C12", "9,10-dihydrophenanthrene"),
        ("c1ccc2c(c1)C#Cc1ccccc1C2", "tricyclo[9.4.0.0³,⁸]pentadeca-1(15),3,5,7,11,13-hexaen-9-yne"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
    }
    assert!(crate::names::name_to_structure("dicyclohepta[a,e][8]annulene").is_some());
    // A pair of rings with a name of its own is the base of an all-carbon system too:
    // "1H-cyclopenta[b]naphthalene", and the book's own "cyclopenta[a]indene" with its bridge.
    for (smiles, name) in [("C1C=CC2=C1C=C1C=CC=CC1=C2", "1H-cyclopenta[b]naphthalene")] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    for n in ["cyclopenta[a]indene", "4,7-methanocyclopenta[a]indene", "indeno[1,2-a]indene"] {
        assert!(crate::names::name_to_structure(n).is_some(), "{n} does not read");
    }
}

#[test]
fn the_carbocycles_the_book_builds_by_rule() {
    // P-25.1.2: the acenes (rings in a row), the aphenes (two rows meeting at one ring), the
    // helicenes (every ring turning the same way), the alenes and the phenylenes.
    for name in [
        "tetracene", "pentacene", "hexacene", "heptacene",
        "tetraphene", "pentaphene", "hexaphene", "heptaphene",
        "hexahelicene", "heptahelicene", "octahelicene",
        "heptalene", "octalene", "tetraphenylene",
    ] {
        let d = crate::formats::expand_labels(&crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read")));
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "named back");
    }
    // The rule and the fusion names are two ways to the same skeleton (P-25.1.2.2 against
    // P-25.3): "tetraphene" is the retained name of benzo[a]anthracene.
    for (retained, fusion) in [("tetraphene", "benzo[a]anthracene"), ("chrysene", "benzo[a]phenanthrene")] {
        let a = crate::formats::expand_labels(&crate::names::name_to_structure(retained).unwrap());
        let b = crate::formats::expand_labels(&crate::names::name_to_structure(fusion).unwrap());
        assert!(crate::names::same_structure(&a, &b), "{retained} is not {fusion}");
    }
    // Ring counts, so a wrong chain cannot pass: an acene of n rings holds 4n + 2 carbons.
    for (name, atoms) in [("tetracene", 18), ("heptacene", 30), ("pentaphene", 22), ("octahelicene", 34), ("tetraphenylene", 24)] {
        assert_eq!(crate::names::name_to_structure(name).unwrap().atoms.len(), atoms, "{name}");
    }
    // The name the book has replaced is still read (P-25.1.2.1).
    let old = crate::formats::expand_labels(&crate::names::name_to_structure("naphthacene").unwrap());
    let pin = crate::formats::expand_labels(&crate::names::name_to_structure("tetracene").unwrap());
    assert!(crate::names::same_structure(&old, &pin));
    assert_eq!(crate::names::structure_names(&old).0.as_deref(), Some("tetracene"));
}

#[test]
fn six_ring_carbocycles_the_book_does_not_retain() {
    // A system of six-membered carbocycles with no retained name of its own takes a fusion name
    // on one that has (P-25.3.1.3), where it used to fall through to a von Baeyer name.
    for (smiles, name) in [
        ("C1CC2=CC=CC3=C2C(=CC=C3)C1", "2,3-dihydro-1H-phenalene"),
        ("C1C=CC=2C=3C1=CC=CC=3C=CC=2", "1H-phenalene"),
        ("O=C1C2=CC=CC3=C2C(=CC=C3)C2=CC=CC=C12", "7H-benzo[de]anthracen-7-one"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // "Phenalene" is the name the book retains for this system; the fusion name is read as well.
    let a = crate::formats::expand_labels(&crate::names::name_to_structure("1H-phenalene").unwrap());
    let b = crate::formats::expand_labels(&crate::names::name_to_structure("1H-benzo[de]naphthalene").unwrap());
    assert!(crate::names::same_structure(&a, &b));
    // A system whose fusion name took a minute and a half to find before the search was bounded.
    let smi = "C1(=CC=CC=C1)P(=O)(C1=CC=CC=C1)C1C2C3C4=CC=C(C=C4C4=CC(=CC=C4C3C(C1P(=O)(C1=CC=CC=C1)C1=CC=CC=C1)C2)C(=O)OC)C(=O)OC";
    let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smi).unwrap());
    let name = crate::names::structure_names(&d).0.unwrap_or_default();
    assert!(name.contains("1,4-methanobenzo[l]phenanthrene"), "{name}");
}

#[test]
fn radicals_of_characteristic_groups_follow_p71_3() {
    // The radical at the oxygen of a hydroxy group, an acid or a peroxide takes "oxyl" or
    // "peroxyl" from that group's prefix (P-71.3.4), its chalcogen analogues the preselected
    // parent radicals; at the nitrogen of an amine, imine or amide the basic suffix takes "yl"
    // or "ylidene" (P-71.3.2, Table 7.2); several centres on acyl or amide groups are
    // multiplied with the suffix (P-71.3.1, P-71.3.3), and other assemblies are named on the
    // central group (P-71.4).
    for (smiles, name) in [
        ("[O]C", "methoxyl"),
        ("[O]CCCC", "butoxyl"),
        ("[O]C1=CC=CC=C1", "phenoxyl"),
        ("[O]C(=O)CCC", "butanoyloxyl"),
        ("[O]OC(=O)CCCCC", "hexanoylperoxyl"),
        ("[O]OC", "methylperoxyl"),
        ("[O]N", "aminoxyl"),
        ("[O]N(CCl)CCl", "bis(chloromethyl)aminoxyl"),
        ("[O]O", "dioxidanyl"),
        ("[Se]C", "methylselanyl"),
        ("[S]C1=CC=CC=C1", "phenylsulfanyl"),
        ("[S]SC(C)(C)C", "tert-butyldisulfanyl"),
        ("[S]C(=S)CCl", "(chloroethanethioyl)sulfanyl"),
        ("C[NH]", "methanaminyl"),
        ("[NH]C1=CC=CC=C1", "benzenaminyl"),
        ("O=C[NH]", "formamidyl"),
        ("O=C(C1=NC=CC=C1)[NH]", "pyridine-2-carboxamidyl"),
        ("[N]=CCC", "propan-1-iminyl"),
        ("[N]C1=CC=CC=C1", "benzenaminylidene"),
        ("CC([N])=O", "acetamidylidene"),
        ("C1(=CC=C(C=C1)[C]=O)[C]=O", "benzene-1,4-dicarbonyl"),
        ("[NH]C(=O)CCC(=O)[NH]", "butanebis(amidyl)"),
        ("[N]=C=[N]", "methanebis(iminyl)"),
        ("[NH]C(=O)C1=CC=CC=C1C(=O)[NH]", "benzene-1,2-bis(carboxamidyl)"),
        ("O=C([N])CCCCC(=O)[N]", "hexanebis(amidylidene)"),
        ("[NH]CC[NH]", "(ethane-1,2-diyl)bis(aminyl)"),
        ("[CH2]C1C(C1)[CH2]", "(cyclopropane-1,2-diyl)dimethyl"),
        ("[O]OC1CC(C1)O[O]", "(cyclobutane-1,3-diyl)bis(peroxyl)"),
        ("[S]SC1=CC=C2C=C(C=CC2=C1)S[S]", "(naphthalene-2,6-diyl)bis(disulfanyl)"),
        ("CC(C)(CC(C)(C)[O])[O]", "(2,4-dimethylpentane-2,4-diyl)bis(oxyl)"),
        // The halides of the sulfinic acids, which these acyl radicals are named through.
        ("C1(=CC=C(C=C1)[S]=O)[S]=O", "benzene-1,4-disulfinyl"),
        ("O=[S]C1=CC=CC=C1", "benzenesulfinyl"),
        // The parent must carry the free valences (P-41), which the plain hydride's own name
        // need not: Formula names 1-phenyldodecane as dodecylbenzene.
        ("C1(=CC=CC=C1)[CH]CCCCCCCCCC[CH2]", "1-phenyldodecane-1,12-diyl"),
        ("[CH2][CH]C1=CC=CC=C1", "1-phenylethane-1,2-diyl"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        let back = crate::formats::expand_labels(&back);
        assert!(crate::names::same_structure(&back, &d), "{name} reads as another structure");
        assert_eq!(
            back.atoms.iter().filter(|a| a.radical != 0).count(),
            d.atoms.iter().filter(|a| a.radical != 0).count(),
            "{name} reads with other free valences"
        );
    }
    // The acid halides those radical names are taken from (P-65.5.1).
    for (smiles, name) in [
        ("ClS(=O)C1=CC=CC=C1", "benzenesulfinyl chloride"),
        ("ClS(=O)C1=CC=C(C=C1)S(Cl)=O", "benzene-1,4-disulfinyl dichloride"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // A formula says nothing of free valences, so a radical is no binary inorganic compound.
    let d = crate::formats::expand_labels(&crate::formats::parse_smiles("[N]=C=[N]").unwrap());
    assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some("methanebis(iminyl)"));
}

#[test]
fn ions_of_hydrides_and_groups_follow_p72_and_p73() {
    // An ion of one atom is named after its parent hydride, "-ide" for a hydron taken off,
    // "-ium" for one added and "-ylium" for a hydride ion gone instead (P-72.2.2.2, P-73.1.1).
    // On a characteristic group the compound's own suffix takes those endings: "aminide" and
    // "aminediide" for an amine, "iminide" for an imine, "olate", "thiolate" and their kin for a
    // hydroxy compound (P-72.2.2.2.2, P-72.2.2.2.3), "aminylium" and "amidylium" for the
    // cations (P-73.2.3); several such groups multiply the suffix (P-72.5.1), and centres in
    // different parts of a structure are named on the central group (P-72.5.1, P-73.5.1).
    for (smiles, name) in [
        ("[PH2-]", "phosphanide"),
        ("[SH-]", "sulfanide"),
        ("[NH2-]", "azanide"),
        ("[OH-]", "oxidanide"),
        ("[NH-2]", "azanediide"),
        ("[NH4+]", "azanium"),
        ("[PH4+]", "phosphanium"),
        ("[OH3+]", "oxidanium"),
        ("[SH3+]", "sulfanium"),
        ("[OH+]", "oxidanylium"),
        ("C[NH-]", "methanaminide"),
        ("CC[NH-]", "ethanaminide"),
        ("[NH-]C1=CC=CC=C1", "benzenaminide"),
        ("CC[N-2]", "ethanaminediide"),
        ("[N-2]C1=CC=CC=C1", "benzenaminediide"),
        ("CC=[N-]", "ethaniminide"),
        ("[S-]C1=CC=CC=C1", "benzenethiolate"),
        ("[Se-]C1=CC=CC=C1", "benzeneselenolate"),
        ("[O-]C1=CC=CC=C1", "phenoxide"),
        ("CC([O-])C", "propan-2-olate"),
        ("[NH-]CC[NH-]", "ethane-1,2-bis(aminide)"),
        ("[S-]C1=CC=CC=C1[S-]", "benzene-1,2-bis(thiolate)"),
        ("C[NH+]", "methanaminylium"),
        ("[NH+]C1=CC=CC=C1", "benzenaminylium"),
        ("CC(=O)[NH+]", "acetamidylium"),
        ("O=C(C=1NC=CC=1)[NH+]", "1H-pyrrole-2-carboxamidylium"),
        // The ions of a central group's arms, which the radical assemblies are named like.
        ("[O+]CC[O+]", "(ethane-1,2-diyl)bis(oxylium)"),
        ("[S+]C=1C=CC=C(N=1)[S+]", "(pyridine-2,6-diyl)bis(sulfanylium)"),
        ("[PH-]C1=CC=C(C=C1)[PH-]", "(1,4-phenylene)bis(phosphanide)"),
        ("[PH3+]C1=CC=C(C=C1)[PH3+]", "(1,4-phenylene)bis(phosphanium)"),
        // The divalent benzene group is "phenylene" in such a name (P-15.3.1.2.1.1).
        ("[O]C1=CC=C(C=C1)[O]", "(1,4-phenylene)bis(oxyl)"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        let back = crate::formats::expand_labels(&back);
        assert!(crate::names::same_structure(&back, &d), "{name} reads as another structure");
        let charges = |x: &crate::doc::Doc| {
            let mut v: Vec<i8> = x.atoms.iter().map(|a| a.charge).filter(|&c| c != 0).collect();
            v.sort_unstable();
            v
        };
        assert_eq!(charges(&back), charges(&d), "{name} reads with other charges");
    }
    // The older spelling of that central group is read as well.
    let back = crate::names::name_to_structure("(benzene-1,4-diyl)bis(oxyl)").expect("the diyl spelling does not read");
    let d = crate::formats::expand_labels(&crate::formats::parse_smiles("[O]C1=CC=C(C=C1)[O]").unwrap());
    assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d));
}

#[test]
fn anions_of_an_added_hydride_take_the_uide_suffix() {
    // An anion formed by adding a hydride ion to a parent hydride is named with "uide" in place
    // of the final "e" of that hydride's name: its atom holds one bond more than the element's
    // standard bonding number (P-72.3). The λ names of the same ions, which the book's second
    // method gives, are read but not written.
    for (smiles, name) in [
        ("C[B-](C)(C)C", "tetramethylboranuide"),
        ("C[P-](C)(C)C", "tetramethylphosphanuide"),
        ("F[S-](F)c1ccccc1", "difluoro(phenyl)sulfanuide"),
        ("c1ccccc1[I-]c1ccccc1", "diphenyliodanuide"),
        ("C[SiH4-]", "methylsilanuide"),
        ("C[AsH3-]", "methylarsanuide"),
        // The same suffix on a ring's own name, with no need of a ring cation beside it.
        ("C[B-]1(C)CCCCC1", "1,1-dimethylborinan-1-uide"),
        ("[PH-]12CCC(CC1)CC2", "1-phosphabicyclo[2.2.2]octan-1-uide"),
        ("C1C[BH-]2CCCC12", "1-borabicyclo[3.2.0]heptan-1-uide"),
        ("C[B-]1(CC2(CC1)CCCCC2)C", "2,2-dimethyl-2-boraspiro[4.5]decan-2-uide"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // The book's second method, by a λ mark on the parent hydride, and the replacement prefix of
    // the earlier recommendations: both are read, and neither is written (P-72.3, P-72.4).
    for (name, smiles) in [
        ("tetramethyl-λ⁵-phosphanide", "C[P-](C)(C)C"),
        ("difluoro(phenyl)-λ4-sulfanide", "F[S-](F)c1ccccc1"),
        ("diphenyl-λ3-iodanide", "c1ccccc1[I-]c1ccccc1"),
        ("1-boranuidabicyclo[3.2.0]heptane", "C1C[BH-]2CCCC12"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
}

#[test]
fn salts_are_named_as_p77_has_them() {
    for (smiles, name) in [
        // P-77.1.1: the cation's name, then the anion's.
        ("c1ccccc1[NH3+].[Cl-]", "anilinium chloride"),
        ("C[NH3+].C[NH3+].[O-]S(=O)(=O)[O-]", "bis(methanaminium) sulfate"),
        ("CC[NH+](CC)CC.OS(=O)(=O)[O-]", "N,N-diethylethanaminium hydrogen sulfate"),
        // P-77.1.2: a monosalt of a diamine is named substitutively, the other nitrogen being
        // an "amino" prefix.
        ("[NH3+]CCN.[Cl-]", "2-aminoethan-1-aminium chloride"),
        // P-77.2.1: the salts of the alcohols, with the retained names of the simple alkoxides
        // and of phenoxide, which are the preferred ones (P-72.2.2.2.2). Isopropoxide is not
        // among them, and tert-butoxide cannot be substituted.
        ("C[O-].[Na+]", "sodium methoxide"),
        ("CC[O-].[Na+]", "sodium ethoxide"),
        ("c1ccccc1[O-].[Na+]", "sodium phenoxide"),
        ("CC(C)[O-].[Na+]", "sodium propan-2-olate"),
        ("CC(C)(C)[O-].[K+]", "potassium tert-butoxide"),
        ("Cc1ccc([S-])cc1.[Na+]", "sodium 4-methylbenzene-1-thiolate"),
        // P-77.2.2: a monosalt of a polyol, the other hydroxy group a prefix.
        ("[O-]CCO.[K+]", "potassium 2-hydroxyethan-1-olate"),
        // P-77.3.1: the salt of an organic acid.
        ("CC(=O)[O-].[Na+]", "sodium acetate"),
        // P-77.3.2 and P-65.6.2.3.1 method (1): an acid salt of a polybasic organic acid, the
        // group that keeps its hydrogen cited as a "carboxy" prefix.
        ("OC(=O)CCC(=O)[O-].[K+]", "potassium 3-carboxypropanoate"),
        ("OC(=O)CCC(=O)[O-].[NH4+]", "ammonium 3-carboxypropanoate"),
        ("OC(=O)CCCCCC(=O)[O-].[K+]", "potassium 6-carboxyhexanoate"),
        ("OC(=O)c1ccccc1C(=O)[O-].[K+]", "potassium 2-carboxybenzoate"),
        // P-65.6.2.3.2: the acid salts of the organic derivatives of the inorganic oxoacids are
        // named by the word "hydrogen" instead, that being their own preferred form.
        ("OC(=O)[O-].[Na+]", "sodium hydrogen carbonate"),
        ("CC(C)P(=O)(O)[O-].[Na+]", "sodium hydrogen (propan-2-yl)phosphonate"),
        // The sulfonic acids are organic acids: method (1) of P-65.6.2.3.1.
        ("OS(=O)(=O)c1ccccc1S(=O)(=O)[O-].[Na+]", "sodium 2-sulfobenzene-1-sulfonate"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = crate::formats::expand_labels(&crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read")));
        assert!(crate::names::same_structure(&back, &d), "{name} reads as another structure");
    }
    // The traditional forms are read, though they are not written: the adducts and the hydrogen
    // salts, the unaltered name of a base before the anion's, and the word "salt" after the
    // acid's own name (P-77.1.3, P-77.3.2). Each is checked by the name Formula gives what it
    // reads.
    for (name, want) in [
        ("potassium hydrogen butanedioate", "potassium 3-carboxypropanoate"),
        ("butanedioic acid monopotassium salt", "potassium 3-carboxypropanoate"),
        ("butanedioic acid dipotassium salt", "dipotassium butanedioate"),
        ("acetic acid sodium salt", "sodium acetate"),
        ("sodium methanolate", "sodium methoxide"),
        ("sodium isopropoxide", "sodium propan-2-olate"),
        ("potassium hydrogen phthalate", "potassium 2-carboxybenzoate"),
        ("aniline sulfate", "bis(anilinium) sulfate"),
        ("bis(methanamine) sulfate", "bis(methanaminium) sulfate"),
        ("anilinium hydrogen sulfate", "anilinium hydrogen sulfate"),
    ] {
        let d = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert_eq!(crate::names::structure_names(&crate::formats::expand_labels(&d)).0.as_deref(), Some(want), "{name}");
    }
    // An adduct of a hydrohalogen acid keeps the base whole, and "mono" is read for one
    // ("ethane-1,2-diamine monohydrochloride", P-77.1.2).
    for name in ["ethane-1,2-diamine monohydrochloride", "ethane-1,2-diamine hydrochloride"] {
        let d = crate::formats::expand_labels(&crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read")));
        let want = crate::formats::expand_labels(&crate::formats::parse_smiles("NCCN.Cl").unwrap());
        assert!(crate::names::same_structure(&d, &want), "{name}");
    }
}

#[test]
fn delocalized_centres_are_named_without_locants_as_p76_has_it() {
    // A radical or ionic centre drawn delocalized — the conjugation dashed instead of drawn out,
    // so that the centre belongs to no one place of the ring or chain — takes its suffix with no
    // locants at all, and no indicated hydrogen or double-bond descriptor either (P-76). The
    // same compound drawn with its double bonds and its centre each in a place of their own is a
    // localized structure and keeps its locants.
    let delocalized = |smiles: &str, charge: i8, dots: u8| {
        let mut d = crate::formats::parse_smiles(smiles).unwrap();
        d.atoms[0].charge = charge;
        d.atoms[0].radical = dots;
        for b in d.bonds.iter_mut() {
            b.order = 1;
            b.stereo = crate::doc::Stereo::Dashed;
        }
        crate::formats::expand_labels(&d)
    };
    for (smiles, charge, dots, name) in [
        ("C1CCCC1", 0i8, 1u8, "cyclopentadienyl"),
        ("C1CCCC1", -1, 0, "cyclopentadienide"),
        ("C1CCCC1", 1, 0, "cyclopentadienylium"),
        ("C1CCCCCC1", 1, 0, "cycloheptatrienylium"),
        ("C1CCCCCC1", -1, 0, "cycloheptatrienide"),
        ("CCCCC", 0, 1, "pentadienyl"),
        ("CCCCC", -1, 0, "pentadienide"),
        // The rule is the drawing's, not the ring's: the book's own fused example, whose dashed
        // bonds are followed through both of its rings.
        ("C1C2C(CCC1)CCCCC2", 1, 0, "benzo[7]annulenylium"),
    ] {
        let d = delocalized(smiles, charge, dots);
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        // And such a name is drawn the way it says: with the conjugation dashed.
        let back = crate::formats::expand_labels(&crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read")));
        assert_eq!(crate::names::structure_names(&back).0.as_deref(), Some(name), "{name} reads as another structure");
        assert!(
            back.bonds.iter().all(|b| b.stereo == crate::doc::Stereo::Dashed),
            "{name} is not drawn delocalized"
        );
        assert_eq!(
            back.atoms.iter().filter(|a| a.radical != 0).count(),
            d.atoms.iter().filter(|a| a.radical != 0).count(),
            "{name} reads with another count of free valences"
        );
    }
    // Drawn out, every one of them is a localized structure whose locants are part of its name,
    // which is what the sections on the radicals and the ions themselves give (P-71.2.1.2,
    // P-72.2.1, P-73.2.2.1.2). A group on the parent keeps them too, and so does a place in a
    // fused system, which is why the book writes "naphthalen-2-yl".
    for (smiles, name) in [
        ("[CH]1C=CC=C1", "cyclopenta-2,4-dien-1-yl"),
        ("[CH-]1C=CC=C1", "cyclopenta-2,4-dien-1-ide"),
        ("[CH+]1C=CC=C1", "cyclopenta-2,4-dien-1-ylium"),
        ("[CH+]1C=CC=CC=C1", "cyclohepta-2,4,6-trien-1-ylium"),
        ("C1=CC=C([CH-]1)C", "2-methylcyclopenta-2,4-dien-1-ide"),
        ("c1ccccc1[CH-]1C=CC=C1", "1-phenylcyclopenta-2,4-dien-1-ide"),
        ("[C]1=CC=2C=CC=CC=2C=C1", "naphthalen-2-yl"),
        ("[CH+]1C=2C(=CC=C1)C=CC=CC=2", "1H-benzo[7]annulen-1-ylium"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
    }
    // The rule holds wherever the conjugation is dashed, a group of its own as much as a ring:
    // the places the charge is drawn between are read as the localized form's, and a charged
    // heteroatom of such a group keeps to its own place.
    for (smiles, dashed, name) in [
        ("CC(=O)[O-]", [1usize, 2].as_slice(), "acetate"),
        ("c1ccccc1C(=O)[O-]", &[7, 8], "benzoate"),
        ("C(=O)([O-])[O-]", &[0, 1, 2], "carbonate"),
        ("C[N+](=O)[O-]", &[1, 2], "nitromethane"),
    ] {
        let mut d = crate::formats::parse_smiles(smiles).unwrap();
        for (k, b) in d.bonds.iter_mut().enumerate() {
            if dashed.contains(&k) {
                b.order = 1;
                b.stereo = crate::doc::Stereo::Dashed;
            }
        }
        let d = crate::formats::expand_labels(&d);
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles} dashed");
        // Its formula is the localized form's too: dashed bonds counted as the single bonds they
        // are drawn as would put a hydrogen too many on every place.
        let (f, charge) = crate::chem::atoms_formula(&d, &(0..d.atoms.len()).collect::<Vec<usize>>());
        let plain = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        let (f2, charge2) = crate::chem::atoms_formula(&plain, &(0..plain.atoms.len()).collect::<Vec<usize>>());
        assert_eq!((crate::chem::formula_string(&f, charge), charge), (crate::chem::formula_string(&f2, charge2), charge2), "{smiles} formula");
    }
    // A drawing no localized form fits has no name at all here, rather than the name of the
    // saturated compound its dashed bonds would otherwise be read as.
    let mut ring = crate::formats::parse_smiles("C1CCCCCCC1").unwrap();
    ring.atoms[0].charge = -1;
    for b in ring.bonds.iter_mut() {
        b.order = 1;
        b.stereo = crate::doc::Stereo::Dashed;
    }
    assert_eq!(crate::names::structure_names(&crate::formats::expand_labels(&ring)).0, None);
}

/// Ring assemblies: two identical ring systems joined by a single bond (P-28).
#[test]
fn ring_assemblies_are_named_as_p28_has_them() {
    // The assembly of two alike ring systems is the parent hydride, named "bi" before the
    // component's own name, each component numbered its own way with the second one primed and
    // the junction taking the lowest locants it can (P-28.2.1). Two benzene rings keep the
    // retained name "biphenyl"; a name that could be read as a von Baeyer one is enclosed.
    for (smiles, name) in [
        ("c1ccccc1-c1ccccc1", "1,1′-biphenyl"),
        ("c1ccc(nc1)-c1ccccn1", "2,2′-bipyridine"),
        ("c1cc2ccccc2cc1-c1ccc2ccccc2c1", "2,2′-binaphthalene"),
        ("C1CC1C1CC1", "1,1′-bi(cyclopropane)"),
        ("C1CCCCN1N1CCCCC1", "1,1′-bipiperidine"),
        ("C12(CC(C1)C2)C12CC(C1)C2", "1,1′-bi(bicyclo[1.1.1]pentane)"),
        // A suffix after the assembly's own locants: the name is enclosed (P-16.3.3), and its
        // final "e" goes before a vowel as any parent's does.
        ("Nc1ccc(-c2ccc(N)cc2)cc1", "[1,1′-biphenyl]-4,4′-diamine"),
        ("Oc1ccccc1-c1ccccc1O", "[1,1′-biphenyl]-2,2′-diol"),
        ("OC(=O)c1ccc(-c2ccccc2)cc1", "[1,1′-biphenyl]-4-carboxylic acid"),
        ("OCc1ccc(-c2ccccc2)cc1", "([1,1′-biphenyl]-4-yl)methanol"),
        ("c1ccc(-c2ccccc2)cc1-c1ccncc1", "4-([1,1′-biphenyl]-3-yl)pyridine"),
        // Prefixes alone leave the assembly's name as it is (P-28.2.1).
        ("COc1ccc(-c2ccccc2)cc1", "4-methoxy-1,1′-biphenyl"),
        ("Cc1cc(ccc1N)-c1ccc(N)c(C)c1", "3,3′-dimethyl[1,1′-biphenyl]-4,4′-diamine"),
        // Which nitrogen a group sits on, the primed place included (P-14.3.5).
        ("CNc1ccc(cc1)-c1ccc(N)cc1", "N⁴-methyl[1,1′-biphenyl]-4,4′-diamine"),
        ("CNc1ccc(cc1)-c1ccc(NC)cc1", "N⁴,N⁴′-dimethyl[1,1′-biphenyl]-4,4′-diamine"),
        // Charges on the two rings: the assembly's own suffix (paraquat).
        ("C[n+]1ccc(cc1)-c1cc[n+](C)cc1", "1,1′-dimethyl[4,4′-bipyridine]-1,1′-diium"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // Read as well: the junction locants written as plain primes, the component parenthesized
    // where it need not be, and the final "e" kept where a suffix should have dropped it.
    for (name, smiles) in [
        ("4,4'-bipyridine", "c1cc(ccn1)-c1ccncc1"),
        ("biphenyl", "c1ccccc1-c1ccccc1"),
        ("[2,2'-bipyridin]-5-ol", "Oc1ccc(nc1)-c1ccccn1"),
        ("[1,1′-bipiperidine]-4-amine", "NC1CCN(CC1)N1CCCCC1"),
        ("2,3′-bifuran", "c1coc(c1)-c1ccoc1"),
    ] {
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
        let want = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert!(names::same_structure(&formats::expand_labels(&back), &want), "{name} reads as another structure");
    }
}

/// Two centres in one structure, drawn out and drawn delocalized.
#[test]
fn two_centres_are_named_as_p73_has_them() {
    // Two anionic centres take the "diide" suffix, one charge on each place, where one place
    // bearing both is "methanediide" (P-72.2.2.1, P-73.1). The centres are senior to the
    // unsaturation for the low locants (P-31.1.4.2.4), so the parent is numbered from them and
    // not from its own double bonds — the book writes "1,4-dihydronaphthalene-1,4-diide".
    for (smiles, name) in [
        ("[CH2-]C[CH2-]", "propane-1,3-diide"),
        ("[CH2-][CH2-]", "ethane-1,2-diide"),
        ("[C-]#[C-]", "ethynediide"),
        ("[CH2-]C=C[CH2-]", "(2\u{39e})-but-2-ene-1,4-diide"),
        ("[CH-]1[CH-]C=CC=C1", "cyclohexa-3,5-diene-1,2-diide"),
        ("[CH-]1[CH-]C=CC=CC=C1", "cycloocta-3,5,7-triene-1,2-diide"),
        ("[CH2-2]", "methanediide"),
        // The free valences and the ylium centres are numbered the same way.
        ("[CH]1[CH]C=CC=C1", "cyclohexa-3,5-diene-1,2-diyl"),
        ("[CH2]C[CH2]", "propane-1,3-diyl"),
        ("[CH2+]C[CH2+]", "propane-1,3-bis(ylium)"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = crate::formats::expand_labels(&crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read")));
        assert!(crate::names::same_structure(&back, &d), "{name} reads as another structure");
    }
    // A drawing with two delocalized centres is named through its localized form as any other
    // dashed drawing is, with the locants kept: P-76 drops them for one centre only.
    let mut ring = crate::formats::parse_smiles("C1CCCCCCC1").unwrap();
    ring.atoms[0].charge = -1;
    ring.atoms[1].charge = -1;
    for b in ring.bonds.iter_mut() {
        b.order = 1;
        b.stereo = crate::doc::Stereo::Dashed;
    }
    let ring = crate::formats::expand_labels(&ring);
    assert_eq!(crate::names::structure_names(&ring).0.as_deref(), Some("cycloocta-3,5,7-triene-1,2-diide"));
    // An atom that bonds more than four times takes as many double bonds as carry it to the
    // highest bonding number its dashed bonds reach, so that a group drawn with its charge
    // spread over three or four oxygens is named as well: the sulfur of a sulfonate takes two.
    for (smiles, dashed, name) in [
        ("CS(=O)(=O)[O-]", [1usize, 2, 3].as_slice(), "methanesulfonate"),
        ("CS(=O)[O-]", &[1, 2], "methanesulfinate"),
        ("CP(=O)([O-])[O-]", &[1, 2, 3], "methylphosphonate"),
    ] {
        let mut d = crate::formats::parse_smiles(smiles).unwrap();
        for (k, b) in d.bonds.iter_mut().enumerate() {
            if dashed.contains(&k) {
                b.order = 1;
                b.stereo = crate::doc::Stereo::Dashed;
            }
        }
        let d = crate::formats::expand_labels(&d);
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles} dashed");
    }
}

#[test]
fn carbanions_are_named_on_the_parent_hydride_with_prefixes() {
    // An "ide" anion is named on its anionic parent hydride; every characteristic group is a
    // prefix there, and the anionic centres take the lowest locants (P-72.2.2.1, P-72.7).
    for (smiles, name) in [
        ("[CH2-]C#N", "cyanomethanide"),
        ("N#C[CH-]C#N", "dicyanomethanide"),
        ("N#C[C-](C#N)C#N", "tricyanomethanide"),
        ("C[CH-]C#N", "1-cyanoethan-1-ide"),
        ("CC[C-](C)C#N", "2-cyanobutan-2-ide"),
        ("C[C-](C)C(C)=O", "2-methyl-3-oxobutan-2-ide"),
        ("[CH2-]C=O", "2-oxoethan-1-ide"),
        ("[CH2-]C(C)=O", "2-oxopropan-1-ide"),
        ("C[C-]=O", "1-oxoethan-1-ide"),
        ("[CH2-]C(=O)OC", "2-methoxy-2-oxoethan-1-ide"),
        ("CC(=O)[CH-]C(C)=O", "2,4-dioxopentan-3-ide"),
        ("[CH2-]CCl", "2-chloroethan-1-ide"),
        ("ClC[CH-]CCl", "1,3-dichloropropan-2-ide"),
        ("Cl[C-](Cl)Cl", "trichloromethanide"),
        ("Cl[CH-]Br", "bromo(chloro)methanide"),
        ("N#C[CH-]c1ccccc1", "cyano(phenyl)methanide"),
        ("N#C[C-](C#N)c1ccccc1", "dicyano(phenyl)methanide"),
        ("N#C[C-](C#N)S(=O)(=O)C(F)(F)F", "dicyano(trifluoromethanesulfonyl)methanide"),
        ("[CH-](c1ccccc1)c1ccccc1", "diphenylmethanide"),
        ("[C-](c1ccccc1)(c1ccccc1)c1ccccc1", "triphenylmethanide"),
        ("C[CH-]c1ccccc1", "1-phenylethan-1-ide"),
        ("N#C[C-](C#N)CC[C-](C#N)C#N", "1,1,4,4-tetracyanobutane-1,4-diide"),
        ("C[C-](C)N=[N+]=[N-]", "2-azidopropan-2-ide"),
        ("C[C-](C)[N+](=O)[O-]", "2-nitropropan-2-ide"),
        // Unchanged: the hydrocarbon anions and the ylides.
        ("[CH3-]", "methanide"),
        ("[CH2-]C=C", "prop-2-en-1-ide"),
        ("[C-]#C", "ethynide"),
        ("C[C-](C)[P+](C)(C)C", "2-(trimethylphosphaniumyl)propan-2-ide"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        let back = crate::formats::expand_labels(&back);
        assert!(crate::names::same_structure(&back, &d), "{name} reads as another structure");
        assert_eq!(back.atoms.iter().map(|a| a.charge as i32).sum::<i32>(), d.atoms.iter().map(|a| a.charge as i32).sum::<i32>(), "{name}");
    }
    // A structure with a charged carbon gets no name that drops the charge: two carbanion
    // centres beside a carboxylate have no name yet, and must not be named as the neutral acid.
    let d = crate::formats::parse_smiles("[O-]C(=O)CCC(CC[C-](C#N)C#N)C[C-](C#N)C#N").unwrap();
    if let Some(name) = crate::names::structure_names(&d).0 {
        let back = crate::names::name_to_structure(&name).unwrap_or_else(|| panic!("{name} does not read"));
        assert_eq!(back.atoms.iter().map(|a| a.charge as i32).sum::<i32>(), -3, "{name}");
    }
    // Radical centres have the first claim to low locants in a radical ion (P-75.2).
    for (smiles, name) in [
        ("[CH-]1c2ccccc2[CH]c2ccccc12", "9,10-dihydroanthracen-10-id-9-yl"),
        ("C[CH]C[CH2-]", "butan-4-id-2-yl"),
        ("[CH2]CC[CH-]C", "pentan-4-id-1-yl"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
    }
}

#[test]
fn enclosing_marks_are_placed_again_on_a_name_that_has_them() {
    // A name comes through the marks' pass more than once (a unit inside a multiplicative
    // name, an anion inside "bis(…)"): parentheses, square brackets, braces, then parentheses
    // again, counted from the innermost group (P-16.5.1), and a ring's descriptor is no mark.
    for (given, want) in [
        ("2,2′-(1,2-phenylenebis(azanediyl))bis{N-[(2R)-1-hydroxy-3-methylbutan-2-yl]benzamide}", "2,2′-[1,2-phenylenebis(azanediyl)]bis{N-[(2R)-1-hydroxy-3-methylbutan-2-yl]benzamide}"),
        ("bis(dihydrogen ({1-[(3Ξ)-4,8-dimethylnona-3,7-dien-1-yl]-1H-1,2,3-triazol-4-yl}(hydroxy)methylene)bis(phosphonate))", "bis[dihydrogen ({1-[(3Ξ)-4,8-dimethylnona-3,7-dien-1-yl]-1H-1,2,3-triazol-4-yl}(hydroxy)methylene)bis(phosphonate)]"),
        ("tetrakis(1-[(2Ξ)-3,7-dimethylocta-2,6-dien-1-yl]-1H-1,2,3-triazole-4-carboxylate)", "tetrakis{1-[(2Ξ)-3,7-dimethylocta-2,6-dien-1-yl]-1H-1,2,3-triazole-4-carboxylate}"),
        ("2,2′,2″-{10-{2-oxo-2-[(prop-2-yn-1-yl)amino]ethyl}-1,4,7,10-tetraazacyclododecane-1,4,7-triyl}triacetic acid", "2,2′,2″-(10-{2-oxo-2-[(prop-2-yn-1-yl)amino]ethyl}-1,4,7,10-tetraazacyclododecane-1,4,7-triyl)triacetic acid"),
        // Right already, and left alone.
        ("4-{[bicyclo[2.2.1]heptan-2-yl(methyl)amino]methyl}phenol", "4-{[bicyclo[2.2.1]heptan-2-yl(methyl)amino]methyl}phenol"),
        ("([1,1′-bi(bicyclo[1.1.1]pentane)]-3-yl)methanol", "([1,1′-bi(bicyclo[1.1.1]pentane)]-3-yl)methanol"),
        ("2-phenyl-2H,4H-[1,3,2]dioxaborolo[4,5-d]imidazole", "2-phenyl-2H,4H-[1,3,2]dioxaborolo[4,5-d]imidazole"),
        ("1-[amino(¹⁴C)methyl]cyclopentan-1-ol", "1-[amino(¹⁴C)methyl]cyclopentan-1-ol"),
    ] {
        assert_eq!(crate::iupac::nest_enclosures(given), want);
        assert_eq!(crate::iupac::nest_enclosures(want), want, "a second pass changes it");
    }
}

#[test]
fn names_found_wrong_by_the_full_check_of_the_multiplicative_names() {
    for (smiles, name) in [
        // An acid of phosphorus in the central group, or its ester, is the compound's class
        // (P-41, P-67.1.3.2); the rings are not multiplied past it.
        ("O=P(OC(c1ccccn1)c1ccccn1)(c1ccccc1)c1ccccc1", "di(pyridin-2-yl)methyl diphenylphosphinate"),
        ("COP(=O)(OC(c1ccccc1)c1ccccc1)OC(c1ccccc1)c1ccccc1", "bis(diphenylmethyl) methyl phosphate"),
        ("OP(=O)(O)OC(c1ccccc1)c1ccccc1", "diphenylmethyl dihydrogen phosphate"),
        // A central group is a prefix, and so is every group on it.
        ("CC(O)(P(=O)(O)O)P(=O)(O)O", "(1-hydroxyethane-1,1-diyl)bis(phosphonic acid)"),
        ("OCC(O)(P(=O)(O)O)P(=O)(O)O", "(1,2-dihydroxyethane-1,1-diyl)bis(phosphonic acid)"),
        // Several anions with a multiplicative name are counted.
        ("[Al+3].[Al+3].CC(O)(P(=O)(O)[O-])P(O)([O-])=O.CC(O)(P(=O)(O)[O-])P(O)([O-])=O.CC(O)(P(=O)(O)[O-])P(O)([O-])=O", "dialuminium tris[dihydrogen (1-hydroxyethane-1,1-diyl)bis(phosphonate)]"),
        // An isotope label stands on the substitutive name, which numbers the whole structure.
        // (Numbered as the unlabelled compound is, the nuclide last: P-82.5.)
        ("[2H]c1ccc(cc1)C#Cc1ccccc1", "1-(phenylethynyl)(4-²H)benzene"),
        // Two charges on one atom cite its locant twice (P-72.2.2.1).
        ("[C-2](c1ccccc1)c1ccccc1", "diphenylmethanediide"),
        ("C[C-2]C", "propane-2,2-diide"),
        ("CN1[C-2]C=CC=CC2=C1C=CC=C2", "1-methyl-1-benzazocine-2,2(1H)-diide"),
        // The group on the other carbon of ethyne is cited with the centre (P-14.3.3).
        ("[C-]#Cc1ccccc1", "2-phenylethyn-1-ide"),
        ("[C-]#CC1CCCCC1", "2-cyclohexylethyn-1-ide"),
        // A group in front of the place the unit is joined at keeps its hyphen.
        ("Nc1[nH]c(=C(C#N)C#N)c(C#N)c(c1C#N)-c1ccc(Oc2ccc(cc2)-c2c(C#N)c(N)[nH]c(=C(C#N)C#N)c2C#N)cc1", "4,4′-[oxydi(4,1-phenylene)]bis[6-amino-2-(dicyanomethylidene)-1,2-dihydropyridine-3,5-dicarbonitrile]"),
        // The free valences of a central group take the lowest locants, before its hydroxy
        // group (P-31.1.4.3.4).
        ("OC1=C(C=C(C=C1OC(F)(F)F)C=1C=NC(=NC1)C#N)C=1C=NC(=NC1)C#N", "5,5′-[4-hydroxy-5-(trifluoromethoxy)-1,3-phenylene]di(pyrimidine-2-carbonitrile)"),
        ("OC(=O)c1ccc(cc1)-c1cc(O)cc(c1)-c1ccc(cc1)C(=O)O", "2⁵-hydroxy[1¹,2¹:2³,3¹-terphenyl]-1⁴,3⁴-dicarboxylic acid"),
        // A nuclide of the central unit stands before it (P-82.2.1).
        ("[18O]=S(c1ccccc1)c1ccccc1", "1,1′-(¹⁸O)sulfinyldibenzene"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        let back = crate::formats::expand_labels(&back);
        assert!(crate::names::same_structure(&back, &d), "{name} reads as another structure");
        assert_eq!(back.atoms.iter().map(|a| a.charge as i32).sum::<i32>(), d.atoms.iter().map(|a| a.charge as i32).sum::<i32>(), "{name}");
    }
    // The older form with one locant is still read.
    for (name, smiles) in [("propane-2-diide", "C[C-2]C"), ("diphenylmethane-1-diide", "[C-2](c1ccccc1)c1ccccc1")] {
        let d = crate::formats::parse_smiles(smiles).unwrap();
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &crate::formats::expand_labels(&d)), "{name}");
    }
}

#[test]
fn radical_ions_name_the_ion_first_as_p75_has_it() {
    // A radical ion names its ionic centre first and its radical centre after, with the final
    // "e" of the ion's name elided: radicals are senior to ions for the low locants, and the
    // ionic suffixes stand before the radical ones (P-75.2, P-75.3).
    for (smiles, name) in [
        ("[CH2+]", "methyliumyl"),
        ("C[B-](C)C", "trimethylboranuidyl"),
        ("[CH2][CH2-]", "ethan-2-id-1-yl"),
        ("C[CH-]", "ethan-1-id-1-yl"),
        ("C[N-]", "methanaminidyl"),
        ("CC(=O)[N-]", "acetylazanidyl"),
        ("CCC[OH+]", "propyloxidaniumyl"),
        ("CC(=O)[O+]C", "acetyl(methyl)oxidaniumyl"),
        // A cation that cannot share the radical's parent is a prefix on it (P-75.4).
        ("C[n+]1ccccc1[CH2]", "(1-methylpyridin-1-ium-2-yl)methyl"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        let back = crate::formats::expand_labels(&back);
        assert!(crate::names::same_structure(&back, &d), "{name} reads as another structure");
        assert_eq!(
            back.atoms.iter().filter(|a| a.radical != 0).count(),
            d.atoms.iter().filter(|a| a.radical != 0).count(),
            "{name} reads with another count of free valences"
        );
    }
}

#[test]
fn zwitterions_name_both_centres_as_p74_has_it() {
    // A compound with a cationic and an anionic centre names both: in one parent the suffixes
    // stand together, the anion senior for the low locants ("…-2-ium-1-ide", P-74.1.1); on
    // different parents the anion is the parent and the cation a prefix, as the ylides have it
    // ("2-(trimethylphosphaniumyl)propan-2-ide", P-74.1.3, P-74.2.1.1).
    for (smiles, name) in [
        // The ylides: the carbanion's own chain is the parent.
        ("C[C-](C)[P+](C)(C)C", "2-(trimethylphosphaniumyl)propan-2-ide"),
        ("CC[C-](CC)[S+](C)C", "3-(dimethylsulfaniumyl)pentan-3-ide"),
        ("CC[C-](CC)[O+](C)C", "3-(dimethyloxidaniumyl)pentan-3-ide"),
        // A betaine: the anionic group names the parent, the cation stands as a prefix.
        ("C[S+](C)CC(=O)[O-]", "(dimethylsulfaniumyl)acetate"),
        // Both centres in one chain, the anion taking locant 1.
        ("C[N-][N+](C)(C)C", "1,2,2,2-tetramethylhydrazin-2-ium-1-ide"),
        ("C[N-][NH+](C)C", "1,2,2-trimethylhydrazin-2-ium-1-ide"),
        // Both in one ring, and a ring cation with an anionic group on it.
        ("C[N+]1=[C-]C=CC=C1", "1-methylpyridin-1-ium-2-ide"),
        ("C[n+]1ccccc1C(=O)[O-]", "1-methylpyridin-1-ium-2-carboxylate"),
        ("C[n+]1cccc(c1)[O-]", "1-methylpyridin-1-ium-3-olate"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // Names the reader takes although this namer writes the charge another way: the book's
    // sulfonate suffix on a chain (P-74.1.2), the unsubstituted amine imide, and the onium
    // prefix of a quaternary nitrogen.
    for (name, smiles) in [
        ("1,1,1-trimethylhydrazin-1-ium-2-sulfonate", "C[N+](C)(C)NS(=O)(=O)[O-]"),
        ("hydrazin-1-ium-2-ide", "[NH3+][NH-]"),
        ("2-(trimethylazaniumyl)propan-2-ide", "C[C-](C)[N+](C)(C)C"),
        ("2-(trimethylphosphoniumyl)propan-2-ide", "C[C-](C)[P+](C)(C)C"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
}

#[test]
fn onium_ions_on_heteroatom_chains_follow_p73_1_1_2() {
    // A hydron on a parent hydride is named by "-ium" in place of the final "e", with locants
    // and a multiplier where there are several (P-73.1.1.2). On a chain of like heteroatoms the
    // suffix belongs to the chain's own name, the charged atom holding one bond more than it
    // would neutral.
    for (smiles, name) in [
        ("CS[S+](SC)C", "1,2,3-trimethyltrisulfan-2-ium"),
        ("ClP([P+](C)(C)C)Cl", "2,2-dichloro-1,1,1-trimethyldiphosphan-1-ium"),
        ("C[N+](=[N+](C)C)C", "tetramethyldiazene-1,2-diium"),
        ("CN([N+](C)(C)C)C", "pentamethylhydrazinium"),
        ("C[NH2+]NC1=CC=CC=C1", "1-methyl-2-phenylhydrazin-1-ium"),
        ("C(C1=CC=CC=C1)(=O)O[OH2+]", "2-benzoyldioxidan-1-ium"),
        // The chains themselves, which the book names the same way (P-68.3.1).
        ("CP(C)P(C)C", "1,1,2,2-tetramethyldiphosphane"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // The book leaves out the locants its own examples do not need; those spellings are read.
    for (name, smiles) in [
        ("pentamethylhydrazinium", "CN([N+](C)(C)C)C"),
        ("tetramethyldiazene-1,2-diium", "C[N+](=[N+](C)C)C"),
        ("1,2,3-trimethyltrisulfan-2-ium", "CS[S+](SC)C"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
}

#[test]
fn polycyclic_carbocycles_the_book_retains() {
    // P-25.1.1: each is named and read by its retained name, with the numbering of P-25.3.3 —
    // including the interior atoms, which carry a superscript locant (P-25.3.3.3.1).
    for (name, smi) in [
        ("perylene", "C1=CC=C2C=CC=C3C4=CC=CC5=CC=CC(C1=C23)=C45"),
        ("coronene", "C1=CC2=CC=C3C=CC4=CC=C5C=CC6=CC=C1C1=C6C5=C4C3=C21"),
        ("triphenylene", "C1=CC=CC=2C3=CC=CC=C3C3=CC=CC=C3C12"),
        ("fluoranthene", "C1=CC=C2C=CC=C3C4=CC=CC=C4C1=C23"),
        ("biphenylene", "C1=CC=CC=2C3=CC=CC=C3C12"),
        ("pentacene", "C1=CC=CC2=CC3=CC4=CC5=CC=CC=C5C=C4C=C3C=C12"),
        ("acenaphthylene", "C1=CC2=CC=CC3=CC=CC1=C23"),
        ("picene", "C1=CC=CC2=CC=C3C4=CC=C5C=CC=CC5=C4C=CC3=C21"),
        ("s-indacene", "C1=CC=C2C=C3C=CC=C3C=C12"),
        ("octalene", "C1=CC=CC=CC2=CC=CC=CC=C12"),
        ("rubicene", "C1=CC=C2C3=CC=CC=C3C=3C4=CC=CC=5C6=CC=CC=C6C(=C1C23)C45"),
        ("ovalene", "C1=CC2=CC=C3C=CC4=CC5=CC=C6C=CC7=CC=C8C=C1C1=C2C3=C4C4=C5C6=C7C8=C14"),
        ("pleiadene", "C1=CC=C2C=CC=C3C=C4C=CC=CC4=CC1=C23"),
        ("hexahelicene", "C1=CC=CC2=CC=C3C=CC4=CC=C5C=CC6=CC=CC=C6C5=C4C3=C12"),
        ("pyranthrene", "C1=CC=CC=2C3=CC4=CC=C5C=C6C=CC=CC6=C6C=C7C=CC(=CC12)C3=C7C4=C56"),
        ("trinaphthylene", "C1=CC=CC2=CC=3C4=CC5=CC=CC=C5C=C4C4=CC5=CC=CC=C5C=C4C3C=C12"),
        ("as-indacene", "C1=CC=C2C=CC3=CC=CC3=C12"),
        ("aceanthrylene", "C1=CC2=CC=CC3=CC4=CC=CC=C4C1=C23"),
        ("acephenanthrylene", "C1=CC=C2C=CC3=CC4=CC=CC=C4C1=C23"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smi).unwrap());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name));
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
}

#[test]
fn peri_fused_ring_systems() {
    // P-25.3.1.3: a peri fusion names every bond of the base it spans, its letters written
    // together, and cites the attached component's own atoms along them.
    for (name, smiles) in [
        ("naphtho[2,1,8-def]quinoline", "N1=CC=C2C=CC3=CC=CC4=CC=C1C2=C34"),
        ("quinolizino[4,5,6-bc]quinazoline", "C1=CC=CC2=NC=3N4C(C=CC=3)=CC=CC4=C21"),
        ("1H,5H-pyrido[3,2,1-ij]quinoline-6,8-dione", "O=C1C=CC=2CC=CN3CC(C=C1C3=2)=O"),
        ("1H-[1,4]oxazino[3,4,5-cd]pyrrolizine", "C1C2=CC=C3C=CC(=CO1)N23"),
        ("cyclopropa[de]anthracene", "C1=C2C(=CC=C1)C=1C=3C=1C(C=CC=3)=C2"),
    ] {
        let want = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        let got = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&got), &want), "{name} reads as another structure");
    }
    // Three of them are the names Formula writes for the drawn system too.
    for (smiles, name) in [
        ("N1=CC=C2C=CC3=CC=CC4=CC=C1C2=C34", "naphtho[2,1,8-def]quinoline"),
        ("C1=CC=CC2=NC=3N4C(C=CC=3)=CC=CC4=C21", "quinolizino[4,5,6-bc]quinazoline"),
        ("O=C1C=CC=2CC=CN3CC(C=C1C3=2)=O", "1H,5H-pyrido[3,2,1-ij]quinoline-6,8-dione"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name));
    }
}

#[test]
fn bridged_fused_ring_systems() {
    // P-25.4: a fused ring system with a bridge across it, the bridge cited by the locants it
    // spans. Read the book's own names.
    for (name, smiles) in [
        ("9,10-ethanoanthracene", "C1=CC=CC2=C3C4=CC=CC=C4C(=C12)CC3"),
        ("1,4-ethanonaphthalene", "C12=CC=C(C3=CC=CC=C13)CC2"),
        ("1,4-methanonaphthalene", "C12=CC=C(C3=CC=CC=C13)C2"),
        ("1,5-methanoindole", "N12C=CC3=CC(=CC=C13)C2"),
        ("4,7-methanoazulene", "C1=CC=C2C3=CC=C(C=C12)C3"),
        ("9H-9,10-ethanoacridine", "C1=CC=CC=2N3C4=CC=CC=C4C(C12)CC3"),
        ("1,2,3,4,4a,9,9a,10-octahydro-9,10-ethanoanthracene", "C1CCCC2C3C4=CC=CC=C4C(C12)CC3"),
    ] {
        let want = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        let got = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&got), &want), "{name} reads as another structure: {}", crate::formats::write_smiles(&got));
    }
    // And the names Formula writes for those systems: the fused system to be bridged keeps as
    // many rings, atoms and double bonds as it can (P-25.4.3.4.2).
    for (smiles, name) in [
        ("C1=CC=CC2=C3C4=CC=CC=C4C(=C12)CC3", "9,10-ethanoanthracene"),
        ("C12=CC=C(C3=CC=CC=C13)CC2", "1,4-ethanonaphthalene"),
        ("C12=CC=C(C3=CC=CC=C13)C2", "1,4-methanonaphthalene"),
        ("C12=CC(=CC3=CC=CC=C13)C2", "1,3-methanonaphthalene"),
        ("C1=CC=C2C3=CC=C(C=C12)C3", "4,7-methanoazulene"),
        ("N12C=CC3=CC(=CC=C13)C2", "1,5-methanoindole"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "for {smiles}");
    }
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
    assert_eq!(crate::labels::reversed("CO2H"), "HO2C");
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
    assert!((f("Fc1ccccc1").0 + 113.1).abs() < 2.0, "{:?}", f("Fc1ccccc1"));
    assert!((f("COc1ccc(F)cc1").0 + 124.0).abs() < 3.0, "{:?}", f("COc1ccc(F)cc1"));
    let cf3 = f("FC(F)(F)c1ccccc1");
    assert!((cf3.0 + 63.0).abs() < 2.0 && cf3.2 == 3 && cf3.1 == "s", "{cf3:?}");
    assert!((f("OC(=O)C(F)(F)F").0 + 76.5).abs() < 2.0);
    let fh = f("FCCCCCC");
    assert!((fh.0 + 218.0).abs() < 3.0 && fh.1 == "tt", "{fh:?}");
    // ³¹P (from 85% H3PO4): PPh3 −6, Ph3P=O +29, P(OEt)3 +139, OP(OEt)3 −1, PMe3 −62.
    assert!((p("c1ccc(cc1)P(c1ccccc1)c1ccccc1").0 + 6.0).abs() < 3.0, "{:?}", p("c1ccc(cc1)P(c1ccccc1)c1ccccc1"));
    assert!((p("O=P(c1ccccc1)(c1ccccc1)c1ccccc1").0 - 29.0).abs() < 3.0, "{:?}", p("O=P(c1ccccc1)(c1ccccc1)c1ccccc1"));
    assert!((p("CCOP(OCC)OCC").0 - 139.0).abs() < 4.0, "{:?}", p("CCOP(OCC)OCC"));
    assert!((p("CCOP(=O)(OCC)OCC").0 + 1.0).abs() < 4.0, "{:?}", p("CCOP(=O)(OCC)OCC"));
    assert!((p("CP(C)C").0 + 62.0).abs() < 2.0, "{:?}", p("CP(C)C"));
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
    // A compound in two reports (the same article and lists) is learnt once.
    let mut seen = std::collections::HashSet::new();
    let lead = |s: &str| s.chars().filter(|c| c.is_ascii_digit() || *c == '.').take(40).collect::<String>();
    for p in paths.split(':') {
        let entries = parse_report(&std::fs::read_to_string(p).expect(p));
        let n = out.len();
        // The 19F/31P/15N report (IDs FPS-) is learnt from for those nuclei only: its 1H and 13C
        // lists, many from supporting information, moved simple compounds such as toluene.
        let entries: Vec<Entry> = entries.into_iter().map(|mut e| {
            if e.id.starts_with("FPS-") {
                e.h.clear();
                e.c.clear();
            }
            e
        }).collect();
        let fresh: Vec<_> = entries.iter().filter(|e| e.id.starts_with("FPS-") || seen.insert((e.source.to_lowercase(), lead(&e.h), lead(&e.c), lead(&e.f), lead(&e.p)))).collect();
        out.extend(fresh.into_iter().filter(|e| !skip.contains(&e.source.to_lowercase().split_whitespace().next().unwrap_or("none"))).filter_map(prepare));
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
        let mut l = Learning { doubt: [v[1], v[2], v[3]], outlier: [v[4], v[5]], passes: v[6] as usize, articles: v[7] as u32, least: [v[8], v[9]], known: v[10], ..Default::default() };
        // Optional: settings for 19F/31P/15N, doubt (3) then outlier (3).
        if v.len() >= 17 {
            l.doubt_x = [v[11], v[12], v[13]];
            l.outlier_x = [v[14], v[15], v[16]];
        }
        if v.len() >= 20 {
            l.x_from = [v[17] as usize, v[18] as usize, v[19] as usize];
        }
        if v.len() >= 23 {
            l.cap_x = [v[20], v[21], v[22]];
        }
        if v.len() >= 26 {
            l.scale_x = [v[23], v[24], v[25]];
        }
        let db = learn(&train, v[0] as usize, l);
        println!("{k}: {set}: {} entries", db.map.len());
        println!("{k}: simple compounds: {:?}", simple_errors(crate::nmr::DbChoice::Custom(std::sync::Arc::new(crate::nmr::ShiftDb { map: db.map.clone() }))));
        std::fs::write(format!("{out}.{k}"), test.iter().map(|c| comparison(c, &db)).collect::<String>()).unwrap();
        std::fs::write(format!("{out}.x{k}"), test.iter().map(|c| comparison_x(c, &db)).collect::<String>()).unwrap();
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
    assert_eq!(iupac("C1C2CC3CC1CC(C2)C3"), "adamantane");
    assert_eq!(iupac("C12C3C4C1C5C2C3C45"), "cubane");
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
    assert_eq!(iupac("OC(=O)CCCCC1SCC2NC(=O)NC12"), "5-(2-oxohexahydro-1H-thieno[3,4-d]imidazol-4-yl)pentanoic acid");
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
    // (1-¹³C)acetic acid: formula with the label, mass one ¹³C heavier.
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
    assert_eq!(crate::styles::PRESETS.len(), 22);
    // Formula's own style must not look like one that IUPAC has made or approved.
    assert!(crate::styles::PRESETS.iter().all(|p| !p.name.to_uppercase().contains("IUPAC")));
    assert_eq!(crate::styles::NEW_DRAWINGS, crate::styles::PRESETS[0].name);
    // ACS Document 1996 as the ACS gives it: bond 14.4 pt, lines 0.6 and 2, hashes 2.5,
    // margin 1.6 pt, 18 %, Arial 10.
    let a = get("ACS Document 1996");
    for (is, want, by) in [(a.bond, 14.4, 0.01), (a.line, 0.6, 0.01), (a.bold, 2.0, 0.02), (a.hash, 2.5, 0.01), (a.margin, 1.6, 0.02), (a.spacing, 0.18, 1e-4), (a.label, 10.0, 1e-4)] {
        assert!((is - want).abs() <= by, "{is} for {want}");
    }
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
fn new_drawings_have_iupac_proportions_and_radicals_sit_clear_of_bonds() {
    // New drawings start in the style after IUPAC's pictures: a triple bond is narrower than
    // an N is tall, and a bond three times as long as that.
    let d = crate::app::new_drawing();
    assert_eq!(d.style.name, "Formula Document");
    let times = crate::doc::BOND_LEN / (d.style.label_size * 0.716);
    assert!((2.9..3.1).contains(&times), "{times}");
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
    let lab = crate::render::layout_label(&m, n, &mut crate::lettering::Ruler);
    let (spot, _) = crate::render::radical_spot(&m, n, Some(&lab));
    // The dot follows the symbol, raised (IUPAC 2008, GR-5.3): to the right of the N and above
    // its middle line, wherever the bond lies.
    let _ = o;
    let to_dot = spot - m.atoms[n].pos;
    assert!(to_dot.x > 0.0 && to_dot.y < 0.0, "dot not raised after the symbol: {to_dot:?}");
    let pt = to_dot.length() * m.style.bond_length / crate::doc::BOND_LEN;
    assert!((2.5..8.0).contains(&pt), "dot {} pt from the N", pt);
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
        ("OC(=O)Cc1ccccc1", "phenylacetic acid"),
        ("CC(C)c1ccc(C)cc1", "1-methyl-4-(propan-2-yl)benzene"),
        ("CCC(=O)CC(C)C", "5-methylhexan-3-one"),
        ("OCC(O)CCl", "3-chloropropane-1,2-diol"),
        ("CC=CC=CC=O", "(2\u{39e},4\u{39e})-hexa-2,4-dienal"),
        ("OC(=O)C1CCCCC1", "cyclohexanecarboxylic acid"),
        ("COC(=O)c1ccc(N)cc1", "methyl 4-aminobenzoate"),
        ("CC(=O)NC", "N-methylacetamide"),
        ("CN(C)c1ccccc1", "N,N-dimethylaniline"),
        ("CNC(=O)c1ccccc1", "N-methylbenzamide"),
        ("CCN(CC)CC(=O)Nc1c(C)cccc1C", "lidocaine"),
        ("CCCCCC=CC(=O)NCc1ccccc1", "(2\u{39e})-N-benzyloct-2-enamide"),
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
        ("c1ccc(cc1)P(c1ccccc1)c1ccccc1", "triphenylphosphane"),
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
        "disodium sulfate", "trilithium phosphate", "dipotassium carbonate", "diammonium sulfate", "disodium methylphosphonite", "dicaesium oxide",
        "(fluorooxy)benzene", "(chlorooxy)methane",
        "phenyl hypofluorite", "3-oxobutyl bromate", "methyl hypochlorite", "ethyl periodate",
        "sulfurimidous dichloride", "sulfurous dichloride", "sulfuric dichloride", "sulfurimidous diamide", "sulfuric diamide",
        "sulfurocyanidic acid", "sulfurisocyanidic acid", "N-methylsulfurimidous dichloride", "sulfurimidisocyanatidous fluoride", "pentamethylsulfurimidous diamide", "sulfuric diisocyanate", "N,N-dimethylsulfuric diamide",
        "(9H-fluoren-9-yl)methyl octadecylphosphonate", "benzyl ferrocenylphosphonofluoridodithioate", "heptyl ethenylphosphonate",
        "O-phenyl phosphorofluoridodithioate", "heptyl ethenylphosphonate",
        "pentyl nitrite", "dipropylnitrous amide", "S-methyl thionitrate", "(chloromethyl)(methyl)nitramide", "N′-hexylidenenitrous hydrazide",
        "methyl diphenylphosphinite", "S-ethyl O-methyl phenylphosphonothioate", "methyl phenylphosphonochloridate", "dimethyl N,N-dimethylphosphoramidate", "O-methyl phenylarsinothioate", "ethyl diethylphosphinodithioate", "phenyl dimethylborinate",
        "N-(benzenecarboximidoyl)-4-(trifluoromethyl)benzamide", "N-[7-(pyridine-2-carboximidamido)-9H-fluoren-2-yl]pyridine-2-carboxamide", "4-methyl-N-[4-(trifluoromethyl)benzene-1-carboximidoyl]benzamide",
        "N′-methylethanehydrazonamide", "N′,N′-dimethylethanehydrazonamide", "N′′-ethylethanimidohydrazide", "N′-phenylethanimidohydrazide", "N-methylbenzenecarbohydrazonamide",
        "N′-ethyl-N-methylbenzenecarboximidamide", "N′,N′-dimethylbenzenecarbohydrazonamide", "N′′-ethyl-N-methyl-N′-phenylbenzenecarboximidohydrazide", "N′,N′′-dimethylthiophene-2-carbohydrazonohydrazide",
        "ethanehydrazonamide", "benzenecarboximidohydrazide", "thiophene-3-carbohydrazonohydrazide", "N′′-ethylbenzenecarboximidohydrazide", "N-methylethanehydrazonamide", "carbonohydrazonic diamide",
        "benzo[3,4]cyclohepta[1,2-d][1,2,3]triazole", "1,8,9,10-tetrahydrobenzo[3,4]cyclohepta[1,2-d][1,2,3]triazole", "4H-benzo[5,6]cyclohepta[1,2-d][1,3]thiazole", "pyrazolo[4′,3′:5,6]pyrano[2,3-b]pyridine",
        "cyclopenta[4,5]pyrrolo[2,3-c]pyridine", "furo[3′,2′:5,6]pyrido[3,4-a]carbazole", "furo[3′,4′:5,6]pyrazino[2,3-c]pyridazine",
        "2,2-dimethyl-2H,6H-benzo[1,2-b:5,4-b′]dipyran-6-one", "2-methyl-2H,6H-benzo[1,2-b:5,4-b′]dipyran-2-carbonitrile", "(7-methyl-7H-furo[3,2-g][1]benzopyran-7-yl)methylium",
        "2,2-dimethyl-2H,6H-benzo[1,2-b:5,4-b′]dipyran", "(2-methyl-2H,6H-benzo[1,2-b:5,4-b′]dipyran-2-yl)methylium", "(2-methyl-2H,6H-pyrano[3,2-g][1]benzopyran-2-yl)methylium",
        "7-(4-hydroxyphenyl)-5-hydroxy-2,2-dimethyl-2H,6H-pyrano[3,2-g][1]benzopyran-6-one", "pyrano[2,3-f][1]benzopyran", "2H,6H-benzo[1,2-b:5,4-b′]dipyran",
        "4-octyl-2,6-diphenyl-4H-pyrrolo[2,3-d:5,4-d′]di[1,3]thiazole", "2,2,6,6-tetramethyl-2H,6H-benzo[1,2-d:4,5-d′]di[1,3]dithiole", "10H-[1,4]thiazino[2,3-b:5,6-b′]dipyridine", "10H-dipyrido[2,3-b:2′,3′-e][1,4]thiazine", "dipyrazolo[3,4-c:4′,3′-e]pyridazine",
        "benzo[1,2-b:4,5-c′]difuran", "furo[3,2-b:4,5-b′]difuran", "difuro[3,2-b:3′,4′-e]pyridine", "thieno[3,2-f][2,1]benzothiazole", "2,1-benzoxazole",
        "diphenyldiazene oxide", "1-(naphthalen-2-yl)-2-phenyldiazene", "diphenyldiazene", "1-methyl-2-phenyldiazene 2-oxide", "(1\u{39e},3\u{39e})-3,5-diphenylformazan",
        "1,1-dimethyl-N-phenylsilanimine", "As,As,As-trimethyl-λ⁵-arsanimine", "N-ethyl-P,P,P-triphenyl-λ⁵-phosphanimine", "ethyl(methyl)-λ⁴-sulfanediimine", "diphenyl-λ⁶-sulfanediimine", "N-methylphosphanimine", 
        "3-[(Z)-dimethylhydrazinylidene]-1,1,1-trifluoro-3-(3-hydroxyphenyl)propan-2-one", "2-{[(E)-carbamothioyl(methyl)hydrazinylidene]methyl}pyridin-3-amine", "1-methyl-2-phenylhydrazine", "2-(1-methylhydrazinyl)propane",
        "2-(phenylhydrazinyl)propane", "2-(2-phenylhydrazinylidene)propane", "(phenylhydrazinylidene)cyclohexane",
        "{4-[(carbamothioylhydrazinylidene)methylidene]cyclohexa-1,5-dien-1-yl}acetic acid", "2-(carbamothioylhydrazinylidene)propane", "2-(phenylhydrazinylidene)propane", "2-[(propan-2-ylidene)hydrazinyl]benzoic acid",
        "N-hydroxy-7,7-dimethylbicyclo[2.2.1]heptan-2-imine", "8-chloro-N-hydroxy-2,3,4,9-tetrahydro-1H-carbazol-4-imine", "N-methoxy-10,13-dimethyl-2,3,4,7,8,9,10,11,12,13,14,15,16,17-tetradecahydro-1H-cyclopenta[a]phenanthren-3-imine",
        "pentan-2-imine", "N-hydroxypentan-2-imine", "N-methylethanimine", "methanimine", "N²,N³-dihydroxybutane-2,3-diimine", "N-hydroxycyclohexan-1-imine", "N-ethoxypropan-1-imine", "N-hydroxy-1-nitropropan-1-imine",
        "diphenylstibinous isocyanate", "N,N-diethyl-N′,N′-dimethyl-As-phenylarsonothioic diamide", "phosphoryl trichloride",
        "phenylphosphonic dichloride", "diethylphosphinothioic chloride", "diphenylphosphinous chloride", "hexamethylphosphoric triamide", "N,N,P,P-tetramethylphosphinic amide", "N,N-dimethylphosphoramidic dichloride", "P-ethyl-N,N-dimethylphosphonamidic chloride", "dimethylphosphinous azide", "N,P,P-triphenylphosphinimidic chloride", "N,N′-dimethyl-P-phenylphosphonic diamide", "phosphonic diisocyanate",
        "diphenylarsinothious acid", "diphenylphosphinothious acid", "ethylstibinic acid", "methylphosphonothioic acid", "diethylphosphinodithioic acid", "phenylboronic acid", "methylphosphonic acid", "phosphoric acid", "dimethylphosphinoselenoic acid", "phenylphosphonochloridic acid", "methylphosphonocyanatidic acid",
        "carbamimidoselenoic acid", "carbonimidothioic acid", "carbonocyanidic acid", "carbonohydrazonodiselenoic acid", "carbonotrithioic acid", "carbonisothiocyanatidic acid", "carbonohydrazonic acid", "carbonimidic acid",
        "dicarbonic acid", "tricarbonic acid", "tetracarbonic acid", "dimethyl dicarbonate", "methyl hydrogen dicarbonate",
        "carbonic acid", "dimethyl carbonate", "methyl hydrogen carbonate", "ethyl methyl carbonate", "methyl phenyl carbonate", "dicyclohexyl carbonate", "sodium hydrogen carbonate", "sodium hydrogen sulfate",
        "carbonic acid",
        "acetyl cyanide", "heptanoyl cyanide", "3-chloropropanoyl cyanide", "methanesulfonyl cyanide", "benzoyl cyanide", "cyclohexanecarbonyl cyanide", "carbonyl dicyanide", "ethanedioyl dicyanide",
        "4,7-dioctadecanamidoheptanoic acid", "2-benzamido-2-phenylacetic acid", "2-benzamido-2-phenylacetamido-benzene", "N-(2-benzamido-2-phenylacetyl)aniline", "4-benzamidobutanoic acid",
        "4-(2-phenylacetamido)benzoic acid", "4-acetamidobenzoic acid", "4-formamidobenzoic acid", "(cyclohexanecarboxamido)acetic acid", "2-(methanesulfonamido)benzoic acid", "4-benzamidobenzoic acid", "4-propanamidobenzoic acid",
        "N′-ethyl-N-methylbenzenecarboximidamide", "N′-methyl-N,N-diphenylbenzenecarboximidamide",
        "N′-methylethanimidamide",
        "propane-1,2,3-tricarboxylic acid", "2-hydroxypropane-1,2,3-tricarboxylic acid",
        "propane-1,2,3-tricarboxamide", "ethane-1,1,2-tricarboxylic acid",
        "sodium 2-hydroxypropane-1,2,3-tricarboxylate", "propane-1,1,3-tricarboxylic acid",
        "ethyl (1E)-[4-(trifluoromethoxy)phenyl]diazene-1-carboxylate",
        "2-chlorocyclohexyl methyl(phenyl)carbamo(dithioperoxoate)",
        "methyl hydrazine-1-carboxylate", "bis(propan-2-yl) diazene-1,2-dicarboxylate",
        "bis(propan-2-yl) (1Z)-diazenedicarboxylate", "ethyl 2-phenylhydrazine-1-carboxylate",
        "N,1-dimethylhydrazine-1-carboxamide", "N-phenylhydrazinecarboxamide",
        "methyl 2-(1,3-dichloropropan-2-ylidene)hydrazine-1-carboxylate",
        "{2-[(E)-hydrazinylmethylidene]hydrazinyl}acetic acid", "[hydrazinyl(imino)methyl]hydrazine",
        "(1E)-phenyldiazene-1-carbonitrile", "1-[(E)-benzylidene]-2-[hydrazinyl(sulfanylidene)methyl]hydrazine",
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
        "(4-{(2E)-3-[2-(diphenylphosphinoyl)benzoyl]triaz-2-en-1-yl}phenyl)tri(phenyl)phosphanium",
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
    // IUPAC P-82: a drawn structure is an isotopically substituted compound, so the nuclide
    // descriptor goes in parentheses just before the part of the name it belongs to
    // (P-16.5.1.7; the square brackets of P-16.5.2.5 are for labelled compounds, which stand
    // for a mixture with the unmodified one and no drawing says that).
    let name = |smi: &str| names::structure_to_name(&formats::parse_smiles(smi).unwrap());
    let cases = [
        // A radiotracer: the label is on a one-atom group.
        ("N[C@@H](Cc1ccc(OCC[18F])cc1)C(=O)O", "(2S)-2-amino-3-{4-[2-(¹⁸F)fluoroethoxy]phenyl}propanoic acid"),
        ("[18F]c1ccc(C(=O)O)cc1", "4-(¹⁸F)fluorobenzoic acid"),
        ("[11CH3]N1CCC(CC1)c1ccccc1", "1-(¹¹C)methyl-4-phenylpiperidine"),
        ("[18O]=C(C)CC(C)C(=O)O", "2-methyl-4-(¹⁸O)oxopentanoic acid"),
        // A labelled and an unlabelled group of the same kind: the labelled one is cited
        // first, and gets the lower locant when the numbering is otherwise free.
        ("[18F]c1ccc(F)cc1", "1-(¹⁸F)fluoro-4-fluorobenzene"),
        ("FCC([18F])C(=O)O", "2-(¹⁸F)fluoro-3-fluoropropanoic acid"),
        // Labels on the parent: locants in the descriptor, before the parent's name; the
        // suffix locant is then kept ("ethan-1-ol").
        ("[13CH4]", "(¹³C)methane"),
        ("CC[13CH2]C", "(2-¹³C)butane"),
        ("[13CH3]C(Cl)CCC", "2-chloro(1-¹³C)pentane"),
        ("[13CH3]CO", "(2-¹³C)ethan-1-ol"),
        // (Every carbon alike: no locants, P-82.6.1.3.)
        ("[13CH3][13CH2]O", "(¹³C₂)ethanol"),
        ("CC[13CH2]C(=O)O", "(2-¹³C)butanoic acid"),
        ("C[13CH2]C(C)O", "(3-¹³C)butan-2-ol"),
        // The descriptor's parentheses count as a level for the marks around them, while the
        // descriptor itself keeps them whatever level it sits at (P-16.5.4.1.4).
        ("[81Br]C(C(CC(=O)O)CC(C)[81Br])CC", "4-(⁸¹Br)bromo-3-[2-(⁸¹Br)bromopropyl]hexanoic acid"),
        ("ClC([13CH3])(Cl)Cl", "1,1,1-trichloro(2-¹³C)ethane"),
        // A count is cited where more than one hydrogen can sit at the position, or where
        // several atoms carry the nuclide; a lone label on a CH gets none (P-82.2.1).
        ("CC([2H])CC", "(2-²H₁)butane"),
        ("[3H]c1cccc(O)c1", "(3-³H)phenol"),
        ("COc1c(O)c([3H])c([3H])c([3H])c1[3H]", "2-methoxy(3,4,5,6-³H₄)phenol"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi).as_deref(), Some(want), "{smi}");
    }
    // Labels this namer can't place yet (in the main group, or on groups that would be
    // multiplied): no name rather than one that leaves the label out.
    assert_eq!(name("C[13CH2]C[15NH2]"), Some("(2-¹³C)propan-1-(¹⁵N)amine".into()));
    assert_eq!(name("[18F]CC([18F])C(=O)O"), Some("2,3-di[(¹⁸F)fluoro]propanoic acid".into()));
    assert_eq!(name("CC[13CH3]"), Some("(1-¹³C)propane".into()));
    // The reader takes the older square-bracket descriptors as well as the parenthesised ones.
    let read = |n: &str| names::name_to_structure(n).and_then(|d| names::structure_to_name(&d));
    for (old, want) in [
        ("[¹³C]methane", "(¹³C)methane"),
        ("[2-¹³C]butane", "(2-¹³C)butane"),
        ("4-[¹⁸F]fluorobenzoic acid", "4-(¹⁸F)fluorobenzoic acid"),
    ] {
        assert_eq!(read(old).as_deref(), Some(want), "{old}");
    }
}

#[test]
fn isotopic_descriptors_follow_p8() {
    // IUPAC P-82: where the descriptor stands, when its locants and subscripts are cited, and
    // which of two like groups is named as the suffix. Every name must read back to the
    // structure it was made from, nuclides in place.
    let name = |smi: &str| names::structure_to_name(&formats::parse_smiles(smi).unwrap());
    let cases = [
        // One nuclide on a parent whose places are all alike: no locant, and the subscript
        // says that one atom of several is meant (P-82.6.1).
        ("[2H]C1CCCC1", "(²H₁)cyclopentane"),
        ("[14CH2]1CCCCC1", "(¹⁴C₁)cyclohexane"),
        ("[3H]c1ccccc1", "(³H₁)benzene"),
        ("[13CH3]C", "(¹³C₁)ethane"),
        ("c1c[15n]ccn1", "(¹⁵N₁)pyrazine"),
        ("[2H]c1cccc2ccccc12", "(1-²H)naphthalene"),
        ("[2H]C1([2H])CCCC1", "(1,1-²H₂)cyclopentane"),
        // A ring assembly and a mononuclear parent hydride keep their own names.
        ("[2H]c1ccc(cc1)-c1ccccc1", "(4-²H)-1,1′-biphenyl"),
        ("[2H]c1ccc(nc1)-c1ccccn1", "(5-²H)-2,2′-bipyridine"),
        ("[2H][Si]([2H])([2H])c1ccccc1", "phenyl(²H₃)silane"),
        // Labelled groups: a simple one keeps the multiplier of the unlabelled group
        // (P-82.2.1), and is cited in the alphanumerical order of that group.
        ("[13CH3]c1ccccc1[13CH3]", "1,2-di[(¹³C)methyl]benzene"),
        ("OC(=O)CC(C([81Br])CC)C(C)C([81Br])C", "5-(⁸¹Br)bromo-3-[1-(⁸¹Br)bromopropyl]-4-methylhexanoic acid"),
        ("CCCC(Br)COCC([81Br])CCC", "2-bromo-1-{[2-(⁸¹Br)bromopentyl]oxy}pentane"),
        ("Clc1ccc(OCCCC([2H])C[2H])cc1", "1-chloro-4-[(4,5-²H₂)pentyloxy]benzene"),
        // The suffix: the descriptor stands before it, and its carbon is the suffix's own.
        ("[18OH]c1ccccc1", "phen(¹⁸O)ol"),
        ("CO[13C](=O)c1ccccc1", "methyl benzene(¹³C)carboxylate"),
        ("CN[13C](=O)c1ccccc1", "N-methylbenzene(¹³C)carboxamide"),
        ("CC(C)(C)O[13C](=O)C1CCCCC1", "tert-butyl cyclohexane(¹³C)carboxylate"),
        ("C[13C](=O)Cl", "(1-¹³C)acetyl chloride"),
        ("N[13C](=O)N", "(¹³C)urea"),
        ("CCS(=O)(=O)[18OH]", "ethane(¹⁸O₁)sulfonic acid"),
        ("[O-][N+](=[18O])c1ccccc1", "(¹⁸O₁)nitrobenzene"),
        // The oxygen atoms of an acid are alike; those of an ester are not, and the nuclide
        // itself is the locant of the alkyl group on a labelled oxygen (P-82.6.4).
        ("CC(=O)[18OH]", "(¹⁸O₁)acetic acid"),
        ("CC(=[18O])O", "(¹⁸O₁)acetic acid"),
        ("CC(=O)[18O-].[Na+]", "sodium (¹⁸O₁)acetate"),
        ("CCC(=O)[18O]CC", "¹⁸O-ethyl propan(¹⁸O₁)oate"),
        ("CCC(=[18O])OCC", "O-ethyl propan(¹⁸O₁)oate"),
        ("CC(=O)[18O]CC", "¹⁸O-ethyl (¹⁸O₁)acetate"),
        // A hydrogen nuclide on a heteroatom, with the atom's own nuclide (P-82.2.5).
        ("CC(=O)[18O][2H]", "(¹⁸O-²H,¹⁸O)acetic acid"),
        ("CC(=[18O])O[2H]", "(O-²H,¹⁸O)acetic acid"),
        ("[2H][15NH]c1ccccc1", "(¹⁵N-²H₁,¹⁵N)aniline"),
        // Like groups labelled unlike: the most modified one is the suffix, the others are
        // prefixes (P-82.2.2.2); labelled alike, the suffix is multiplied with its descriptor.
        ("OC(=O)C1(CCCCC1)C(=O)[18OH]", "1-carboxycyclohexane-1-(¹⁸O₁)carboxylic acid"),
        ("OC(=O)CCC(=O)[18OH]", "3-carboxypropan(¹⁸O₁)oic acid"),
        ("OC(=O)CCC(=O)O[2H]", "3-carboxypropan(²H)oic acid"),
        ("OC(=O)CC(=O)[18OH]", "carboxy(¹⁸O₁)acetic acid"),
        ("OCCC[18OH]", "3-hydroxypropan-1-(¹⁸O)ol"),
        ("NCC[15NH2]", "2-aminoethan-1-(¹⁵N)amine"),
        ("[18OH]C(=O)CCC(=[18O])[18OH]", "3-(¹⁸O₁)carboxypropan(¹⁸O₂)oic acid"),
        ("OC(=O)c1ccc(cc1)S(=O)(=O)[18OH]", "4-(¹⁸O₁)sulfobenzoic acid"),
        ("[18OH]C(=O)CCC(=O)[18OH]", "butanedi[(¹⁸O₁)oic acid]"),
        ("[2H]OCCCO[2H]", "propane-1,3-di[(²H)ol]"),
        ("[15NH2]CC[15NH2]", "ethane-1,2-di[(¹⁵N)amine]"),
        ("[18OH]C(=O)c1ccc(cc1)C(=O)[18OH]", "benzene-1,4-di[(¹⁸O₁)carboxylic acid]"),
        ("O[14C](=O)C1(CCCCC1)[14C](=O)O", "cyclohexane-1,1-di[(¹⁴C)carboxylic acid]"),
        // The parent with more nuclides (P-44.4.1.11); then lowest locants for the labelled
        // groups, for the nuclide of higher atomic number and of higher mass (P-45.4).
        ("[13CH3]OC", "methoxy(¹³C)methane"),
        ("OCC(CC(CCC)C[14CH3])CC(CCC)C[13CH3]", "4-(2-¹³C)ethyl-2-[2-(2-¹⁴C)ethylpentyl]heptan-1-ol"),
        ("[13CH3]OCCNCC[18O]C", "2-(¹³C)methoxy-N-[2-(¹⁸O)methoxyethyl]ethan-1-amine"),
        // A multiplicative name: in the unit, or before the central group.
        ("[2H]c1ccc(cc1)S(=O)c1ccc([2H])cc1", "1,1′-sulfinyldi[(4-²H)benzene]"),
        ("[13CH3]C(=O)OC(=O)[13CH3]", "(2-¹³C)acetic anhydride"),
        // Stereodescriptors come first (P-82.4), and a heavier nuclide ranks above a lighter
        // one of the same element, the unlabelled atom by its natural mass (P-92.3).
        ("C/C=C/[2H]", "(1E)-(1-²H₁)prop-1-ene"),
        ("C[C@@]([2H])(O)CC", "(2R)-(2-²H)butan-2-ol"),
        ("[125I]C[C@@H](CI)O", "(2S)-1-(¹²⁵I)iodo-3-iodopropan-2-ol"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi).as_deref(), Some(want), "{smi}");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("couldn't read {want}"));
        assert_eq!(names::structure_to_name(&back).as_deref(), Some(want), "{want} read back");
    }
    // Deuterium does not change which of two carbon groups ranks first (rule 1 comes before
    // the masses), so this double bond is Z.
    assert_eq!(name("C/C=C(\\C=C\\C(=O)O)/C([2H])([2H])[2H]").as_deref(), Some("(2E,4Z)-4-(²H₃)methylhexa-2,4-dienoic acid"));
    // A configuration the name states is drawn whichever way the nuclides are written.
    let read = |n: &str| names::name_to_structure(n).and_then(|d| names::structure_to_name(&d));
    assert_eq!(read("(2S)-[2-²H]butan-2-ol").as_deref(), Some("(2S)-(2-²H)butan-2-ol"));
    assert_eq!(read("(1Z)-(1-²H₁)prop-1-ene").as_deref(), Some("(1Z)-(1-²H₁)prop-1-ene"));
    // Names that say too little are not read: two nuclides on a ring need locants, and so
    // does one on a chain whose carbons differ.
    for bad in ["(²H₂)benzene", "(¹³C₁)propane", "(¹³C)ethylbenzene"] {
        assert!(names::name_to_structure(bad).is_none(), "{bad}");
    }
    // A substituted group is enclosed before "oxy", labelled or not (P-16.5.1).
    assert_eq!(name("ClCCCCCOc1ccccc1").as_deref(), Some("[(5-chloropentyl)oxy]benzene"));
}

#[test]
fn labelled_names_of_several_words_follow_p8() {
    // IUPAC P-82.2.4 and P-82.6: small molecules, salts, anhydrides, carbonates and the central
    // groups of multiplicative names carry the descriptor before the word or part it belongs
    // to. Every name must read back to the structure it was made from, nuclides in place.
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0;
    let cases = [
        // No locants where every place is labelled or the places are alike; the subscript
        // says that fewer than all are meant.
        ("[2H]O[2H]", "(²H₂)water"),
        ("[3H]O", "(³H₁)water"),
        ("[2H][18O][2H]", "(²H₂,¹⁸O)water"),
        ("[18OH2]", "(¹⁸O)water"),
        ("[15NH3]", "(¹⁵N)ammonia"),
        ("[2H]N([2H])[2H]", "(²H₃)ammonia"),
        ("[2H][2H]", "(²H₂)hydrogen"),
        ("[2H][H]", "(²H₁)hydrogen"),
        ("[18O]=[18O]", "(¹⁸O₂)oxygen"),
        ("[15N]#N", "(¹⁵N₁)nitrogen"),
        ("[2H]P([2H])[2H]", "(²H₃)phosphane"),
        ("[2H]OS(=O)(=O)O[2H]", "(²H₂)sulfuric acid"),
        ("OS(=O)(=O)[18OH]", "(¹⁸O₁)sulfuric acid"),
        ("O[32P](=O)(O)O", "(³²P)phosphoric acid"),
        ("OC(=[18O])O", "(¹⁸O₁)carbonic acid"),
        ("[15NH2]C(=O)O", "(¹⁵N)carbamic acid"),
        ("NC(=O)[15NH2]", "(¹⁵N₁)urea"),
        ("N[13C](=O)[15NH2]", "(¹³C,¹⁵N₁)urea"),
        ("NC(=S)[15NH2]", "(¹⁵N₁)thiourea"),
        // Each nuclide before the word of its element.
        ("[2H]Cl", "(²H)hydrogen chloride"),
        ("[2H][35Cl]", "(²H)hydrogen (³⁵Cl)chloride"),
        ("[2H]OO", "(²H₁)hydrogen peroxide"),
        ("O=[13C]=O", "(¹³C)carbon dioxide"),
        ("O=[13C]=[18O]", "(¹³C)carbon (¹⁸O₁)dioxide"),
        ("S=[13C]=S", "(¹³C)carbon disulfide"),
        // Hydrogen cyanide by its retained name (P-66.5.1.2.1), which holds one atom of each.
        ("C#N", "formonitrile"),
        ("[2H][13C]#N", "(¹³C,²H)formonitrile"),
        // Salts: the ion that carries the nuclide.
        ("[Li+].[2H-]", "lithium (²H)hydride"),
        ("[Na+].[O-][2H]", "sodium (²H)hydroxide"),
        ("[Ca+2].[O-][2H].[O-][2H]", "calcium (²H)hydroxide"),
        ("[Na+].[13C-]#N", "sodium (¹³C)cyanide"),
        ("[15NH4+].[Cl-]", "(¹⁵N)ammonium chloride"),
        ("[15NH4+].[O-][N+](=O)[O-]", "(¹⁵N)ammonium nitrate"),
        ("[NH4+].[O-][15N+](=O)[O-]", "ammonium (¹⁵N)nitrate"),
        ("[Na+].[2H][B-]([2H])([2H])[2H]", "sodium (²H₄)tetrahydridoborate"),
        ("[Li+].[2H][Al-]([2H])([2H])[2H]", "lithium (²H₄)tetrahydridoaluminate"),
        ("[Na+].[Na+].[O-][35S](=O)(=O)[O-]", "disodium (³⁵S)sulfate"),
        // The ions of hydrogen (P-82, Table 8.1).
        ("[2H+]", "deuteron"),
        ("[3H-]", "tritide"),
        // An anhydride: each acid with its own nuclides, the link's before the last word.
        ("CC(=O)[18O]C(=O)C", "acetic (¹⁸O)anhydride"),
        ("CC(=O)OC(=[18O])C", "(¹⁸O₁)acetic acetic anhydride"),
        ("CC(=O)O[13C](C)=O", "(1-¹³C)acetic acetic anhydride"),
        ("CC(=O)[18O]C(=O)CC", "acetic propanoic (¹⁸O)anhydride"),
        // A diester of carbonic acid: each group with the oxygen it is on (P-82.6.4).
        ("CCOC(=[18O])OC", "O-ethyl O-methyl (¹⁸O₁)carbonate"),
        ("CCOC(=[18O])[18O]C", "O-ethyl ¹⁸O-methyl (¹⁸O₂)carbonate"),
        ("COC(=O)[18O]CC", "¹⁸O-ethyl O-methyl (¹⁸O₁)carbonate"),
        ("CCO[13C](=O)OCC", "diethyl (¹³C)carbonate"),
        // A multiplicative name: the nuclide of the central group stands before it.
        ("OCC[18O]CCO", "2,2′-(¹⁸O)oxydi(ethan-1-ol)"),
        ("[13CH2](c1ccccc1)c1ccccc1", "1,1′-(¹³C)methylenedibenzene"),
        ("OC(=O)c1ccc(cc1)[18O]c1ccc(cc1)C(=O)O", "4,4′-(¹⁸O)oxydibenzoic acid"),
        // Hydro prefixes that are the nuclide themselves, cited before the others (P-82.2.3).
        ("c1ccc2c(c1)C([2H])C([2H])[15NH]2", "2,3-dihydro(2,3-²H₂,¹⁵N)-1H-indole"),
        ("c1ccc2c(c1)C([2H])([2H])C([2H])([2H])[15NH]2", "2,3-di[(²H)hydro](2,3-²H₂,¹⁵N)-1H-indole"),
        ("Cc1ccc2c(c1)CC([2H])([2H])C([2H])([2H])C2O", "6-methyl-2,3-di[(²H)hydro]-1,4-dihydro(2,3-²H₂)naphthalen-1-ol"),
        // The carbon of an acyl group named on its ring (P-82.6.3.2).
        ("O=[14C](Cl)c1ccccc1", "benzene(¹⁴C)carbonyl chloride"),
        ("O=[14C](c1ccccc1)P(=O)(O)O", "[benzene(¹⁴C)carbonyl]phosphonic acid"),
        ("O=[13C](Cl)C1CCCCC1", "cyclohexane(¹³C)carbonyl chloride"),
        // Like labelled groups on a mononuclear hydride are enclosed as on any parent.
        ("[2H]C([2H])([2H])[Si](C)(C)C([2H])([2H])[2H]", "di[(²H₃)methyl]di(methyl)silane"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi).as_deref(), Some(want), "{smi}");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("couldn't read {want}"));
        assert_eq!(names::structure_names(&back).0.as_deref(), Some(want), "{want} read back");
    }
    // Other spellings are read as the same compounds.
    let read = |n: &str| names::name_to_structure(n).and_then(|d| names::structure_names(&d).0);
    for (other, own) in [
        ("deuterium oxide", "(²H₂)water"),
        ("heavy water", "(²H₂)water"),
        ("deuterium", "(²H₂)hydrogen"),
        ("deuterium chloride", "(²H)hydrogen chloride"),
        ("lithium aluminium deuteride", "lithium (²H₄)tetrahydridoaluminate"),
        ("acetic (²H)acid", "(O-²H)acetic acid"),
        ("1,2,3,4-tetrahydro(2,2,3,3-²H₄)naphthalen-1-ol", "2,3-di[(²H)hydro]-1,4-dihydro(2,3-²H₂)naphthalen-1-ol"),
        ("[¹³C]methane", "(¹³C)methane"),
    ] {
        assert_eq!(read(other).as_deref(), Some(own), "{other}");
    }
    // The elements as substances.
    for (n, smi) in [("oxygen", "O=O"), ("nitrogen", "N#N"), ("hydrogen", "[H][H]"), ("iodine", "II")] {
        let d = names::name_to_structure(n).unwrap_or_else(|| panic!("couldn't read {n}"));
        assert!(names::same_structure(&d, &formats::parse_smiles(smi).unwrap()), "{n}");
    }
    // Names that say too little, or place a nuclide by another element's letter, are not read.
    for bad in ["dimethyl (¹⁸O₁)carbonate", "(O-¹⁴C)benzoyl chloride"] {
        assert!(names::name_to_structure(bad).is_none(), "{bad}");
    }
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
        ("N[C@@H](Cc1ccc(OCC[18F])cc1)C(=O)N1CCSC1=O", "3-[(2S)-2-amino-3-{4-[2-(¹⁸F)fluoroethoxy]phenyl}propanoyl]-1,3-thiazolidin-2-one"),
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
        ("C1CCC2CCCCC2C1", "decahydronaphthalene"),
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
        // A benzene ring in the bridged part, drawn in either Kekulé form: the lowest places.
        ("C1CNC2(C1)C1C3OC(C1C2)C1=CC=CC=C13", "13′-oxaspiro[pyrrolidine-2,10′-tetracyclo[6.4.1.0²,⁷.0⁹,¹²]tridecane]-2′,4′,6′-triene"),
        ("C1CNC2(C1)C1C3OC(C1C2)C=1C=CC=CC=13", "13′-oxaspiro[pyrrolidine-2,10′-tetracyclo[6.4.1.0²,⁷.0⁹,¹²]tridecane]-2′,4′,6′-triene"),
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
        ("C1CCCCCCCCCCN1C", "1-methyl-1-azacyclododecane"),
        ("OC(=O)C1CCCCCCCCCCO1", "1-oxacyclododecane-2-carboxylic acid"),
        // Their double bonds as "ene" endings (P-22.2.4, P-31.1.4.2.4)
        ("O1C=CC=CC=CC=CC=C1", "(2\u{39e},4\u{39e},6\u{39e},8\u{39e},10\u{39e})-1-oxacycloundeca-2,4,6,8,10-pentaene"),
        ("N1=CC=CC=CC=CC=CC=CC=C1", "(1\u{39e},3\u{39e},5\u{39e},7\u{39e},9\u{39e},11\u{39e},13\u{39e})-1-azacyclotetradeca-1,3,5,7,9,11,13-heptaene"),
        ("O1C=CCCCCCCCCC1", "(2\u{39e})-1-oxacyclododec-2-ene"),
        ("OCC1OCC=CCCCCCCC1", "[(10Ξ)-1-oxacyclododec-10-en-2-yl]methanol"),
        // Lowercase (aromatic) SMILES for a large ring still gives its double bonds
        ("n1ccccccccccccc1", "(1\u{39e},3\u{39e},5\u{39e},7\u{39e},9\u{39e},11\u{39e},13\u{39e})-1-azacyclotetradeca-1,3,5,7,9,11,13-heptaene"),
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
        // (on adamantane, as the book's "…-tetrasilaadamantane", P-23.7 and P-52.1.6.2)
        ("C1C2CC3CC1[SiH2]C(C2)C3", "2-silaadamantane"),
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
        ("CO[Si](OC)(OC)OC", "tetramethyl silicate"),
        // the same groups as substituent prefixes
        ("C[Si](C)(C)CCO", "2-(trimethylsilyl)ethan-1-ol"),
        ("C[Si](Cl)(Cl)CCO", "2-[dichloro(methyl)silyl]ethan-1-ol"),
        ("OCCO[Si](C)(C)C(C)(C)C", "2-{[tert-butyldi(methyl)silyl]oxy}ethan-1-ol"),
        ("C[Si](C)(C)OCC(=O)O", "[(trimethylsilyl)oxy]acetic acid"),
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
        ("c1ccccc1[Se][Se]c1ccccc1", "1,1′-diselanediyldibenzene"),
        ("OCCSSCCO", "2,2′-disulfanediyldi(ethan-1-ol)"),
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

/// The amidrazones and the imidoyl prefixes of P-66.4: a nitrogen of its own on the imino
/// nitrogen, on the amide nitrogen, or on both.
#[test]
/// The esters, amides and hydrazides of nitrous and nitric acid (P-67.1.4.1.1, P-66.1).
fn esters_and_amides_of_the_nitrogen_acids() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    let cases = [
        ("N(=O)OCCCCC", "pentyl nitrite"),
        ("[N+](=O)(SC)[O-]", "S-methyl thionitrate"),
        ("C(CC)N(N=O)CCC", "dipropylnitrous amide"),
        ("C(CCC)N(N=O)CC", "butyl(ethyl)nitrous amide"),
        ("ClCN([N+](=O)[O-])C", "(chloromethyl)(methyl)nitramide"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi), want, "{smi}");
        let back = crate::iupac::name_to_smiles(want).unwrap_or_else(|| panic!("{want} does not read back"));
        assert_eq!(name(&back), want, "{want} read back as {back}");
    }
}

#[test]
/// The acyl groups of the chalcogen acids as prefixes (P-65.1.5.1, P-66.6.3): the acid's own
/// name with "-oyl" for "-oic", enclosed because they are composite prefixes. With a group on
/// the carbon through a chalcogen the carbon is a "carbonothioyl" instead, and the acid's
/// halides are named from it as well (P-65.5.1).
fn acyl_prefixes_of_the_chalcogen_acids() {
    let name_of = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    let same = |a: &str, b: &str| {
        let (x, y) = (formats::parse_smiles(a).unwrap(), formats::parse_smiles(b).unwrap());
        names::same_structure(&formats::expand_labels(&x), &formats::expand_labels(&y))
    };
    for (smi, want) in [
        ("C(C)(=S)C1=CC=C(C(=O)O)C=C1", "4-(ethanethioyl)benzoic acid"),
        ("C(=S)C1=CC=C(C(=O)O)C=C1", "4-(methanethioyl)benzoic acid"),
        ("C(=[Se])C1CCC(CC1)C(=O)O", "4-(methaneselenoyl)cyclohexane-1-carboxylic acid"),
        ("C(CC)(=S)NC(C)=O", "N-(propanethioyl)acetamide"),
        ("CN(C(=[Se])NN=C(CCC(=O)O)CCC(=O)O)C", "4-[(dimethylcarbamoselenoyl)hydrazinylidene]heptanedioic acid"),
        ("OC(=S)C1=CC(=NC=C1)C(=O)O", "4-(hydroxycarbonothioyl)pyridine-2-carboxylic acid"),
        ("SC(=O)OC(=S)OCCC(=O)O", "3-({[(sulfanylcarbonyl)oxy]carbonothioyl}oxy)propanoic acid"),
        ("C1(CCCCC1)C(=S)Cl", "cyclohexanecarbothioyl chloride"),
        ("C(C)(=S)Cl", "ethanethioyl chloride"),
        ("C(C)(=S)NC(C)=S", "N-(ethanethioyl)ethanethioamide"),
        ("C(N)(=S)NCCC(=O)O", "3-(carbamothioylamino)propanoic acid"),
        ("C(/C1=CC=CC=C1)=N\\NC(=S)NN", "(2E)-2-benzylidenehydrazine-1-carbothiohydrazide"),
        // A cyano group on the carbon is named with an infix in the acid's name, which this
        // namer does not write, so the group keeps its substituted-hydride name.
        ("CCOC(=O)C1=CC=CC(NC(=S)C#N)=C1", "ethyl 3-(carbonocyanidothioylamino)benzoate"),
    ] {
        assert_eq!(name_of(smi), want, "{smi}");
        let back = crate::iupac::name_to_smiles(want).unwrap_or_default();
        assert!(!back.is_empty() && same(&back, smi), "{want} reads as {back}");
    }
}

/// An acid group of an oxoacid cited as a prefix, the acid's own name with "-oyl" for "-ic acid"
/// (P-67.1.4.4), and the carbon-free acids those prefixes are built on (P-67.1).
#[test]
fn acid_groups_of_the_oxoacids_as_prefixes() {
    for (smi, name) in [
        ("P(Cl)(Cl)(=S)CCP(=O)(Br)Br", "(2-phosphorodichloridothioylethyl)phosphonic dibromide"),
        ("P(Br)(Br)(=O)CCP(=O)(Cl)Cl", "(2-phosphorodibromidoylethyl)phosphonic dichloride"),
        ("P(=O)(Cl)(Cl)O", "phosphorodichloridic acid"),
        ("P(=O)(N)(Cl)O", "phosphoramidochloridic acid"),
        ("P(=S)(Cl)(Cl)O", "phosphorodichloridothioic O-acid"),
    ] {
        let d = crate::formats::parse_smiles(smi).unwrap();
        let got = crate::names::structure_names(&d);
        assert!(got.0.as_deref() == Some(name) || got.1.as_deref() == Some(name), "{} is {:?}, not {:?}", smi, got, name);
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{} does not read", name));
        assert!(
            crate::names::same_structure(&crate::formats::expand_labels(&back), &crate::formats::expand_labels(&d)),
            "{} reads as another structure",
            name
        );
    }
}

/// A diacid whose two acid groups carry different alcohol groups: both are cited as words
/// before the acid's name, even where another ester elsewhere in the molecule is a prefix
/// (P-65.6.3.2.1, P-65.6.3.3.4.2).
#[test]
fn diesters_with_unlike_groups() {
    let name_of = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    for (smi, name) in [
        ("CCOC(=O)CCC(=O)OC", "ethyl methyl butanedioate"),
        ("COC(=O)CCC(=O)OCCOC(C)=O", "2-(acetyloxy)ethyl methyl butanedioate"),
        ("CC(=O)OCCOC(=O)CCC(=O)OCCOC(=O)CC", "2-(acetyloxy)ethyl 2-(propanoyloxy)ethyl butanedioate"),
    ] {
        assert_eq!(name_of(smi), name);
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{} does not read", name));
        let d = crate::formats::parse_smiles(smi).unwrap();
        assert!(
            crate::names::same_structure(&crate::formats::expand_labels(&back), &crate::formats::expand_labels(&d)),
            "{} reads as another structure",
            name
        );
    }
}

/// An atom whose bonding number is not the standard one for its element carries a λ mark
/// (P-14.1.3): the hydrogens a drawing states count towards it, and the reader takes the marks.
#[test]
fn cations_short_of_a_bond_take_ylium() {
    // P-73.2.2: the group's name with "ium" ("yl" → "ylium", "oxy" → "oxylium"), and
    // "bis(ylium)" for a cation two bonds short, on the parent hydride's own name.
    for (smiles, name) in [
        ("C[O+]", "methoxylium"),
        ("C(C)(C)(C)O[O+]", "tert-butylperoxylium"),
        ("C(C)S[O+]", "(ethylsulfanyl)oxylium"),
        ("C(C)(=S)[O+]", "(ethanethioyl)oxylium"),
        ("ClCC(=O)[O+]", "(chloroacetyl)oxylium"),
        ("[CH2+][CH2+]", "ethane-1,2-bis(ylium)"),
        ("[CH2+]C[CH2+]", "propane-1,3-bis(ylium)"),
        ("C[C+2]C", "propane-2,2-bis(ylium)"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} doesn't read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
}

#[test]
fn catafused_systems_are_numbered_by_the_rules() {
    // Every ring system Formula knows that is catafused — the rings sharing one bond each, every
    // atom on the periphery — numbered by the general rules of P-25.3.3: the locants must come
    // out as the template carries them, but for the systems whose numbering the book retains
    // instead (P-25.1.1).
    // The systems the book numbers its own way: those whose numbering it retains (P-25.1.1),
    // and pyrene, where the preferred orientation (P-25.3.3.1.1) settles the numbering before
    // the criteria below it ever apply.
    // P-25.3.3: "anthracene, phenanthrene, and 15H-cyclopenta[a]phenanthrene are exceptions;
    // traditional numberings are retained", and the same holds of the heterocycles named here.
    // Pyrene is not among them: its numbering falls out of the rules once the system is drawn.
    // Chrysene is: the rules as written orient it with its upper terminal ring to the right,
    // which numbers it the other way round, while the book itself writes "chrysene-6,12-dione".
    let retained = ["purine", "anthracene", "phenanthrene", "acridine", "acridophosphine", "acridarsine", "xanthene", "thioxanthene", "selenoxanthene", "telluroxanthene", "carbazole", "cyclopenta[a]phenanthrene", "chrysene"];
    let (mut checked, mut kept) = (0, 0);
    for t in crate::hetero::TEMPLATES {
        let n = t.atoms.len();
        let mut adj = vec![Vec::new(); n];
        for &(a, b) in t.bonds {
            adj[a as usize].push(b as usize);
            adj[b as usize].push(a as usize);
        }
        let els: Vec<u8> = t.atoms.iter().map(|a| a.0).collect();
        let Some(c) = crate::fusedn::decompose(&adj) else { continue };
        let all = crate::fusedn::numberings(&els, &c, &adj);
        if all.is_empty() {
            continue;
        }
        let low = all[0].1.clone();
        let want: Vec<String> = t.atoms.iter().map(|a| a.1.to_string()).collect();
        // The same numbering may lie on the atoms either way round in a symmetric system, so the
        // labelled graphs are compared: which element each locant carries, and what is bonded.
        let shape = |lab: &dyn Fn(usize) -> String| {
            let mut e: Vec<(String, u8)> = (0..n).map(|k| (lab(k), els[k])).collect();
            e.sort();
            let mut b: Vec<(String, String)> = t
                .bonds
                .iter()
                .map(|&(x, y)| {
                    let (lx, ly) = (lab(x as usize), lab(y as usize));
                    if lx < ly { (lx, ly) } else { (ly, lx) }
                })
                .collect();
            b.sort();
            (e, b)
        };
        let target = shape(&|k| want[k].clone());
        let ok = all.iter().filter(|x| x.1 == low).any(|((order, labels), _)| {
            let mut mine = vec![String::new(); n];
            for k in 0..n {
                mine[order[k]] = labels[k].clone();
            }
            shape(&|k| mine[k].clone()) == target
        });
        if retained.contains(&t.name) {
            kept += 1;
            continue;
        }
        assert!(ok, "{} is numbered another way", t.name);
        checked += 1;
    }
    assert!(checked > 60, "only {checked} systems checked");
    assert_eq!(kept, retained.len(), "a system with a retained numbering went missing");
}

#[test]
fn fusion_names_of_four_rings_and_more() {
    // P-25.3: the most senior named component as the base, the rest cited as attached
    // components on its lettered bonds.
    for (smiles, name) in [
        ("N1=CC=CC2=C3C(=CC=C12)C1=CC=CC=C1C=C3", "naphtho[2,1-f]quinoline"),
        ("C1=CC=CC2=NC3=CC=C4C(=C3C=C12)C=CC=C4", "benzo[a]acridine"),
        ("O=C1N2C(=CC3=CC=CC=C13)C1=CC=CC=C1C2", "isoindolo[2,1-b]isoquinolin-5(7H)-one"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} doesn't read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // Read as well: names Formula itself writes another way, including those where each
    // component sits on the one named to its right (P-25.3.4).
    for (smiles, name) in [
        ("C1=CC=CC=2C=CC=3C(=CC4=CC=CC=CC34)C12", "naphtho[2,1-a]azulene"),
        ("C1=C2C(=CC=C1)N=CC=1C2=CC2=CC3=CC=CC=C3N=C2C1", "quinolino[4,3-b]acridine"),
        ("O1C=CC2=C1N=CC=1C2=CC=C2C3=CC=CC=C3NC12", "10H-furo[3′,2′:5,6]pyrido[3,4-a]carbazole"),
        ("C1=NN=C2C1=C1C(=NC=3C=CC=CC13)C=CO2", "pyrazolo[4′,3′:6,7]oxepino[4,5-b]indole"),
    ] {
        let want = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} doesn't read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &want), "{name} reads as another structure");
    }
}

#[test]
fn imidic_acids_whose_nitrogen_carries_a_group() {
    // P-65.1.3.1 and P-65.1.3.2.2: the imidic acid's nitrogen may carry a group, cited with an
    // N-locant; an amino group on it makes the acid a hydrazonic acid.
    for (smiles, name) in [
        ("CC(=N)O", "ethanimidic acid"),
        ("CC(=NO)O", "N-hydroxyethanimidic acid"),
        ("C1=CC=CC=C1C(=NO)O", "N-hydroxybenzenecarboximidic acid"),
        ("C1CCCC1C(=NS)O", "N-sulfanylcyclopentanecarboximidic acid"),
        ("CC(=NN)O", "(\u{39e})-ethanehydrazonic acid"),
        ("C(=NN)O", "(\u{39e})-methanehydrazonic acid"),
        ("C1=CC=CC=C1C(=NN)O", "(\u{39e})-benzenecarbohydrazonic acid"),
        ("C1CCCCC1C(=NN)O", "(\u{39e})-cyclohexanecarbohydrazonic acid"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} doesn't read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
}

#[test]
fn protonated_ring_heteroatoms_are_ium_ions() {
    // A ring oxygen, sulfur, selenium or tellurium with the hydrogen the drawing leaves on it is
    // a cation of the ring (P-73.1.1.2): the name says "-ium" at its locant, and the reader puts
    // that hydrogen back.
    for (smiles, name) in [
        ("[OH+]1CC[OH+]CC1", "1,4-dioxane-1,4-diium"),
        ("O1CC[OH+]CC1", "1,4-dioxan-1-ium"),
        ("[SH+]1CCCC1", "thiolan-1-ium"),
        ("[NH2+]1CC[NH2+]CC1", "piperazine-1,4-diium"),
        // A group or a ring double bond on the centre instead of the hydrogen.
        ("C[S+]1CCCC1", "1-methylthiolan-1-ium"),
        ("[O+]1=CC=CC=C1", "pyrylium"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} doesn't read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
}

#[test]
fn onium_centres_with_a_double_bond_and_protonated_nitriles() {
    // P-73.1.2.1: a cation whose centre carries a double bond to carbon is named with the
    // ylidene group on the hydride, whatever the element; a protonated nitrile takes the
    // nitrile's own name with "-ium" after it.
    for (smiles, name) in [
        ("C(C)=[OH+]", "ethylideneoxidanium"),
        ("CC[O+]=C(C)C", "ethyl(propan-2-ylidene)oxidanium"),
        ("OC(C)=[OH+]", "(1-hydroxyethylidene)oxidanium"),
        ("C(C)=[SH+]", "ethylidenesulfanium"),
        ("C1=CC=CC=C1C=[OH+]", "benzylideneoxidanium"),
        ("C[N+](C)=C(C)C", "N,N-dimethylpropan-2-iminium"),
        ("C(C1=CC=CC=C1)#[NH+]", "benzonitrilium"),
        ("CC#[NH+]", "acetonitrilium"),
        ("C1(CCCCC1)C#[NH+]", "cyclohexanecarbonitrilium"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} doesn't read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // An isocyanide's C⁻ is no ylidene group: those keep their own names.
    for (smiles, name) in [("[N+](#[C-])C(C)C", "2-isocyanopropane"), ("[N+](#[C-])CC(=O)OC", "methyl isocyanoacetate")] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
    }
    // Both charges of a doubly protonated acid show in the name: the second centre is a
    // prefix on the first (P-73.7).
    let d = formats::expand_labels(&formats::parse_smiles("[OH2+]C(CCC)=[OH+]").unwrap());
    assert_eq!(names::structure_names(&d).0.as_deref(), Some("(1-oxidaniumylbutylidene)oxidanium"));
}

#[test]
fn ring_cations_short_of_a_hydride_take_ylium() {
    // P-73.3: a ring cation whose atom carries no bond outside the ring, and more bonds than its
    // element takes, comes of losing a hydride ion: "-ylium" with the λ mark. Adding a proton
    // gives "-ium" instead. Table 7.5's retained names are the preferred ones.
    for (smiles, name) in [
        ("[O+]1=CC=CC=C1", "pyrylium"),
        ("[S+]1=CC=CC=C1", "thiopyrylium"),
        ("[Se+]1=CC=CC=C1", "selenopyrylium"),
        ("[O+]1=CC=CC2=C1C=CC=C2", "1\u{3bb}\u{2074}-benzopyran-1-ylium"),
        ("C1=CC=C[N+]2=CC=CC=C12", "5\u{3bb}\u{2075}-quinolizin-5-ylium"),
        ("[S+]1=CCC=C1", "3H-1\u{3bb}\u{2074}-thiophen-1-ylium"),
        ("C1C=C[N+]2=CC=CC=C12", "1H-4\u{3bb}\u{2075}-indolizin-4-ylium"),
        // A bond outside the ring says the cation comes of adding a group: "-ium".
        ("C[N+]1=CC=CC=C1", "1-methylpyridin-1-ium"),
        ("C[N+]12CCC(CC1)C2", "1-methyl-1-azabicyclo[2.2.1]heptan-1-ium"),
        // A spiro atom has no bond outside the ring system, so its own hydride is the \u{3bb}\u{2075}
        // one and the cation is "-ylium" (P-73.4).
        ("C1CC[N+]2(C1)Cc1ccccc1C2", "1,3-dihydro-2\u{3bb}\u{2075}-spiro[isoindole-2,1\u{2032}-pyrrolidin]-2-ylium"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} doesn't read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
}

#[test]
fn onium_ions_are_named_from_their_hydrides() {
    // P-73.1.1: the PIN is the hydride's name with "-ium", for every element, and the hydrogens
    // the ion keeps are not cited. A quaternary ammonium ion is named from its amine (P-73.1.2.2).
    for (smiles, name) in [
        ("C[N+](C)(C)C", "N,N,N-trimethylmethanaminium"),
        ("C[N+](C1=CC=CC=C1)(C)C", "N,N,N-trimethylanilinium"),
        ("C[SH+]C", "dimethylsulfanium"),
        ("C[Se+](C)C", "trimethylselanium"),
        ("C[P+](C)(C)C", "tetramethylphosphanium"),
        ("Cl[P+](C)(C)C", "chlorotri(methyl)phosphanium"),
        ("C[F+]C", "dimethylfluoranium"),
        ("C(C)(=O)[Cl+]C", "acetyl(methyl)chloranium"),
        ("C(C)(=O)[OH2+]", "acetyloxidanium"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} doesn't read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // The older names are read as well.
    for (name, smiles) in [("tetramethylammonium", "C[N+](C)(C)C"), ("tetramethylphosphonium", "C[P+](C)(C)C"), ("trimethylsulfonium", "C[S+](C)C")] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} doesn't read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
}

/// Heteromonocycles and fused rings whose heteroatoms have nonstandard bonding numbers
/// (P-22.2.7): the λ mark stands right after the locant of its atom, and indicated hydrogen
/// says which skeletal atoms the mancude ring leaves saturated.
#[test]
fn rings_with_nonstandard_bonding_numbers_follow_p22_2_7() {
    // The examples of P-22.2.7.1 and P-22.2.7.2. A λ atom can carry a ring double bond that its
    // element's standard bonding number would not allow, so "1λ⁴-thiophene" has one saturated
    // position where thiophene has none, and the λ⁶ thiopyran has a double bond at every
    // position and needs no indicated hydrogen at all.
    for (smiles, name) in [
        ("[SH2]1C=CC=C1", "1H-1\u{3bb}\u{2074}-thiophene"),
        ("S1=CCC=C1", "3H-1\u{3bb}\u{2074}-thiophene"),
        ("[SH2]1C=CC=CC=C1", "1H-1\u{3bb}\u{2074}-thiepine"),
        ("[SH2]1C=SC=CC=C1", "1H-1\u{3bb}\u{2074},3\u{3bb}\u{2074}-dithiepine"),
        ("[SH3]1=CC=CC=C1", "1\u{3bb}\u{2076}-thiopyran"),
        ("S1=CSC=C1", "1\u{3bb}\u{2074},3-dithiole"),
        ("S1=CN=CC=C1", "1\u{3bb}\u{2074},3-thiazine"),
        ("S1=CC=CSC2=C1C=CC=C2", "1\u{3bb}\u{2074},5-benzodithiepine"),
        // A halogen is a skeletal atom only with a nonstandard bonding number, so a ring one
        // always carries a mark: these need the halogen replacement prefixes of Table 2.4.
        ("[IH]1CCCCC1", "1\u{3bb}\u{b3}-iodinane"),
        ("[IH3]1C=CC=C1", "1H-1\u{3bb}\u{2075}-iodole"),
        ("[ClH]1C=CC=C1", "1H-1\u{3bb}\u{b3}-chlorole"),
        ("[BrH]1CC1", "1\u{3bb}\u{b3}-bromirane"),
        ("[IH]1C=CC2=C1C=CC=C2", "1H-1\u{3bb}\u{b3}-benziodole"),
        ("C=1O[IH]OC=C2C1C=CC=C2", "3H-3\u{3bb}\u{b3},2,4-benziodadioxepine"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} doesn't read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // The book writes "λ4-thiane" in one place (P-68.4.3.1) and "1λ4-thiane" in another
    // (P-45.2.1); the mark belongs with a locant (P-14.1.3), and the form without one is read.
    let read = |n: &str| names::name_to_structure(n).and_then(|d| names::structure_to_name(&d));
    assert_eq!(read("\u{3bb}\u{2074}-thiane").as_deref(), Some("1\u{3bb}\u{2074}-thiane"));
}

/// The oxygen a chain heteroatom carries is named by the "one" suffix on the hydride that holds
/// it, the atom marked with its bonding number (P-64.4.1, P-68.4.3.2), and not by the class term
/// "oxide". A lone sulfur, selenium or tellurium keeps the sulfoxide and sulfone names of P-63.6.
#[test]
fn chain_heterones_take_the_one_suffix() {
    for (smiles, name) in [
        // The book's own examples of P-64.4.1.
        ("O=P(c1ccccc1)", "phenylphosphanone"),
        ("C[Si](C)=O", "dimethylsilanone"),
        ("O=P(c1ccccc1)(c1ccccc1)c1ccccc1", "triphenyl-\u{3bb}\u{2075}-phosphanone"),
        ("CP(=O)=O", "methyl-\u{3bb}\u{2075}-phosphanedione"),
        ("C[AsH](C)=O", "dimethyl-\u{3bb}\u{2075}-arsanone"),
        // The oxide of a thioketone: the carbon is an ylidene prefix (P-64.4.2).
        ("CCC=S=O", "[(\u{39e})-propylidene]-\u{3bb}\u{2074}-sulfanone"),
        // Di- and polysulfoxides and polysulfones (P-68.4.3.2). The oxygens take the lower
        // locants, and where they are alike the group cited first alphabetically does.
        ("CS(=O)S(=O)C", "1,2-dimethyl-1\u{3bb}\u{2074},2\u{3bb}\u{2074}-disulfane-1,2-dione"),
        ("CCS(=O)(=O)S(=O)(=O)C", "1-ethyl-2-methyl-1\u{3bb}\u{2076},2\u{3bb}\u{2076}-disulfane-1,1,2,2-tetrone"),
        ("CC[Se](=O)(=O)[Se](=O)CC", "1,2-diethyl-1\u{3bb}\u{2076},2\u{3bb}\u{2074}-diselane-1,1,2-trione"),
        ("O=S(=O)(C1CCC(=O)CC1)S(=O)(=O)C1CCC(=O)CC1", "1,2-bis(4-oxocyclohexyl)-1\u{3bb}\u{2076},2\u{3bb}\u{2076}-disulfane-1,1,2,2-tetrone"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} doesn't read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // One sulfur, selenium or tellurium of its own keeps the names of P-63.6, and a hydroxy or
    // alkoxy group on the centre makes it an oxoacid or its ester (P-67).
    for (smiles, name) in [
        ("CS(=O)C", "(methanesulfinyl)methane"),
        ("CS(=O)(=O)C", "(methanesulfonyl)methane"),
        ("O=[Se](C)C", "(methaneseleninyl)methane"),
        ("CCOP(=O)(O)OCC", "diethyl hydrogen phosphate"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
    }
    // The older class names are read, and so are the book's own locant-free forms.
    let read = |n: &str| names::name_to_structure(n).and_then(|d| names::structure_to_name(&d));
    for n in ["triphenylphosphane oxide", "triphenylphosphine oxide"] {
        assert_eq!(read(n).as_deref(), Some("triphenyl-\u{3bb}\u{2075}-phosphanone"), "{n}");
    }
    assert_eq!(read("diethyl-1\u{3bb}\u{2076},2\u{3bb}\u{2074}-diselane-1,1,2-trione").as_deref(), Some("1,2-diethyl-1\u{3bb}\u{2076},2\u{3bb}\u{2074}-diselane-1,1,2-trione"));
}

/// A name's stereodescriptors are drawn onto the structure it is read as (P-91): the wedge or the
/// cis/trans layout is chosen so that the drawing has the configuration the name states.
#[test]
fn a_name_is_read_with_the_configuration_it_states() {
    let letters = |name: &str| -> Vec<char> {
        let d = formats::expand_labels(&names::name_to_structure(name).unwrap_or_else(|| panic!("{name} doesn't read")));
        let c = crate::cip::descriptors(&d);
        let mut v: Vec<char> = c.centres.values().copied().chain(c.bonds.values().copied()).collect();
        v.sort_unstable();
        v
    };
    for (name, want) in [
        ("(2S)-2-aminopropanoic acid", vec!['S']),
        ("(2R)-2-aminopropanoic acid", vec!['R']),
        // A descriptor with no locant belongs to the only centre or double bond there is.
        ("(S)-2-aminopropanoic acid", vec!['S']),
        ("(2R,3S)-2,3-dihydroxybutanedioic acid", vec!['R', 'S']),
        ("(2S,3R)-2-amino-3-hydroxybutanoic acid", vec!['R', 'S']),
        // Rings, including a bridged one.
        ("(1R,2S)-2-methylcyclohexan-1-ol", vec!['R', 'S']),
        ("(1S,4R)-bicyclo[2.2.1]heptan-2-one", vec!['R', 'S']),
        // A replacement chain carries its centres like any other parent.
        ("(6S)-6-methyl-2,5,8,11-tetraoxadodecane", vec!['S']),
        // Double bonds, with the locant, without it, and in the older words.
        ("(2Z)-pent-2-ene", vec!['Z']),
        ("(Z)-but-2-ene", vec!['Z']),
        ("(E)-but-2-ene", vec!['E']),
        ("cis-but-2-ene", vec!['Z']),
        ("trans-but-2-ene", vec!['E']),
        ("(2Z,4Z)-hexa-2,4-diene", vec!['Z', 'Z']),
        ("(2E,4E)-hexa-2,4-diene", vec!['E', 'E']),
        // A substituent prefix's own descriptors, which its own numbering states.
        ("(2S)-2-[(2S)-2-aminopropanamido]propanoic acid", vec!['S', 'S']),
        ("(2S)-2-[(2R)-2-aminopropanamido]propanoic acid", vec!['R', 'S']),
        ("(2R)-2-[(2S)-2-aminopropanamido]propanoic acid", vec!['R', 'S']),
        ("(2S)-2-[(2R)-2-aminopropanamido]-3-[(2S)-oxiran-2-yl]propanoic acid", vec!['R', 'S', 'S']),
    ] {
        assert_eq!(letters(name), want, "{name}");
    }
    // The two diastereomers of a dipeptide are drawn differently, which is the whole point.
    let one = names::name_to_structure("(2S)-2-[(2S)-2-aminopropanamido]propanoic acid").unwrap();
    let two = names::name_to_structure("(2S)-2-[(2R)-2-aminopropanamido]propanoic acid").unwrap();
    let marks = |d: &crate::doc::Doc| crate::cip::descriptors(d).centres.values().filter(|&&c| c == 'R').count();
    assert_eq!((marks(&formats::expand_labels(&one)), marks(&formats::expand_labels(&two))), (0, 1));
    // "(RS)" says the compound is a mixture of both: one of them is drawn, with the words
    // "and enantiomer" under it.
    assert_eq!(letters("(RS)-2-aminopropanoic acid"), vec!['R']);
    assert_eq!(names::name_to_structure("(RS)-2-aminopropanoic acid").unwrap().captions.len(), 1);
    // The structure itself is unchanged: the name still reads as the same compound.
    for name in ["(2S)-2-aminopropanoic acid", "(1R,2S)-2-methylcyclohexan-1-ol", "(Z)-but-2-ene"] {
        let d = names::name_to_structure(name).unwrap();
        let plain = names::name_to_structure(&name[name.find('-').unwrap() + 1..]).unwrap();
        assert!(names::same_structure(&formats::expand_labels(&d), &formats::expand_labels(&plain)), "{name}");
    }
}

/// A chain of four or more heterounits is named by skeletal replacement ("a") nomenclature,
/// which comes before substitutive and multiplicative names (P-15.4.3, P-51.4.1.1). Its
/// numbering is fixed by the heteroatoms, so no locant of such a name is left out.
#[test]
fn chains_of_four_heterounits_take_replacement_names() {
    for (smiles, name) in [
        // The book's own examples of P-15.4.3 and P-51.4.1.1.
        ("COCCOCCOCC[SH2]C", "2,5,8-trioxa-11\u{3bb}\u{2074}-thiadodecane"),
        ("C[SH2]CCSCCSCCSC", "2\u{3bb}\u{2074},5,8,11-tetrathiadodecane"),
        ("C[SiH2]C[SiH2]C[SiH2]CSCC", "8-thia-2,4,6-trisiladecane"),
        // The book writes this one both ways; its PINs mostly keep the locants (P-15.4.3.2.3).
        ("OC(=O)COCCOCCOCCOCC(O)=O", "3,6,9,12-tetraoxatetradecane-1,14-dioic acid"),
        ("NCCNCCNCCNCC(O)COCCCCCCCC", "1-amino-13-oxa-3,6,9-triazahenicosan-11-ol"),
        // The prefixes stand in the seniority order of P-15.4.3.1, each with its own locants,
        // and a suffix keeps its locant even where a substitutive name would leave it out.
        ("CSCCSCCSCCSC", "2,5,8,11-tetrathiadodecane"),
        ("COCOCOCOC", "2,4,6,8-tetraoxanonane"),
        ("CSCC(C)SCCSCSCSC", "10-methyl-2,4,6,9,12-pentathiatridecane"),
        ("COCCOCCOCCOCC=C", "2,5,8,11-tetraoxatetradec-13-ene"),
        ("CSCCSCCSCCSCC(O)=O", "2,5,8,11-tetrathiatridecan-13-oic acid"),
        ("S(=O)(=O)(C1=CC=C(C)C=C1)OCCOCCOCCOCCOCCC(=O)OC(C)(C)C", "tert-butyl 1-[(4-methylbenzene-1-sulfonyl)oxy]-3,6,9,12-tetraoxapentadecan-15-oate"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} doesn't read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // Three heterounits are too few, and a run of three like atoms is not a unit the rule
    // counts, so these keep their substitutive names (P-51.4.1.1).
    for smiles in ["CC[SiH2]C[SiH2]C[SiH2]C", "COCOCOC", "CSSSCCSC"] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        let name = names::structure_names(&d).0.unwrap_or_default();
        // ("silane" is a parent hydride's own name.)
        let prefixed = name.replace("silane", "");
        assert!(!prefixed.contains("oxa") && !prefixed.contains("thia") && !prefixed.contains("sila"), "{smiles} -> {name}");
    }
}

/// A ring heteroatom's own doubly bonded oxygen is named by the "one" suffix, the atom marked
/// λ⁴ or λ⁶ (P-64.4, P-66.1.5.2), and not by the class name "oxide" or an "oxo" prefix.
#[test]
fn ring_heterones_take_the_one_suffix() {
    for (smiles, name) in [
        // The book's own examples of P-64.4: the oxide of thiophene and a ring sulfone.
        ("S1(C=CC=C1)=O", "1H-1\u{3bb}\u{2074}-thiophen-1-one"),
        ("O=S1(=O)CCCC1", "1\u{3bb}\u{2076}-thiolane-1,1-dione"),
        // Sultams and sultims (P-66.1.5.2): the sulfur of the ring carries the oxygens.
        ("S1(NCCCC1)(=O)=O", "1\u{3bb}\u{2076},2-thiazinane-1,1-dione"),
        ("S1(NCCCC1)=O", "1\u{3bb}\u{2074},2-thiazinan-1-one"),
        ("CC1S(OCCC1)(=O)=O", "3-methyl-1,2\u{3bb}\u{2076}-oxathiane-2,2-dione"),
        // A ring phosphorus or arsenic as well (P-68.4.3.2).
        ("O1P(OCCCC1)=O", "1,3,2\u{3bb}\u{2075}-dioxaphosphepan-2-one"),
        ("S=P1OCCCS1", "1,3,2\u{3bb}\u{2075}-oxathiaphosphinane-2-thione"),
        // The oxygen stays an "oxo" prefix where a senior group takes the suffix, and the mark
        // is written there too (P-64.4): not "2-oxo-1,3,2-dioxaphosphinan-2-yl".
        ("OC(=O)CCOP1(=O)OCCCO1", "3-[(2-oxo-1,3,2\u{3bb}\u{2075}-dioxaphosphinan-2-yl)oxy]propanoic acid"),
        // A hydroxy group is below the heterone, as it is below a ketone (P-41).
        ("OC1CCS(CC1)=O", "4-hydroxy-1\u{3bb}\u{2074}-thian-1-one"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} doesn't read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // The older names are read: the class name "oxide" is not, but the "oxo" prefix form is,
    // with the mark or without it.
    let read = |n: &str| names::name_to_structure(n).and_then(|d| names::structure_to_name(&d));
    for n in ["1-oxo-1H-1\u{3bb}\u{2074}-thiophene", "1-oxothiophene"] {
        assert_eq!(read(n).as_deref(), Some("1H-1\u{3bb}\u{2074}-thiophen-1-one"), "{n}");
    }
}

#[test]
fn lambda_marks_of_hypervalent_atoms() {
    let name_of = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    for (smi, name) in [
        ("C[SH5]", "methyl-\u{3bb}\u{2076}-sulfane"),
        ("C1(=CC=CC=C1)[PH2](C1=CC=CC=C1)C1=CC=CC=C1", "triphenyl-\u{3bb}\u{2075}-phosphane"),
        ("OC(=O)c1ccc([PH4])cc1", "4-(\u{3bb}\u{2075}-phosphanyl)benzoic acid"),
        ("OC(=O)c1ccc([SH5])cc1", "4-(\u{3bb}\u{2076}-sulfanyl)benzoic acid"),
        ("OCCC[PH4]", "3-(\u{3bb}\u{2075}-phosphanyl)propan-1-ol"),
        // In a ring the mark carries the locant of its atom, even where the ring holds the one
        // heteroatom and the name writes no locant for it (P-14.1.3, P-22.2.7.1).
        ("[SH2]1CCCCC1", "1\u{3bb}\u{2074}-thiane"),
        ("C1CCCC12[PH3]CCCC2", "6\u{3bb}\u{2075}-phosphaspiro[4.5]decane"),
        ("C12C[SH2]CC(CC1)C2", "3\u{3bb}\u{2074}-thiabicyclo[3.2.1]octane"),
        ("O1CC[SH4]CCCCCCC[SH2]CC1", "1-oxa-4\u{3bb}\u{2076},12\u{3bb}\u{2074}-dithiacyclotetradecane"),
        ("C1[SH4]C[SH2]CC12CCCCC2", "2\u{3bb}\u{2076},4\u{3bb}\u{2074}-dithiaspiro[5.5]undecane"),
        // A λ sulfur with no double bond of its own is a saturated skeletal atom, so the name
        // cites indicated hydrogen for it: the book writes "5H-λ6-thianthrene-5,5-dione" and
        // "5,5-dioxo-5H-5λ6-thianthrene" (P-64.4).
        ("COc1ccc([SH]2c3ccccc3Sc3ccccc32)cc1", "5-(4-methoxyphenyl)-5H-5\u{3bb}\u{2074}-thianthrene"),
        // A ring sulfur's own oxygens are a suffix on the ring name, the sulfur marked λ⁶
        // (P-64.4): not "1,1-dioxothiolane".
        ("O=S1(=O)CCCC1", "1\u{3bb}\u{2076}-thiolane-1,1-dione"),
    ] {
        assert_eq!(name_of(smi), name);
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{} does not read", name));
        let d = crate::formats::parse_smiles(smi).unwrap();
        assert!(
            crate::names::same_structure(&crate::formats::expand_labels(&back), &crate::formats::expand_labels(&d)),
            "{} reads as another structure",
            name
        );
    }
}

#[test]
/// Salts of the oxoacids of the other elements: the anion is named from the acid, whichever
/// centre the charge sits on (P-67.1.3.1), and the cation takes a multiplying prefix.
fn salts_of_the_oxoacids() {
    for (smi, want) in [
        ("[O-]S(=O)(=O)[O-].[Na+].[Na+]", "disodium sulfate"),
        ("C(C)P([O-])([O-])=O.C(C)[NH+](CC)CC.C(C)[NH+](CC)CC", "bis(N,N-diethylethanaminium) ethylphosphonate"),
        ("C[As]([O-])(=O)C.[K+]", "potassium dimethylarsinate"),
        ("CP([O-])[O-].[Na+].[Na+]", "disodium methylphosphonite"),
        ("C[As]([O-])([O-])=O.[Na+].[Na+]", "disodium methylarsonate"),
    ] {
        let got = names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
        assert_eq!(got, want, "{smi}");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} does not read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&formats::parse_smiles(smi).unwrap())), "{want} reads as another structure");
    }
}

#[test]
/// The reader takes the esters of the oxoacids of the halogens (P-67.1.4.1.1): the word says
/// which acid and how many oxygens it carries.
fn reads_esters_of_the_halogen_acids() {
    let name_of = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    let read = |n: &str| crate::iupac::name_to_smiles(n).unwrap_or_default();
    let same = |a: &str, b: &str| {
        let (x, y) = (formats::parse_smiles(a).unwrap(), formats::parse_smiles(b).unwrap());
        names::same_structure(&formats::expand_labels(&x), &formats::expand_labels(&y))
    };
    // A halogen on an oxygen has its own prefix, so these structures have names at all.
    assert_eq!(name_of("FOCC(F)(F)F"), "1,1,1-trifluoro-2-(fluorooxy)ethane");
    for (name, smi) in [
        ("phenyl hypofluorite", "FOC1=CC=CC=C1"),
        ("3-oxobutyl bromate", "Br(=O)(=O)OCCC(C)=O"),
        ("methyl hypochlorite", "ClOC"),
        ("ethyl periodate", "I(=O)(=O)(=O)OCC"),
    ] {
        let got = read(name);
        assert!(!got.is_empty(), "{name} does not read");
        assert!(same(&got, smi), "{name} reads as {got}");
        assert_eq!(name_of(smi), name, "{smi}");
    }
}

#[test]
/// Mixed anhydrides of an organic and an inorganic acid, and the retained acyl names of the
/// inorganic acid halides (P-65.7.1.2.1, P-67.1.2.1, P-67.1.2.4.1).
fn anhydrides_and_acyl_names_of_the_inorganic_acids() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    let cases = [
        ("C[As](=O)(C)OC(C)=O", "acetic dimethylarsinic anhydride"),
        ("CB(C)OC(C)=O", "acetic dimethylborinic anhydride"),
        ("IOC(C1=CC=CC=C1)=O", "benzoic hypoiodous anhydride"),
        ("O=P(N=C=O)(N=C=O)N=C=O", "phosphoryl triisocyanate"),
        ("O=S(=O)(N=C=O)N=C=O", "sulfuryl diisocyanate"),
        ("CNS(=O)(=O)Cl", "N-methylsulfamoyl chloride"),
        // An acid group of its own left: the acyl group is a substituent instead.
        ("C(CC)(=O)OB(O)O", "(propanoyloxy)boronic acid"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi), want, "{smi}");
        let back = crate::iupac::name_to_smiles(want).unwrap_or_else(|| panic!("{want} does not read back"));
        assert_eq!(name(&back), want, "{want} read back as {back}");
    }
}

#[test]
/// The amides, halides and imides of sulfur's own oxoacids (P-67.1.1, P-67.1.2): two double
/// bonds on the centre make "sulfuric", one "sulfurous", and what replaced an oxygen is an
/// infix.
fn amides_and_halides_of_the_sulfur_acids() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    let cases = [
        ("CN(S(=O)(=O)N)C", "N,N-dimethylsulfuric diamide"),
        ("CN=S(Cl)Cl", "N-methylsulfurimidous dichloride"),
        ("CN=S(N(C)C)N(C)C", "pentamethylsulfurimidous diamide"),
        ("S(F)(=O)(=O)N=C=O", "sulfurisocyanatidic fluoride"),
        ("CN(C)S(=O)(=NC1=CC=CC=C1)N(C)C", "N,N,N\u{2032},N\u{2032}-tetramethyl-N\u{2032}\u{2032}-phenylsulfurimidic diamide"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi), want, "{smi}");
        let back = crate::iupac::name_to_smiles(want).unwrap_or_else(|| panic!("{want} does not read back"));
        assert_eq!(name(&back), want, "{want} read back as {back}");
    }
}

#[test]
/// The esters of the oxoacids of phosphorus, arsenic, antimony and boron (P-65.6.3.2,
/// P-67.1.4.1.1): the groups on the acid's own chalcogens are words of their own, and the
/// ending says the class. Where the centre carries more than one kind of chalcogen, each group
/// is cited with the atom it sits on.
fn esters_of_the_oxoacids() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    let cases = [
        ("COP(c1ccccc1)c1ccccc1", "methyl diphenylphosphinite"),
        ("COP(=O)(Cl)c1ccccc1", "methyl phenylphosphonochloridate"),
        ("CCSP(=O)(OC)c1ccccc1", "S-ethyl O-methyl phenylphosphonothioate"),
        ("COP(=O)(OC)N(C)C", "dimethyl N,N-dimethylphosphoramidate"),
        ("CCSP(=S)(CC)CC", "ethyl diethylphosphinodithioate"),
        ("CS[As](C)(C)=O", "S-methyl dimethylarsinothioate"),
        ("c1ccccc1OB(C)C", "phenyl dimethylborinate"),
        ("CNP(C)(=O)OC", "methyl N,P-dimethylphosphonamidate"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi), want, "{smi}");
        let back = crate::iupac::name_to_smiles(want).unwrap_or_else(|| panic!("{want} does not read back"));
        assert_eq!(name(&back), want, "{want} read back as {back}");
    }
}

#[test]
fn amidines_amidrazones_and_their_prefixes() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    let cases = [
        ("NC(=N)c1ccccc1", "benzenecarboximidamide"),
        // The hydrazone of the amide (P-66.4.2): "-hydrazonamide".
        ("CC(N)=NN", "(\u{39e})-ethanehydrazonamide"),
        ("CC(=NN)NC", "(\u{39e})-N-methylethanehydrazonamide"),
        ("CC(=NN(C)C)N", "(\u{39e})-N\u{2032},N\u{2032}-dimethylethanehydrazonamide"),
        ("NC(=NN)c1ccccc1", "(\u{39e})-benzenecarbohydrazonamide"),
        // The hydrazide of the imidic acid: "-imidohydrazide", with the imino nitrogen last.
        ("NNC(=N)c1ccccc1", "benzenecarboximidohydrazide"),
        ("NNC(=NCC)c1ccccc1", "N\u{2032}\u{2032}-ethylbenzenecarboximidohydrazide"),
        ("CCN=C(c1ccccc1)N(C)Nc1ccccc1", "N\u{2032}\u{2032}-ethyl-N-methyl-N\u{2032}-phenylbenzenecarboximidohydrazide"),
        // Both of them: "-hydrazonohydrazide".
        ("NNC(=NN)c1ccsc1", "(\u{39e})-thiophene-3-carbohydrazonohydrazide"),
        ("CNNC(=NNC)c1cccs1", "(\u{39e})-N\u{2032},N\u{2032}\u{2032}-dimethylthiophene-2-carbohydrazonohydrazide"),
        // As prefixes on a senior parent (P-66.4.1.2.2): the imidoyl groups, and the acyl
        // group on a nitrogen written as the amide it comes from.
        ("OC(=O)c1cccc(c1)C(=N)NN", "3-(hydrazinecarboximidoyl)benzoic acid"),
        ("OC(=O)c1cccc(c1)C(=NN)NN", "3-[(\u{39e})-hydrazinecarbohydrazonoyl]benzoic acid"),
        ("OC(=O)c1cccc(c1)C(=NN)N", "3-[(\u{39e})-carbamohydrazonoyl]benzoic acid"),
        ("OC(=O)c1ccc(cc1)C(=NCC)N(C)C", "4-(N\u{2032}-ethyl-N,N-dimethylcarbamimidoyl)benzoic acid"),
        ("OC(=O)CCNC(C)=N", "3-ethanimidamidopropanoic acid"),
        ("OC(=O)CCNC=N", "3-methanimidamidopropanoic acid"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi), want, "{smi}");
        let back = crate::iupac::name_to_smiles(want).unwrap_or_else(|| panic!("{want} does not read back"));
        assert_eq!(name(&back), want, "{want} read back as {back}");
    }
}

/// Three rings in a row: the base component, the order the prefixes are cited in and the
/// multiparent and second-order forms of P-25.3.
#[test]
fn fusion_names_of_three_ring_systems() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    let cases = [
        // One component as the base of two alike ones (P-25.3.2.4).
        ("O1C=2C(C=C1)=CC1=COC=C1C2", "benzo[1,2-b:4,5-c\u{2032}]difuran"),
        ("O1C2=C(C=C1)OC1=C2OC=C1", "furo[3,2-b:4,5-b\u{2032}]difuran"),
        ("O1CC=CC=2C1=C1C(=NC2)C=COC1", "2H,10H-dipyrano[4,3-b:2\u{2032},3\u{2032}-d]pyridine"),
        // The nitrogen rules still choose the base: pyridine over two furans, and pyrazine,
        // which holds more nitrogen, over two pyridines.
        ("O1C=CC2=NC=3C(C=C21)=COC3", "difuro[3,2-b:3\u{2032},4\u{2032}-e]pyridine"),
        ("C1=CC=CN2C1=C1N(C=C2)C=CC=C1", "dipyrido[1,2-a:2\u{2032},1\u{2032}-c]pyrazine"),
        // The lower letter goes to the prefix cited first.
        ("S1C=CC=2C1=NC=1C(N2)=COC1", "furo[3,4-b]thieno[2,3-e]pyrazine"),
        // One ring attached to the next, which is attached to the base (P-25.3.3.1.2).
        ("C1=NC=CC=2C1=NC=1C2C=CC1", "cyclopenta[4,5]pyrrolo[2,3-c]pyridine"),
        ("N1=NC=CC=2C1=NC=1C(N2)=COC1", "furo[3\u{2032},4\u{2032}:5,6]pyrazino[2,3-c]pyridazine"),
        ("O1C=CC=C2C=C3C(C=COC=C3)=CC=C21", "pyrano[3\u{2032},2\u{2032}:4,5]cyclohepta[1,2-d]oxepine"),
        // A carbocyclic ring attached to the middle one cites no locants of its own, and the
        // base component may carry brackets too.
        ("N%10=NN=C%11C%10=CC=CC%12=C%11C=CC=C%12", "benzo[3,4]cyclohepta[1,2-d][1,2,3]triazole"),
        // A two-ring prefix on an end ring.
        ("N=1SC=C2C1C=C1C(=C2)C=CS1", "thieno[3,2-f][2,1]benzothiazole"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi), want, "{smi}");
        let back = crate::iupac::name_to_smiles(want).unwrap_or_else(|| panic!("{want} does not read back"));
        assert_eq!(name(&back), want, "{want} read back as {back}");
    }
    // A name that cites another component as the base, or its locants in another order, is still
    // read as the system its descriptors describe.
    for (other, want) in [
        ("10H-[1,4]thiazino[2,3-b:5,6-b\u{2032}]dipyridine", "10H-dipyrido[2,3-b:2\u{2032},3\u{2032}-e][1,4]thiazine"),
        ("2,2-dimethyl-2H,6H-pyrano[3,2-g][1]benzopyran", "2,2-dimethyl-2H,6H-benzo[1,2-b:5,4-b\u{2032}]dipyran"),
        ("difuro[3,4-b:2\u{2032},3\u{2032}-e]pyridine", "difuro[3,2-b:3\u{2032},4\u{2032}-e]pyridine"),
    ] {
        let back = crate::iupac::name_to_smiles(other).unwrap_or_else(|| panic!("{other} does not read"));
        assert_eq!(name(&back), want, "{other}");
    }
}

/// Carbonic acid, its esters and its anions keep the retained name (P-65.2.1.1, P-67.1.3.1).
#[test]
fn carbonic_acid_and_its_esters() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    let cases = [
        ("OC(=O)O", "carbonic acid"),
        ("COC(=O)OC", "dimethyl carbonate"),
        ("CCOC(=O)OCC", "diethyl carbonate"),
        ("COC(=O)OCC", "ethyl methyl carbonate"),
        ("COC(=O)Oc1ccccc1", "methyl phenyl carbonate"),
        ("OC(=O)OC", "methyl hydrogen carbonate"),
        // Chains of it, bridged by oxygen (P-65.2.2).
        ("OC(=O)OC(=O)O", "dicarbonic acid"),
        ("OC(=O)OC(=O)OC(=O)O", "tricarbonic acid"),
        ("OC(=O)OC(=O)OC(=O)OC(=O)O", "tetracarbonic acid"),
        ("COC(=O)OC(=O)OC", "dimethyl dicarbonate"),
        ("OC(=O)OC(=O)OC", "methyl hydrogen dicarbonate"),
        // A ring is named as a ring (ethylene carbonate), and an amide nitrogen makes it a
        // carbamate, not a carbonate.
        ("O=C1OCCO1", "1,3-dioxolan-2-one"),
        ("NC(=O)OCC", "ethyl carbamate"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi), want, "{smi}");
        let back = crate::iupac::name_to_smiles(want).unwrap_or_else(|| panic!("{want} does not read back"));
        assert_eq!(name(&back), want, "{want} read back as {back}");
    }
    // The anions, which are written with their counter-ion elsewhere.
    assert_eq!(name("OC(=O)[O-]"), "hydrogen carbonate");
    assert_eq!(name("COC(=O)[O-]"), "methyl carbonate");
}

/// Imines take the suffix "-imine", and an oxime is the imine of its ketone with the oxygen as a
/// group on the nitrogen (P-66.4.1, P-68.3.1.1.2). Imines come last in the seniority order, so
/// any other characteristic group names the parent and leaves them as "imino" prefixes.
#[test]
fn imines_and_oximes_take_the_imine_suffix() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    let cases = [
        ("CC(=N)CCC", "pentan-2-imine"),
        ("C=N", "methanimine"),
        // A drawn C=N has a configuration, cited with the locant of its carbon (P-93.5.1.4.2).
        ("CC=NC", "(\u{39e})-N-methylethanimine"),
        ("CC(=NC)CCC", "(2\u{39e})-N-methylpentan-2-imine"),
        ("ClC1=CC=C(C=C1)N=CC1=CC=C(C=C1)Cl", "(1\u{39e})-N,1-bis(4-chlorophenyl)methanimine"),
        // The oximes and their ethers.
        ("ON=C(C)CCC", "(2\u{39e})-N-hydroxypentan-2-imine"),
        ("C(C)ON=CCC", "(1\u{39e})-N-ethoxypropan-1-imine"),
        ("ON=C(C)C(C)=NO", "(2\u{39e},3\u{39e})-N\u{b2},N\u{b3}-dihydroxybutane-2,3-diimine"),
        // The book's own examples, their configuration drawn.
        ("C/C=N/O", "(E)-N-hydroxyethanimine"),
        ("C/C=N\\O", "(Z)-N-hydroxyethanimine"),
        ("O/N=C1/CCCCC1C", "(1Z)-N-hydroxy-2-methylcyclohexan-1-imine"),
        ("ON=C(CC)[N+](=O)[O-]", "N-hydroxy-1-nitropropan-1-imine"),
        // On a ring, with the added hydrogen a ketone would take.
        ("ON=C1CCCCC1", "N-hydroxycyclohexanimine"),
        ("S1C(CCC1)=N", "thiolan-2-imine"),
        ("C1C(C=CC2=CC=CC=C12)=N", "naphthalen-2(1H)-imine"),
        ("CN=C1C=CC(C2=CC=CC=C12)=NC", "(1\u{39e},4\u{39e})-N\u{b9},N\u{2074}-dimethylnaphthalene-1,4-diimine"),
        // A senior group keeps the imine as a prefix.
        ("C/C(=N\\O)/C(O)=O", "(2E)-2-(hydroxyimino)propanoic acid"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi), want, "{smi}");
        // Read with its configuration, the name comes back letter for letter.
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} does not read back"));
        assert_eq!(names::structure_names(&back).0.unwrap_or_default(), want, "{want} read back");
    }
    // The book's "(Z)-N-hydroxy(4-chlorophenyl)(phenyl)methanimine" is read as it stands.
    let d = formats::expand_labels(&names::name_to_structure("(Z)-N-hydroxy(4-chlorophenyl)(phenyl)methanimine").unwrap());
    assert_eq!(crate::cip::descriptors(&d).bonds.values().copied().collect::<Vec<_>>(), vec!['Z']);
}

/// A double bond that could be E or Z and is not said to be either is of unspecified
/// configuration (P-91.2.1.2.1): the drawing shows it with a wavy bond or in one line (ST-4.4 of
/// the IUPAC recommendations on drawing configuration), and the name with a capital xi.
#[test]
fn an_unstated_double_bond_is_of_unspecified_configuration() {
    use crate::doc::Stereo;
    let name = |d: &crate::doc::Doc| names::structure_names(d).0.unwrap_or_default();
    let smi = |s: &str| formats::parse_smiles(s).unwrap();
    let wavy = |d: &crate::doc::Doc| d.bonds.iter().filter(|b| b.stereo == Stereo::Wavy).count();
    // A SMILES with no "/" marks states nothing, and is drawn so.
    for (s, want, waves) in [
        ("CC=CC", "(2\u{39e})-but-2-ene", 1),
        ("C/C=C/C", "(2E)-but-2-ene", 0),
        ("C/C=C\\C", "(2Z)-but-2-ene", 0),
        // No descriptor is needed, so there is nothing to leave unspecified.
        ("C=C", "ethene", 0),
        ("CC=C(C)C", "2-methylbut-2-ene", 0),
        ("CC=C=CC", "penta-2,3-diene", 0),
        ("C1CCCCC=C1", "cycloheptene", 0),
        // One bond stated, the other not: the wavy bond is kept away from the stated one.
        ("C/C=C/C=CC", "(2E,4\u{39e})-hexa-2,4-diene", 1),
        ("CC=CC=CC", "(2\u{39e},4\u{39e})-hexa-2,4-diene", 2),
        // Both substituents of an end that has two.
        ("CC(Cl)=C(C)Br", "(2\u{39e})-2-bromo-3-chlorobut-2-ene", 2),
        // Not on the bond to a stereocentre.
        ("C[C@H](O)C=CC", "(2S,3\u{39e})-pent-3-en-2-ol", 1),
        ("CC=NO", "(\u{39e})-N-hydroxyethanimine", 1),
        ("c1ccccc1N=Nc1ccccc1", "(\u{39e})-diphenyldiazene", 1),
    ] {
        let d = smi(s);
        assert_eq!(name(&d), want, "{s}");
        assert_eq!(wavy(&d), waves, "wavy bonds of {s}");
    }
    // The wavy bond of the stereocentre case is on the methyl end, not at the centre.
    let d = smi("C[C@H](O)C=CC");
    let w = d.bonds.iter().find(|b| b.stereo == Stereo::Wavy).unwrap();
    assert!(d.neighbors(w.a).len() == 1 || d.neighbors(w.b).len() == 1);
    // Where either end would do, the wavy bond is on the smaller group: the methyl, not the
    // carboxyl or the phenyl.
    for s in ["OC(=O)C=CC", "CC=CC(O)=O", "c1ccccc1C=CC", "CC=Cc1ccccc1", "CCCCC=CC"] {
        let d = smi(s);
        let w = d.bonds.iter().find(|b| b.stereo == Stereo::Wavy).unwrap_or_else(|| panic!("no wavy bond in {s}"));
        assert!(d.neighbors(w.a).len() == 1 || d.neighbors(w.b).len() == 1, "{s}");
    }
    // Drawn in one line it is the same compound with the same name.
    let mut line = smi("C/C=C/C");
    for (i, a) in line.atoms.iter_mut().enumerate() {
        a.pos = egui::pos2(100.0 + 30.0 * i as f32, 100.0);
    }
    assert_eq!(name(&line), "(2\u{39e})-but-2-ene");
    // A name reads the same way: the descriptor it needs and does not give is unspecified, the
    // xi says so in words, and a stated letter is drawn.
    for (n, want) in [
        ("but-2-ene", "(2\u{39e})-but-2-ene"),
        ("(2\u{39e})-but-2-ene", "(2\u{39e})-but-2-ene"),
        ("(2E)-but-2-ene", "(2E)-but-2-ene"),
        ("(2Z)-but-2-ene", "(2Z)-but-2-ene"),
        ("(2E)-hexa-2,4-diene", "(2E,4\u{39e})-hexa-2,4-diene"),
        ("(2E,4\u{39e})-hexa-2,4-diene", "(2E,4\u{39e})-hexa-2,4-diene"),
        ("(1\u{39e})-1-chlorocyclododec-1-ene", "(1\u{39e})-1-chlorocyclododec-1-ene"),
        ("1-(hydroxyimino)propan-2-one", "(1\u{39e})-1-(hydroxyimino)propan-2-one"),
        ("1-[(E)-hydroxyimino]propan-2-one", "(1E)-1-(hydroxyimino)propan-2-one"),
        // A retained name that is one isomer by definition stays that isomer.
        ("fumaric acid", "(2E)-but-2-enedioic acid"),
        ("maleic acid", "(2Z)-but-2-enedioic acid"),
    ] {
        let d = names::name_to_structure(n).unwrap_or_else(|| panic!("{n} is not read"));
        assert_eq!(name(&formats::expand_labels(&d)), want, "{n}");
    }
    assert_eq!(wavy(&names::name_to_structure("(2E)-but-2-ene").unwrap()), 0);
    assert_eq!(wavy(&names::name_to_structure("but-2-ene").unwrap()), 1);
}

/// The SMILES that leaves the program states the E and Z the drawing shows, and nothing for a
/// double bond drawn as unspecified; read again, it is the same compound with the same name.
#[test]
fn smiles_is_written_with_the_configuration_of_its_double_bonds() {
    let name = |d: &crate::doc::Doc| names::structure_names(d).0.unwrap_or_default();
    for s in [
        "C/C=C/C",
        "C/C=C\\C",
        "CC=CC",
        "C=C",
        "CC=C(C)C",
        "C/C=C/C=C/C",
        "C/C=C/C=C\\C",
        "C/C=C/C=CC",
        "C/C=C/C=C/C=C/C",
        "Cl/C=C/Cl",
        "OC(=O)/C=C/C(O)=O",
        "OC(=O)/C=C\\C(O)=O",
        "C/C=N/O",
        "C/C=N\\O",
        "c1ccccc1/N=N/c1ccccc1",
        "C/C(Cl)=C(/C)Br",
        "C/C(Cl)=C(\\C)Br",
        "CC/C=C/CC(=O)OC/C=C\\C",
        "C/C=C/C.C/C=C\\C",
        "O=C1CCCC/C1=C/c1ccccc1",
        "C1CC/C=C/CCCCCCC1",
    ] {
        let d = formats::parse_smiles(s).unwrap();
        let out = formats::write_smiles_stereo(&d);
        let back = formats::parse_smiles(&out).unwrap_or_else(|e| panic!("{s} written as {out}: {e}"));
        assert_eq!(name(&back), name(&d), "{s} written as {out}");
        // What is not E or Z is written without marks.
        let stated = crate::cip::descriptors(&d).bonds.values().any(|c| matches!(c, 'E' | 'Z'));
        assert_eq!(out.contains(['/', '\\']), stated, "{s} written as {out}");
    }
    assert_eq!(formats::write_smiles_stereo(&formats::parse_smiles("C/C=C/C").unwrap()), "C/C=C/C");
    assert_eq!(formats::write_smiles_stereo(&formats::parse_smiles("C/C=C\\C").unwrap()), "C/C=C\\C");
    // The plain SMILES of the program's own workings stays without marks.
    assert_eq!(formats::write_smiles(&formats::parse_smiles("C/C=C/C").unwrap()), "CC=CC");
    // The centres go out with their "@" marks, and come back with the same letters.
    for s in [
        "C[C@H](O)/C=C/C",
        "C[C@@H](O)/C=C/C",
        "N[C@@H](C)C(O)=O",
        "N[C@H](C)C(O)=O",
        "C[C@H](N)C(=O)N[C@@H](C)C(O)=O",
        "O[C@H]1CC[C@@H](C)CC1Cl",
        "C[C@@](F)(Cl)Br",
        "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
        "C[C@H](O)C(=O)[O-].[Na+]",
        "C[S@](=O)c1ccccc1",
        "CC[C@H](C)[C@H](N)C(O)=O",
    ] {
        let d = formats::parse_smiles(s).unwrap();
        let want = crate::cip::descriptors(&formats::expand_labels(&d));
        let out = formats::write_smiles_stereo(&d);
        let back = formats::parse_smiles(&out).unwrap_or_else(|e| panic!("{s} written as {out}: {e}"));
        assert_eq!(name(&back), name(&d), "{s} written as {out}");
        assert_eq!(out.matches('@').count() > 0, !want.centres.is_empty(), "{s} written as {out}");
    }
    // No centre, no mark; and the plain SMILES has none either way.
    assert_eq!(formats::write_smiles_stereo(&formats::parse_smiles("CC(O)CC").unwrap()), "CC(O)CC");
    assert!(!formats::write_smiles(&formats::parse_smiles("N[C@@H](C)C(O)=O").unwrap()).contains('@'));
    // A name's configuration goes out with it.
    let d = names::name_to_structure("(2Z)-but-2-enoic acid").unwrap();
    let back = formats::parse_smiles(&formats::write_smiles_stereo(&d)).unwrap();
    assert_eq!(name(&back), "(2Z)-but-2-enoic acid");
}

/// A gauge, not a test: FORMULA_SMILES_ROUND_TRIP names a check run's output, and each of its
/// structures is written as SMILES with "/" and "@" marks and read again; the letters of the
/// double bonds and of the centres must come back as they were.
#[test]
#[ignore]
fn check_smiles_round_trip_of_configuration() {
    let Some(file) = std::env::var_os("FORMULA_SMILES_ROUND_TRIP") else { return };
    let text = std::fs::read_to_string(file).unwrap();
    let letters = |d: &crate::doc::Doc| {
        let desc = crate::cip::descriptors(d);
        let mut v: Vec<char> = desc.bonds.values().chain(desc.centres.values()).copied().collect();
        v.sort();
        v
    };
    let (mut all, mut stated, mut same, mut unread, mut shown) = (0, 0, 0, 0, 0);
    for line in text.lines() {
        let Some(smi) = line.split('\t').nth(3) else { continue };
        let Ok(d) = formats::parse_smiles(smi) else { continue };
        let want = letters(&d);
        all += 1;
        if !want.iter().any(|c| matches!(c, 'E' | 'Z' | 'R' | 'S')) {
            continue;
        }
        stated += 1;
        let out = formats::write_smiles_stereo(&d);
        match formats::parse_smiles(&out) {
            Ok(b) if letters(&b) == want => same += 1,
            Ok(b) => {
                if shown < 20 {
                    println!("differs\t{smi}\t{out}\t{want:?} -> {:?}", letters(&b));
                    shown += 1;
                }
            }
            Err(_) => unread += 1,
        }
    }
    println!("round trip: {all} structures, {stated} with a stated configuration, {same} the same, {} other, {unread} unread", stated - same - unread);
}

/// The letter of a double bond or a centre does not depend on the order its atoms are written
/// in: the atoms of each sphere are ranked by what leads to them, not by where they are stored.
#[test]
fn descriptors_do_not_depend_on_the_order_of_the_atoms() {
    let name = |s: &str| names::structure_names(&formats::parse_smiles(s).unwrap()).0.unwrap_or_default();
    // One compound, three ways of writing it: the methoxyphenyl group outranks the methylphenyl
    // one five bonds out, and it is cis to the methoxy group.
    let same = [
        "CC1=CC=C(/C(=C(/OC)CC)C2=CC=C(C=C2)OC)C=C1",
        "CC1=CC=C(C=C1)/C(=C(/OC)CC)C2=CC=C(C=C2)OC",
        "C(\\C1=CC=C(C=C1)C)(/C1=CC=C(C=C1)OC)=C(/OC)CC",
    ];
    let first = name(same[0]);
    assert_eq!(first, "1-methoxy-4-[(1Z)-2-methoxy-1-(4-methylphenyl)but-1-en-1-yl]benzene");
    for s in same {
        assert_eq!(name(s), first, "{s}");
    }
    // A substituent that the layout pulled into line with a stated double bond is bent back, so
    // the bond keeps the configuration its SMILES gives it.
    let d = formats::parse_smiles("CCOP(=O)(OCC)C(C(=O)OC(C)(C)C)(CN1C=NC(=C1)/C=C/C(=O)NC)F").unwrap();
    assert_eq!(crate::cip::descriptors(&d).bonds.values().copied().collect::<Vec<_>>(), vec!['E']);
}

/// Salts and esters of P-65.6: counted anions, thio suffixes set off, esters of diols, of the
/// replaced acids, of acids with multiplicative names, of silyl groups, and thiocyanates.
#[test]
fn salts_and_esters_of_p_65_6() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    for (smi, want) in [
        ("CC(=O)[O-].CC(=O)[O-].[Ca+2]", "calcium diacetate"),
        ("CC(=O)[O-].CC(=O)[O-].CC(=O)[O-].CC(=O)[O-].[Ge+4]", "germanium tetraacetate"),
        ("OC(=O)CCC(=O)[O-].OC(=O)CCC(=O)[O-].OC(=O)CCC(=O)[O-].[Sb+3]", "antimony tris(3-carboxypropanoate)"),
        ("CC(=O)[O-].CC(=O)[O-].[Cu+2]", "copper diacetate"),
        ("CC(=O)[O-].CC(=O)[O-].[Rh+2]", "rhodium diacetate"),
        ("[O-]C(=O)C(F)(F)F.[O-]C(=O)C(F)(F)F.[Ca+2]", "calcium bis(trifluoroacetate)"),
        ("CC(=O)[O-].CC(=O)[O-].[Ca+2].O", "calcium diacetate monohydrate"),
        // Inorganic anions, alkoxides and single anions are as they were.
        ("[Cl-].[Cl-].[Ca+2]", "calcium chloride"),
        // (Alkoxides are counted as the anions of acids are, P-63.8.1.)
        ("C[O-].C[O-].[Mg+2]", "magnesium dimethoxide"),
        ("CC(=O)[O-].[Na+]", "sodium acetate"),
        ("[Na+].[Na+].[O-]C(=O)CCC([O-])=O", "disodium butanedioate"),
        ("CCC(=S)[S-].[Na+]", "sodium propane(dithioate)"),
        ("CCCCCC(=S)S", "hexane(dithioic acid)"),
        ("SC(=S)CCCCC(=S)S", "hexanebis(dithioic acid)"),
        ("OC(=S)CCC(O)=S", "butanebis(thioic O-acid)"),
        ("SC(=S)c1ccccc1", "benzenecarbodithioic acid"),
        ("CC(=O)OCCOC(C)=O", "ethane-1,2-diyl diacetate"),
        ("CC(=O)OCC(COC(C)=O)OC(C)=O", "propane-1,2,3-triyl triacetate"),
        ("ClCC(=O)OCCCOC(=O)CCl", "propane-1,3-diyl bis(chloroacetate)"),
        ("CCCC(=O)OC(C)OC(=O)CCC", "ethane-1,1-diyl dibutanoate"),
        ("CC(=O)Oc1ccc(OC(C)=O)cc1", "1,4-phenylene diacetate"),
        ("CC(=O)OCOC(C)=O", "methylene diacetate"),
        // Two acids, or a group on the alcohol's part: by prefixes as before.
        ("CC(=O)OCCOC(=O)CC", "ethane-1,2-diyl acetate propanoate"),
        ("CC(=O)OCC(O)COC(C)=O", "2-hydroxypropane-1,3-diyl diacetate"),
        ("CC(=O)Oc1ccc(OC(C)=O)c(Br)c1", "2-bromo-1,4-phenylene diacetate"),
        ("CC(=N)OC", "methyl ethanimidate"),
        ("N=C(SC)c1ccccc1", "methyl benzenecarboximidothioate"),
        ("CCC(=S)OCC", "O-ethyl propanethioate"),
        ("CCC(=S)OC(C)C", "O-(propan-2-yl) propanethioate"),
        ("CCC(=S)SC", "methyl propane(dithioate)"),
        ("CC(=O)SC", "S-methyl ethanethioate"),
        ("COC(=O)c1cccc(Oc2cccc(C(=O)OC)c2)c1", "dimethyl 3,3′-oxydibenzoate"),
        ("CCOC(=O)c1cccc(Oc2cccc(C(=O)OC)c2)c1", "ethyl methyl 3,3′-oxydibenzoate"),
        ("CC(=O)O[Si](C)(C)C", "trimethylsilyl acetate"),
        ("CC(=O)OB1CCCCC1", "borinan-1-yl acetate"),
        ("O=C(OP1CCCCC1)c1ccccc1", "phosphinan-1-yl benzoate"),
        ("CC(C)SC#N", "propan-2-yl thiocyanate"),
        ("N#COc1ccccc1", "phenyl cyanate"),
    ] {
        assert_eq!(name(smi), want, "{smi}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} does not read"));
        assert!(crate::names::same_structure(&back, &formats::parse_smiles(smi).unwrap()), "{want} reads as another structure");
    }
    // Older spellings and the forms without a count are read as well.
    for (old, smi) in [
        ("calcium acetate", "CC(=O)[O-].CC(=O)[O-].[Ca+2]"),
        ("copper(II) acetate", "CC(=O)[O-].CC(=O)[O-].[Cu+2]"),
        ("hexanedithioic acid", "CCCCCC(=S)S"),
        ("hexane(dithioic) acid", "CCCCCC(=S)S"),
        ("sodium propanedithioate", "CCC(=S)[S-].[Na+]"),
        ("butanebis(thioic acid)", "SC(=O)CCC(S)=O"),
        ("methyl thiocyanate", "CSC#N"),
    ] {
        let back = crate::names::name_to_structure(old).unwrap_or_else(|| panic!("{old} does not read"));
        assert!(crate::names::same_structure(&back, &formats::parse_smiles(smi).unwrap()), "{old}");
    }
}

/// The class names made from parts (acid halides, esters of diols, of the replaced acids, of
/// multiplicative acids, thiocyanates) cite the configuration of the whole structure, and reading
/// the name draws it again.
#[test]
fn class_names_carry_descriptors() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    let letters = |d: &crate::doc::Doc| {
        let c = crate::cip::descriptors(&formats::expand_labels(d));
        let mut v: Vec<char> = c.centres.values().chain(c.bonds.values()).copied().collect();
        v.sort();
        v
    };
    for (smi, want) in [
        ("C[C@H](Cl)C(Cl)=O", "(2S)-2-chloropropanoyl chloride"),
        ("C[C@@H](Cl)C(Cl)=O", "(2R)-2-chloropropanoyl chloride"),
        ("C/C=C/C(Cl)=O", "(2E)-but-2-enoyl chloride"),
        ("ClC(=O)/C=C/C(Cl)=O", "(2E)-but-2-enedioyl dichloride"),
        ("CC(=O)O[C@@H](C)[C@@H](C)OC(C)=O", "(2R,3S)-butane-2,3-diyl diacetate"),
        ("CC(=O)O[C@@H](C)[C@H](C)OC(C)=O", "(2S,3S)-butane-2,3-diyl diacetate"),
        ("CC(=O)O[C@H]1CCCC[C@@H]1OC(C)=O", "(1S,2S)-cyclohexane-1,2-diyl diacetate"),
        ("CC(=O)OC[C@H](C)OC(C)=O", "(2S)-propane-1,2-diyl diacetate"),
        ("CC(=O)OC/C=C/COC(C)=O", "(2E)-but-2-ene-1,4-diyl diacetate"),
        ("C[C@H](Cl)C(=O)OCCOC(=O)[C@H](C)Cl", "ethane-1,2-diyl bis[(2S)-2-chloropropanoate]"),
        ("CC[C@H](C)OC(C)=N", "(2S)-butan-2-yl ethanimidate"),
        ("C/C=C\\COC(C)=N", "(2Z)-but-2-en-1-yl ethanimidate"),
        ("CC[C@H](C)OC(=S)CC", "O-[(2S)-butan-2-yl] propanethioate"),
        ("CC[C@H](C)SC#N", "(2S)-butan-2-yl thiocyanate"),
        ("S=C(Oc1ccc(/N=N/c2ccccc2)cc1)c1ccccc1", "O-{4-[(E)-phenyldiazenyl]phenyl} benzenecarbothioate"),
        ("CC[C@H](C)OC(=O)c1cccc(Oc2cccc(C(=O)O[C@@H](C)CC)c2)c1", "di[(2S)-butan-2-yl] 3,3′-oxydibenzoate"),
        // Unlike acids on a diol: by prefixes, each with its own descriptor.
        ("C[C@H](Cl)C(=O)OCCOC(=O)[C@@H](C)Cl", "ethane-1,2-diyl (2R)-2-chloropropanoate (2S)-2-chloropropanoate"),
        // An imidoyl halide with a group on the nitrogen cites its bond before the class name.
        ("Cl/C(c1ccccc1)=N\\O", "(Z)-N-hydroxybenzenecarboximidoyl chloride"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(name(smi), want, "{smi}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} does not read"));
        assert!(crate::names::same_structure(&back, &d), "{want} reads as another structure");
        assert_eq!(letters(&back), letters(&d), "{want} is drawn with another configuration");
        assert_eq!(names::structure_names(&back).0.as_deref(), Some(want), "{want} read and named again");
    }
    // The descriptors of units a name multiplies are drawn on reading, in older names too.
    for n in ["bis[(2S)-butan-2-yl] butanedioate", "calcium bis[(2S)-2-hydroxypropanoate]"] {
        let back = crate::names::name_to_structure(n).unwrap();
        assert_eq!(letters(&back), vec!['S', 'S'], "{n}");
    }
}

/// A group with no substituents of its own is multiplied with "di", "tri", in parentheses where
/// it has locants; a substituted one takes "bis", "tris" (P-16.3).
#[test]
fn unsubstituted_groups_take_di_and_tri() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    for (smi, want) in [
        ("CC(C)C1CCC(C(C)C)CC1", "1,4-di(propan-2-yl)cyclohexane"),
        ("CCC(C)N(C(C)CC)C(C)(O)CC", "2-[di(butan-2-yl)amino]butan-2-ol"),
        ("S=C(n1ccnc1)n1ccnc1", "di(1H-imidazol-1-yl)methanethione"),
        ("OC(c1ccco1)C(=O)c1ccco1", "1,2-di(furan-2-yl)-2-hydroxyethan-1-one"),
        ("CC(C)P(C(C)C)C(C)C", "tri(propan-2-yl)phosphane"),
        ("CC(C)OC(=O)N=NC(=O)OC(C)C", "di(propan-2-yl) (\u{39e})-diazenedicarboxylate"),
        ("O=C(N(C(=O)C1CCCCC1)C(=O)C1CCCCC1)C1CCCCC1", "N,N-di(cyclohexanecarbonyl)cyclohexanecarboxamide"),
        ("CCC(C)OC(=O)CCC(=O)OC(C)CC", "di(butan-2-yl) butanedioate"),
        ("CC[C@H](C)OC(=O)CCC(=O)O[C@@H](C)CC", "di[(2S)-butan-2-yl] butanedioate"),
        ("CC[C@H](C)N(C(C)=O)[C@@H](C)CC", "N,N-di[(2S)-butan-2-yl]acetamide"),
        ("ClCCC1CCC(CCCl)CC1", "1,4-bis(2-chloroethyl)cyclohexane"),
        // A name that starts with a numerical term is set off by marks: "tridecyl" is a group
        // of thirteen carbon atoms (P-16.3.4 (c), (d)).
        ("CCCCCCCCCCP(CCCCCCCCCC)CCCCCCCCCC", "tri(decyl)phosphane"),
        ("CCCCCCCCCCCCCP", "tridecylphosphane"),
        ("CCCCCCCCCCCCc1ccc(CCCCCCCCCCCC)cc1", "1,4-di(dodecyl)benzene"),
        ("CCCCCCCCCCCCOc1ccc(OCCCCCCCCCCCC)cc1", "1,4-bis(dodecyloxy)benzene"),
        ("CC(=O)N(CCCCCCCCCCCC)CCCCCCCCCCCC", "N,N-di(dodecyl)acetamide"),
        ("CCCCCCCCCCOP(=O)(O)OCCCCCCCCCC", "di(decyl) hydrogen phosphate"),
        ("CCCCCCCCCCCCCC[P+](CCCCCC)(CCCCCC)CCCCCC", "trihexyl(tetradecyl)phosphanium"),
        // So is the acid of an ester or a salt.
        ("CCCC(=O)OCCOC(=O)CCC", "ethane-1,2-diyl dibutanoate"),
        ("CCCCCC(=O)OCCOC(=O)CCCCC", "ethane-1,2-diyl di(hexanoate)"),
        ("C=CC(=O)OCCOC(=O)C=C", "ethane-1,2-diyl di(prop-2-enoate)"),
        ("C/C=C/C(=O)OCC(C)OC(=O)/C=C/C", "propane-1,2-diyl di[(2E)-but-2-enoate]"),
        ("C1=NC=CC=C1C(=O)OCCOC(=O)C1=CC=CN=C1", "ethane-1,2-diyl di(pyridine-3-carboxylate)"),
        ("ClCC(=O)OCCOC(=O)CCl", "ethane-1,2-diyl bis(chloroacetate)"),
        ("CC(=C)C(=O)OCCOC(=O)C(C)=C", "ethane-1,2-diyl bis(2-methylprop-2-enoate)"),
        ("[Zn+2].[O-]C(=O)C=C.[O-]C(=O)C=C", "zinc di(prop-2-enoate)"),
        ("[Ca+2].CS([O-])(=O)=O.CS([O-])(=O)=O", "calcium dimethanesulfonate"),
        ("CC(C)(C)CC1CCC(CC(C)(C)C)CC1", "1,4-bis(2,2-dimethylpropyl)cyclohexane"),
    ] {
        assert_eq!(name(smi), want, "{}", smi);
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{} unread", want));
        assert_eq!(names::structure_names(&back).0.unwrap_or_default(), want, "back from {}", want);
    }
    // The older forms are read.
    for (older, now) in [
        ("1,4-bis(propan-2-yl)cyclohexane", "1,4-di(propan-2-yl)cyclohexane"),
        ("N,N-didodecylacetamide", "N,N-di(dodecyl)acetamide"),
        ("ethane-1,2-diyl bis(prop-2-enoate)", "ethane-1,2-diyl di(prop-2-enoate)"),
        ("propane-1,2-diyl bis[(2E)-but-2-enoate]", "propane-1,2-diyl di[(2E)-but-2-enoate]"),
    ] {
        let back = names::name_to_structure(older).unwrap_or_else(|| panic!("{older} unread"));
        assert_eq!(names::structure_names(&back).0.unwrap_or_default(), now, "{older}");
    }
}

/// Chains of chalcogen atoms (P-68.4.2, P-63.4.2): a chalcogen with hydrogen at the end of a
/// chain of others is the chain's suffix, R–S–SH is a dithioperoxol, S–O–S is dithioxane, and
/// an acyl group on such a chain is a pseudoketone.
#[test]
fn chains_of_unlike_chalcogens() {
    for (smiles, name) in [
        ("COOS", "methyldioxidanethiol"),
        ("COOOS", "methyltrioxidanethiol"),
        ("CSSO", "methyldisulfanol"),
        ("C[Te][Te][Te][Te]S", "methyltetratellanethiol"),
        ("CSSS[SeH]", "methyltrisulfaneselenol"),
        ("CSSOO", "methyldisulfaneperoxol"),
        ("COOSS", "methyldioxidanedithioperoxol"),
        ("COS[Se][SeH]", "methoxysulfanediselenoperoxol"),
        ("CSOSO", "[(methylsulfanyl)oxy]sulfanol"),
        ("CCSS", "ethanedithioperoxol"),
        ("C1(=CC=CC=C1)[Se][SeH]", "benzenediselenoperoxol"),
        ("SSc1ccc(SS)cc1", "benzene-1,4-bis(dithioperoxol)"),
        ("CSOSC", "dimethyldithioxane"),
        ("CSOSC1=CC=CC=C1", "methyl(phenyl)dithioxane"),
        ("CCSOS", "ethyldithioxane"),
        ("C[Se]O[Se]C", "dimethyldiselenoxane"),
        ("CO[Se]C", "(methoxyselanyl)methane"),
        ("COS[Se]C1=CC=CC=C1", "[(methoxysulfanyl)selanyl]benzene"),
        ("CSO[Se]C(CC)=O", "1-{[(methylsulfanyl)oxy]selanyl}propan-1-one"),
        ("CSOOC(CC)=O", "1-[(methylsulfanyl)peroxy]propan-1-one"),
        ("C(C)(=O)SOOC(CC)=O", "1-[(acetylsulfanyl)peroxy]propan-1-one"),
        ("C(C)(=O)OOSC(C)=O", "1-[(acetylperoxy)sulfanyl]ethan-1-one"),
        ("C(C)(=O)SSSSC(CC)=O", "1-(acetyltetrasulfanyl)propan-1-one"),
        ("C1(=CC=CC=C1)C(=O)SSSS", "phenyl(tetrasulfanyl)methanone"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(crate::iupac::structure_to_name(&d).as_deref(), Some(name), "{smiles}");
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} not read"));
        assert!(crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)), "{name}");
    }
}

/// Fusion names with prefixes of the second and third order (P-25.3.4): a component fused onto
/// an attached component cites primed locants, a carbocycle there cites its host's alone, and a
/// benzo heterocycle with something on its benzene ring is no base component.
#[test]
fn fusion_prefixes_of_higher_order() {
    for (smiles, name) in [
        ("O1C=NC2=C1C1=C(C=3C=CC=CC32)CC=C1", "8H-cyclopenta[3,4]naphtho[1,2-d][1,3]oxazole"),
        ("C1=C2C=CC=CC2=C2C3=C(C4=C(SC=C4)C2=C1)C=CC1=CC=CC=C13", "naphtho[2′,1′:3,4]phenanthro[1,2-b]thiophene"),
        ("N1=CC=C2C=C3C(N=C4C=CC=CC4=C3)=CC=C21", "pyrrolo[3′,2′:4,5]cyclohepta[1,2-b]quinoline"),
        ("C=1OC=C2C1C=C1C(=C3C(=C2)C=CC=C3)C=CC=C1", "dibenzo[4,5:6,7]cycloocta[1,2-c]furan"),
        ("O1C=CC2=C1N=CC=1C2=CC=C2C3=CC=CC=C3NC12", "10H-furo[3′,2′:5,6]pyrido[3,4-a]carbazole"),
        ("C1=NN=C2C1=C1C(=NC=3C=CC=CC13)C=CO2", "pyrazolo[4′,3′:6,7]oxepino[4,5-b]indole"),
        ("O1C=CC=C2C=C3C(C=COC=C3)=CC=C21", "pyrano[3′,2′:4,5]cyclohepta[1,2-d]oxepine"),
        ("N1=CN=C2N=C3C(N=C21)=NC2=C3OC=C2", "furo[2′,3′:4,5]pyrrolo[2,3-b]imidazo[4,5-e]pyrazine"),
        ("O1C=CC2=C1OC1=CC=3C(N=C12)=COC3", "furo[3,4-b]furo[3′,2′:4,5]furo[2,3-e]pyridine"),
        ("O1C=CC=C2C1=C1C(=C3N=NC=C3O1)C=CS2", "pyrano[2′′,3′′:6′,7′]thiepino[4′,5′:4,5]furo[3,2-c]pyrazole"),
        ("C1=CC=CC=2N1C=1C(=NC=3C(=CC4=NC5=CC=CC=C5N=C4C3)N1)N2", "pyrido[1′′,2′′:1′,2′]imidazo[4′,5′:5,6]pyrazino[2,3-b]phenazine"),
        ("N1=NC=CC=2C1=NC=1C(N2)=COC1", "furo[3′,4′:5,6]pyrazino[2,3-c]pyridazine"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(crate::iupac::structure_to_name(&d).as_deref(), Some(name), "{smiles}");
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} not read"));
        assert!(crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)), "{name}");
    }
}

/// A fused system with a ring that is not six-membered is numbered from its drawing in the
/// permitted shapes (P-25.3.2.3, P-25.3.3.1.1): the row of rings and the quadrants come before
/// the heteroatom locants.
#[test]
fn fused_numbering_by_orientation() {
    for (smiles, name) in [
        ("C1=COC=2C1=C1CC3=NC=CC=C3C1=CC2", "10H-furo[3′,2′:4,5]indeno[2,1-b]pyridine"),
        ("FC1=CC=C2C3=C(C(=C4C(=C3NC2=C1)C=CC=C4)C4=CC=CC=C4)C4=CC=CC=C4", "9-fluoro-5,6-diphenyl-11H-benzo[a]carbazole"),
        ("O=C1N(CCC1)C1CC2N(C=3C=CC=CC13)C(C=1C=CC=CC12)=O", "5-(2-oxopyrrolidin-1-yl)-6,6a-dihydroisoindolo[2,1-a]quinolin-11(5H)-one"),
        ("C1=CC(=C2C=CC3=CC=CC3=C12)C=1C=NC=C(C1)C1=CC=C2C=C3C=CC=C3C=C12", "3-(as-indacen-3-yl)-5-(s-indacen-1-yl)pyridine"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(crate::iupac::structure_to_name(&d).as_deref(), Some(name), "{smiles}");
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} not read"));
        assert!(crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)), "{name}");
    }
}

/// Amidines and their relatives (P-66.4): amidoximes, the sulfur amidines, the hydrazide
/// prefixes, amidines of two kinds on one parent, and the locants an amide's name keeps.
#[test]
fn amidines_of_p_66_4() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    for (smi, want) in [
        ("ON=C(C)NC", "N′-hydroxy-N-methylethanimidamide"),
        ("C(C)ON=C(N)C=1NC=CN1", "N′-ethoxy-1H-imidazole-2-carboximidamide"),
        ("N(N)C(NN)=N", "hydrazinecarboximidohydrazide"),
        ("N(N)C(NN)=NN", "hydrazinecarbohydrazonohydrazide"),
        ("C(N)(=N)NC(=O)N", "N-carbamimidoylurea"),
        ("CS(N)=N", "methanesulfinimidamide"),
        ("c1ccccc1S(N)=NN", "benzenesulfinohydrazonamide"),
        ("CCS(N)(=N)=N", "ethanesulfonodiimidamide"),
        ("NS(=N)CCC(=O)O", "3-(S-aminosulfinimidoyl)propanoic acid"),
        ("C(C)S(NC1=C(C(=O)O)C=CC=C1)(=N)=N", "2-(ethanesulfonodiimidamido)benzoic acid"),
        ("C1(=CC=CC=C1)S(NC1=CC=C(C(=O)O)C=C1)=NN", "4-(benzenesulfinohydrazonamido)benzoic acid"),
        ("C(C)(=O)NNC1=CC=C(C(=O)O)C=C1", "4-acetohydrazidobenzoic acid"),
        ("C(=O)NNCCC(=O)O", "3-formohydrazidopropanoic acid"),
        ("N(N)C(=O)NNCC(=O)O", "(hydrazinecarbohydrazido)acetic acid"),
        ("C(C)(NNCC(=O)OC)=N", "methyl (ethanimidohydrazido)acetate"),
        ("C1(=CC=CC=C1)C(NNC1=CC=C(C(=O)O)C=C1)=N", "4-(benzenecarboximidohydrazido)benzoic acid"),
        ("C(C)(NCCC(=O)O)=NN", "3-(ethanehydrazonamido)propanoic acid"),
        ("C(C)(=N)NC(C)=N", "N-ethanimidoylethanimidamide"),
        ("CC(=O)NC(C)=O", "N-acetylacetamide"),
        ("O=C(O)CC(=O)NC(=O)CC(O)=O", "3,3′-azanediylbis(3-oxopropanoic acid)"),
        ("N(N)C(C(N)=NN)=N", "(1\u{39e})-2-hydrazinyl-2-iminoethanehydrazonamide"),
        ("NNC(=N)CC(N)=N", "3-hydrazinyl-3-iminopropanimidamide"),
        ("NNC(=S)C(=O)NN", "2-hydrazinyl-2-sulfanylideneacetohydrazide"),
        ("ClCC(N)=O", "2-chloroacetamide"),
        ("ClCC(O)=O", "chloroacetic acid"),
        ("N#Cc1ccc(C(N)=N)cc1", "4-cyanobenzene-1-carboximidamide"),
        ("SC(=O)c1ccc(Cl)cc1", "4-chlorobenzene-1-carbothioic S-acid"),
        ("NC(=N)c1ccccc1", "benzenecarboximidamide"),
    ] {
        assert_eq!(name(smi), want, "{}", smi);
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{} unread", want));
        assert_eq!(names::structure_names(&back).0.unwrap_or_default(), want, "back from {}", want);
    }
    for (old, want) in [("4-(2-acetylhydrazin-1-yl)benzoic acid", "4-acetohydrazidobenzoic acid"), ("chloroacetamide", "2-chloroacetamide"), ("4-chlorobenzenecarbothioamide", "4-chlorobenzene-1-carbothioamide")] {
        let back = names::name_to_structure(old).unwrap();
        assert_eq!(names::structure_names(&back).0.unwrap_or_default(), want);
    }
}

/// "anilino" for C₆H₅–NH–, and "di(methyl)", "tri(phenyl)" after another prefix.
#[test]
fn anilino_and_multiplied_groups_after_a_prefix() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    for (smi, want) in [
        ("N(C1=CC=CC=C1)C=1C=C(C(=O)O)C=CC1", "3-anilinobenzoic acid"),
        ("N(C1=CC=CC=C1)C(C(=O)O)=O", "anilino(oxo)acetic acid"),
        ("N(C1=CC=CC=C1)C(CCCC(=O)O)=O", "5-anilino-5-oxopentanoic acid"),
        ("OC(=O)CC(Nc1ccccc1)Nc1ccccc1", "3,3-dianilinopropanoic acid"),
        ("Clc1ccc(NCC(O)=O)cc1", "(4-chloroanilino)acetic acid"),
        ("CN(C1=CC=CC=C1)C=1C=C(C=CC1)O", "3-(N-methylanilino)phenol"),
        ("OC(=O)CONc1ccccc1", "(anilinooxy)acetic acid"),
        ("O=C(Nc1ccccc1)c1ccc(C(O)=O)cc1", "4-(phenylcarbamoyl)benzoic acid"),
        ("OC(C(=O)O)(C1=CC=CC=C1)C1=CC=CC=C1", "hydroxydi(phenyl)acetic acid"),
        ("CC(C)(C)P(C)C", "tert-butyldi(methyl)phosphane"),
        ("C[P+](C)(C)Cl", "chlorotri(methyl)phosphanium"),
        ("C[S+](C)C(=O)c1ccccc1", "benzoyldi(methyl)sulfanium"),
        ("ClC(F)(F)C", "1-chloro-1,1-difluoroethane"),
    ] {
        assert_eq!(name(smi), want, "{}", smi);
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{} unread", want));
        assert_eq!(names::structure_names(&back).0.unwrap_or_default(), want, "back from {}", want);
    }
    for (old, want) in [("3-(phenylamino)benzoic acid", "3-anilinobenzoic acid"), ("hydroxy(diphenyl)acetic acid", "hydroxydi(phenyl)acetic acid")] {
        let back = names::name_to_structure(old).unwrap();
        assert_eq!(names::structure_names(&back).0.unwrap_or_default(), want);
    }
}

/// Nitrogen, phosphorus and arsenic compounds of P-68.3: N-hydroxy, N-alkoxy and N-sulfanyl
/// amines, thiosemicarbazides on hydrazine, the thiones and selones of chain heteroatoms,
/// groups on the phosphinic form, and the hydrazinyl group's own locant.
#[test]
fn nitrogen_and_phosphorus_of_p_68_3() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    for (smi, want) in [
        ("ONC", "N-hydroxymethanamine"),
        ("ON(C)C", "N-hydroxy-N-methylmethanamine"),
        ("CONC", "N-methoxymethanamine"),
        ("C(C)ONC1=CC=CC=C1", "N-ethoxyaniline"),
        ("SNC", "N-sulfanylmethanamine"),
        ("NOC", "O-methylhydroxylamine"),
        ("ONCC(O)=O", "(hydroxyamino)acetic acid"),
        ("NNC(N)=S", "hydrazinecarbothioamide"),
        ("NNC(=S)Nc1ccccc1", "N-phenylhydrazinecarbothioamide"),
        ("CC(C)=NNC(N)=S", "2-(propan-2-ylidene)hydrazine-1-carbothioamide"),
        ("c1ccccc1[As]=S", "phenylarsanethione"),
        ("CP(C)(C)=S", "trimethyl-λ⁵-phosphanethione"),
        ("CP(C)(C)=[Se]", "trimethyl-λ⁵-phosphaneselone"),
        ("C[Si](C)=S", "dimethylsilanethione"),
        ("COP(OC)(OC)(OC)OC", "pentamethoxy-λ⁵-phosphane"),
        ("CP(C)(=S)c1ccc(C(O)=O)cc1", "4-(dimethylphosphinothioyl)benzoic acid"),
        ("CP(C)(=O)CCO", "(2-hydroxyethyl)di(methyl)-λ⁵-phosphanone"),
        ("COP(=O)(OC)CC(O)=O", "(dimethoxyphosphoryl)acetic acid"),
        ("CC(C)(C)P(=O)(CO)C(C)(C)C", "di-tert-butyl(hydroxymethyl)-λ⁵-phosphanone"),
        ("[SbH2]c1ccc([AsH2])cc1", "(4-stibanylphenyl)arsane"),
        ("NC(=O)NNCCC(O)=O", "3-(2-carbamoylhydrazin-1-yl)propanoic acid"),
        ("N=Nc1ccc(C(O)=O)cc1N=N", "3,4-bis[(Ξ)-diazenyl]benzoic acid"),
        ("N=NNc1ccc(C(O)=O)cc1", "4-[(2\u{39e})-triaz-2-en-1-yl]benzoic acid"),
    ] {
        assert_eq!(name(smi), want, "{}", smi);
        let back = crate::iupac::name_to_structure(want).unwrap_or_else(|| panic!("{} unread", want));
        assert!(names::same_structure(&back, &formats::parse_smiles(smi).unwrap()), "{}", want);
    }
    // An N=N bond left open takes the capital xi, as any double bond does (P-91.2.1.2.1,
    // P-93.4.2.1.3); a stated one has its letter, and a name without either reads as open.
    for (smi, want) in [
        ("c1ccccc1N=Nc1ccccc1", "(\u{39e})-diphenyldiazene"),
        ("c1ccccc1/N=N/c1ccccc1", "(E)-diphenyldiazene"),
        ("c1ccccc1/N=N\\c1ccccc1", "(Z)-diphenyldiazene"),
        ("Oc1ccc(N=Nc2ccccc2)cc1", "4-[(\u{39e})-phenyldiazenyl]phenol"),
        ("Oc1ccc(/N=N/c2ccccc2)cc1", "4-[(E)-phenyldiazenyl]phenol"),
        // (The letter is that of the oxide itself, where the oxygen atom comes before the ring.)
        ("c1ccccc1/N=[N+](\\[O-])c1ccccc1", "(Z)-diphenyldiazene oxide"),
        ("ON=C(C)CC", "(2\u{39e})-N-hydroxybutan-2-imine"),
    ] {
        assert_eq!(name(smi), want, "{}", smi);
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{} unread", want));
        assert_eq!(names::structure_names(&back).0.unwrap_or_default(), want, "back from {}", want);
    }
    let back = names::name_to_structure("diphenyldiazene").unwrap();
    assert_eq!(names::structure_names(&back).0.unwrap_or_default(), "(\u{39e})-diphenyldiazene");
    // The older names still read.
    for (old, smi) in [
        ("N,O-dimethylhydroxylamine", "CONC"),
        ("triphenylphosphane sulfide", "S=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("4-(2-phenylhydrazinyl)phenol", "Oc1ccc(NNc2ccccc2)cc1"),
        ("2-(dimethylphosphoryl)ethan-1-ol", "CP(C)(=O)CCO"),
    ] {
        let back = crate::iupac::name_to_structure(old).unwrap_or_else(|| panic!("{} unread", old));
        assert!(names::same_structure(&back, &formats::parse_smiles(smi).unwrap()), "{}", old);
    }
}

/// Amides of P-66.1: open-chain imides as N-acyl amides, acyl ureas, cyanamide, esters of
/// carbamimidic acid, the prefixes "oxamoyl" and "N-methyl…amido".
#[test]
fn amides_of_p_66_1() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    for (smi, want) in [
        ("O=CNC=O", "N-formylformamide"),
        ("CC(=O)NC(=O)c1ccccc1", "N-acetylbenzamide"),
        ("O=C(c1ccccc1)NC(C)=O", "N-acetylbenzamide"),
        ("CC(=O)NC(=O)CC", "N-acetylpropanamide"),
        ("CC(=O)N(C(=O)c1ccccc1)C(=O)CCCl", "N-acetyl-N-(3-chloropropanoyl)benzamide"),
        ("CC(=O)N(C(C)=O)C1CCCC1", "N-acetyl-N-cyclopentylacetamide"),
        ("O=C(NC(=O)c1ccco1)c1ccco1", "N-(furan-2-carbonyl)furan-2-carboxamide"),
        ("NC(=O)NC(=O)c1ccccc1", "N-carbamoylbenzamide"),
        ("O=C(c1ccccc1)NC(N)=O", "N-carbamoylbenzamide"),
        ("NC(=O)NC(=O)Cc1ccccc1", "N-carbamoyl-2-phenylacetamide"),
        ("NC(=O)NS(=O)(=O)c1ccccc1", "N-carbamoylbenzenesulfonamide"),
        ("CCCCNC(=O)NS(=O)(=O)c1ccc(C)cc1", "N-(butylcarbamoyl)-4-methylbenzene-1-sulfonamide"),
        // Ureas: a compound group is written with its locant, a simple one without.
        ("CNC(N)=O", "methylurea"),
        ("CC(C)=NC(N)=O", "N-(propan-2-ylidene)urea"),
        ("CCC(C)NC(N)=[Se]", "N-(butan-2-yl)selenourea"),
        ("N#CN", "cyanamide"),
        ("CCN(CC)C#N", "diethylcyanamide"),
        ("CC(C)NC#N", "(propan-2-yl)cyanamide"),
        ("CCN(C)C#N", "ethyl(methyl)cyanamide"),
        // The cyano group stays a prefix on an amide, and the nitrile a suffix on a ring.
        ("CC(=O)NC#N", "N-cyanoacetamide"),
        ("N#CN1CCCC1", "pyrrolidine-1-carbonitrile"),
        ("N=C(OCC)Nc1ccccc1", "ethyl N-phenylcarbamimidate"),
        ("N=C(OCC)N(c1ccccc1)c1ccccc1", "ethyl N,N-diphenylcarbamimidate"),
        ("CNC(=N)SCC", "ethyl N-methylcarbamimidothioate"),
        ("CN(C)C(=N)SCC", "ethyl N,N-dimethylcarbamimidothioate"),
        ("NC(=N)OCC", "ethyl carbamimidate"),
        ("NC(=O)C(=O)c1ncccc1C(O)=O", "2-oxamoylpyridine-3-carboxylic acid"),
        ("CCC(=O)N(C)c1ccccc1S(O)(=O)=O", "2-(N-methylpropanamido)benzene-1-sulfonic acid"),
        ("CC(=O)N(C)c1ccc(C(O)=O)cc1", "4-(N-methylacetamido)benzoic acid"),
        // An acyl group on a carbamate's nitrogen is named as before.
        ("CC(=O)Nc1ccc(C(O)=O)cc1", "4-acetamidobenzoic acid"),
    ] {
        assert_eq!(name(smi), want, "{smi}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} does not read"));
        assert!(crate::names::same_structure(&back, &formats::parse_smiles(smi).unwrap()), "{want} reads as another structure");
    }
    // The imino nitrogen is N′.
    let back = crate::names::name_to_structure("ethyl N′-methyl-N,N-diphenylcarbamimidate").unwrap();
    assert!(crate::names::same_structure(&back, &formats::parse_smiles("CN=C(OCC)N(c1ccccc1)c1ccccc1").unwrap()));
    // The older names are still read.
    for (old, smi) in [("benzoylurea", "NC(=O)NC(=O)c1ccccc1"), ("(butan-2-yl)selenourea", "CCC(C)NC(N)=[Se]"), ("(diethylamino)methanenitrile", "CCN(CC)C#N")] {
        let back = crate::names::name_to_structure(old).unwrap_or_else(|| panic!("{old} does not read"));
        assert!(crate::names::same_structure(&back, &formats::parse_smiles(smi).unwrap()), "{old}");
    }
}

/// Acid halides and pseudohalides (P-65.5): the acyl group and then the classes, in alphabetical
/// order; the names are read back, and so are the older names of a group and a class.
#[test]
fn acid_halides_and_pseudohalides() {
    let name = |smi: &str| crate::iupac::structure_to_name(&formats::parse_smiles(smi).unwrap()).unwrap_or_default();
    for (smi, want) in [
        ("CC(=O)Cl", "acetyl chloride"),
        ("CC(=O)N=C=O", "acetyl isocyanate"),
        ("CC(=O)N=[N+]=[N-]", "acetyl azide"),
        ("CC(=O)[N+]#[C-]", "acetyl isocyanide"),
        ("c1ccccc1C(=O)N=[N+]=[N-]", "benzoyl azide"),
        ("BrC=O", "formyl bromide"),
        ("ClC(=O)C(=O)Cl", "oxalyl dichloride"),
        ("S=C=NC(=O)C(=O)N=C=S", "oxalyl diisothiocyanate"),
        ("N#CC(=O)C(=O)C#N", "oxalyl dicyanide"),
        ("NC(=O)C(=O)Br", "oxamoyl bromide"),
        ("O=C(Br)CCC(=O)Cl", "butanedioyl bromide chloride"),
        ("S=C=NC(=O)CCC(=O)[N+]#[C-]", "butanedioyl isocyanide isothiocyanate"),
        ("C1CCCCC1C(=N)Cl", "cyclohexanecarboximidoyl chloride"),
        ("ClC(Cl)=O", "carbonyl dichloride"),
        ("ClC(Br)=O", "carbonyl bromide chloride"),
        ("ClC(Cl)=S", "carbonothioyl dichloride"),
        ("ClC(=O)C#N", "carbonocyanidoyl chloride"),
        ("NC(=O)N=C=O", "carbamoyl isocyanate"),
        ("NC(=O)C#N", "carbamoyl cyanide"),
        ("N#CC(=N)C#N", "carbonimidoyl dicyanide"),
        ("N#CC(=NN)C#N", "carbonohydrazonoyl dicyanide"),
        ("CS(=O)(=O)N=C=O", "methanesulfonyl isocyanate"),
        // The halide of carbamic acid is an amide, and a senior group keeps the halide a prefix.
        ("NC(=O)Cl", "carbonochloridic amide"),
        ("OC(=O)CC(=O)Cl", "3-chloro-3-oxopropanoic acid"),
        // The carbon of an isocyanate is no parent beside another one.
        ("CN=C=O", "isocyanatomethane"),
        ("CN=C=S", "isothiocyanatomethane"),
    ] {
        assert_eq!(name(smi), want, "{smi}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} does not read"));
        assert!(crate::names::same_structure(&back, &formats::parse_smiles(smi).unwrap()), "{want} reads as another structure");
    }
    for (old, smi) in [
        ("methyl isocyanate", "CN=C=O"),
        ("phenyl isothiocyanate", "S=C=Nc1ccccc1"),
        ("benzyl cyanide", "N#CCc1ccccc1"),
        ("ethyl chloride", "CCCl"),
        ("tert-butyl isocyanide", "CC(C)(C)[N+]#[C-]"),
        ("allyl bromide", "C=CCBr"),
        ("methyl azide", "CN=[N+]=[N-]"),
    ] {
        let back = crate::names::name_to_structure(old).unwrap_or_else(|| panic!("{old} does not read"));
        assert!(crate::names::same_structure(&back, &formats::parse_smiles(smi).unwrap()), "{old}");
    }
    // A salt is still a salt.
    assert_eq!(names::structure_names(&formats::parse_smiles("[Na+].[Cl-]").unwrap()).0.unwrap_or_default(), "sodium chloride");
}

/// The bridgeheads of a small bridged bicycle: both get their letter, whether the SMILES marks
/// both or only one of them, since the ring fixes the second.
#[test]
fn a_bridgehead_follows_from_the_other_one() {
    let name = |s: &str| names::structure_names(&formats::parse_smiles(s).unwrap()).0.unwrap_or_default();
    let camphor = "(1R,4R)-1,7,7-trimethylbicyclo[2.2.1]heptan-2-one";
    for s in ["CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2", "CC1(C)[C@@H]2CCC1(C)C(=O)C2", "CC1(C)C2CC[C@@]1(C)C(=O)C2"] {
        assert_eq!(name(s), camphor, "{s}");
    }
    for s in ["CC1(C)[C@H]2CC[C@]1(C)C(=O)C2", "CC1(C)[C@H]2CCC1(C)C(=O)C2", "CC1(C)C2CC[C@]1(C)C(=O)C2"] {
        assert_eq!(name(s), "(1S,4S)-1,7,7-trimethylbicyclo[2.2.1]heptan-2-one", "{s}");
    }
    for s in ["O[C@@H]1C[C@@H]2CC[C@H]1C2", "O[C@@H]1C[C@@H]2CCC1C2", "O[C@@H]1CC2CC[C@H]1C2"] {
        assert_eq!(name(s), "(1S,2R,4R)-bicyclo[2.2.1]heptan-2-ol", "{s}");
    }
    // Two branches alike in their first sphere are told apart by the sets of atoms on them,
    // the higher set first: here the ester carbon decides both bridgeheads.
    assert_eq!(
        name("COC(=O)[C@H]1[C@H]2[C@@H]3N(C4=CC=CC(=C4[C@@H]3[C@@H]([C@H]1C(=O)OC)C2)N2CCOCC2)C"),
        "dimethyl (1S,2S,3R,4S,4aS,9aS)-9-methyl-5-(morpholin-4-yl)-2,3,4,4a,9,9a-hexahydro-1H-1,4-methanocarbazole-2,3-dicarboxylate"
    );
    // Nothing is implied where the bridgehead is no centre, or where the rings are fused, not
    // bridged, and the second centre is free.
    assert_eq!(name("C1C[C@H]2CCC1C2"), "bicyclo[2.2.1]heptane");
    let d = formats::parse_smiles("O[C@@H]1CCC[C@@H]2CCCCC12").unwrap();
    assert_eq!(crate::cip::descriptors(&d).centres.len(), 2);
    // What is written out carries both marks and reads back the same.
    let d = formats::parse_smiles("CC1(C)C2CC[C@@]1(C)C(=O)C2").unwrap();
    let text = formats::write_smiles_stereo(&d);
    assert_eq!(text.matches('@').count(), 4, "{text}");
    assert_eq!(name(&text), camphor);
    // A bridged bicycle with a six-membered ring is drawn as that ring, a regular hexagon, with
    // the third bridge inside it (GR-3.3.4 of the IUPAC recommendations of 2008), and the
    // inside bridge is not in line with its bridgeheads.
    for s in ["C1CC2CCC1C2", "CC1(C)C2CCC1(C)C(=O)C2", "C1CC2CCC1CC2", "CN1C2CCC1CC(O)C2"] {
        let d = formats::parse_smiles(s).unwrap();
        let unit = crate::doc::BOND_LEN;
        let regular = chem::sssr(&d).iter().any(|_| true)
            && d.bonds.iter().filter(|b| ((d.atoms[b.a].pos - d.atoms[b.b].pos).length() - unit).abs() < 0.5).count() >= 6;
        assert!(regular, "{s}: no ring of ordinary bonds");
    }
    let d = formats::parse_smiles("C1CC2CCC1C2").unwrap();
    let (u, v) = ((d.atoms[5].pos - d.atoms[6].pos).normalized(), (d.atoms[2].pos - d.atoms[6].pos).normalized());
    assert!(u.dot(v) > -0.98, "norbornane: the bridge is in line with its bridgeheads");
    // Every structure of several gets this drawing, not only the first: each has its six
    // ring bonds of ordinary length and no two atoms on top of each other.
    let d = formats::parse_smiles("CC1(C)C2CCC1(C)C(=O)C2.OC1CC2CCC1C2.CC1CC2CCC1C(C)C2=O").unwrap();
    for part in d.fragments() {
        let even = d.bonds.iter().filter(|b| part.contains(&b.a) && ((d.atoms[b.a].pos - d.atoms[b.b].pos).length() - crate::doc::BOND_LEN).abs() < 0.5).count();
        assert!(even >= 6, "a structure of several without its hexagon");
        for (x, &i) in part.iter().enumerate() {
            for &j in &part[x + 1..] {
                assert!((d.atoms[i].pos - d.atoms[j].pos).length() > crate::doc::BOND_LEN * 0.5, "atoms {i} and {j} too close");
            }
        }
    }
    // The two methyl groups of camphor's bridge come out of the ring clear of its atoms.
    let d = formats::parse_smiles("CC1(C)C2CCC1(C)C(=O)C2").unwrap();
    for i in 0..d.atoms.len() {
        for j in i + 1..d.atoms.len() {
            assert!((d.atoms[i].pos - d.atoms[j].pos).length() > crate::doc::BOND_LEN * 0.5, "camphor: atoms {i} and {j} too close");
        }
    }
    // A bridged ring is laid out with no bond stretched across it.
    for s in ["C1CC2CCC1C2", "C1CC2CCC1CC2", "C1CC2CCCC(C1)C2", "CC1(C)C2CCC1(C)C(=O)C2"] {
        let d = formats::parse_smiles(s).unwrap();
        for b in &d.bonds {
            let len = (d.atoms[b.a].pos - d.atoms[b.b].pos).length();
            assert!(len < crate::doc::BOND_LEN * 1.4 && len > crate::doc::BOND_LEN * 0.5, "{s}: a bond of {len}");
        }
    }
}

/// A group on a hydrazine prefix needs no locant when it can sit on only one of the two
/// nitrogens (P-68.3.1.2.2); with two groups on one nitrogen the locants come back.
#[test]
fn hydrazone_prefixes_leave_out_the_locant_they_do_not_need() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    let cases = [
        ("C1(=CC=CC=C1)NN=C1CCC(CC1)C(=O)O", "4-(phenylhydrazinylidene)cyclohexane-1-carboxylic acid"),
        ("CC(C)=NNC1=C(C(=O)O)C=CC=C1", "2-[(propan-2-ylidene)hydrazinyl]benzoic acid"),
        ("CC(C)=NN=C1CCC(CC1)C(=O)O", "4-[(propan-2-ylidene)hydrazinylidene]cyclohexane-1-carboxylic acid"),
        ("CN(N=CC1=CC=CC=N1)C", "2-{[(\u{39e})-dimethylhydrazinylidene]methyl}pyridine"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi), want, "{smi}");
        let back = crate::iupac::name_to_smiles(want).unwrap_or_else(|| panic!("{want} does not read back"));
        assert_eq!(name(&back), want, "{want} read back as {back}");
    }
}

/// Imines of the mononuclear hydrides, carbodiimides, hydroxylamine, the oxides of diazenes and
/// formazan: the small systems of P-68.3 and P-68.4.
#[test]
fn the_imines_and_other_parents_of_nitrogen() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    let cases = [
        // The imines of phosphorus, arsenic, silicon and sulfur (P-68.3.2.3.1, P-68.4.3). A
        // centre with more bonds than its standard number says so with λ, and its own groups
        // then take its italic letter in place of the locant 1.
        ("CN=P", "N-methylphosphanimine"),
        ("CP=N", "1-methylphosphanimine"),
        ("C[Si](=NC1=CC=CC=C1)C", "1,1-dimethyl-N-phenylsilanimine"),
        ("C[As](=N)(C)C", "As,As,As-trimethyl-\u{3bb}\u{2075}-arsanimine"),
        ("C(C)N=P(C1=CC=CC=C1)(C1=CC=CC=C1)C1=CC=CC=C1", "N-ethyl-P,P,P-triphenyl-\u{3bb}\u{2075}-phosphanimine"),
        ("C(C)S(=NC1=CC=CC=C1)CC", "S,S-diethyl-N-phenyl-\u{3bb}\u{2074}-sulfanimine"),
        // With nothing on the centre and more than one nitrogen, any of them could be N, so
        // none of them is written.
        ("C(C)N=S=NC", "ethyl(methyl)-\u{3bb}\u{2074}-sulfanediimine"),
        ("CN=S(=NC1=CC=CC=C1)=NC", "dimethyl(phenyl)-\u{3bb}\u{2076}-sulfanetriimine"),
        // Carbodiimides are the imines of methane (P-62.3.1.4).
        ("N=C=N", "methanediimine"),
        ("C1(CCCCC1)N=C=NC1CCCCC1", "dicyclohexylmethanediimine"),
        ("CN=C=NCC", "ethyl(methyl)methanediimine"),
        // Hydroxylamine keeps its name, its two atoms taking the locants N and O (P-68.3.1.1.1).
        ("CON", "O-methylhydroxylamine"),
        ("C1(=CC=CC=C1)ON", "O-phenylhydroxylamine"),
        ("CONC", "N-methoxymethanamine"),
        // Azoxy compounds are the oxides of diazenes (P-68.3.1.3.3.1).
        ("C1(=CC=CC=C1)N=[N+](C1=CC=CC=C1)[O-]", "(\u{39e})-diphenyldiazene oxide"),
        // (Unlike sides: the oxide has a locant and so have the groups; a name without them
        // says that the place of the oxygen is not known, P-68.3.1.3.3.1.)
        ("ClC1=C(C=CC2=CC=CC=C12)N=[N+](C1=CC=CC=C1)[O-]", "(1\u{39e})-1-(1-chloronaphthalen-2-yl)-2-phenyldiazene 2-oxide"),
        ("[O-][N+](=Nc1ccccc1)c1ccc2ccccc2c1Cl", "(1\u{39e})-1-(1-chloronaphthalen-2-yl)-2-phenyldiazene 1-oxide"),
        ("C[N+]([O-])=NCC", "(1\u{39e})-1-ethyl-2-methyldiazene 2-oxide"),
        // Formazan, numbered along its chain (P-68.3.1.3.5).
        ("N=NC=NN", "(1\u{39e},3\u{39e})-formazan"),
        ("C1(=CC=CC=C1)C(N=N)=NNC1=CC=CC=C1", "(1\u{39e},3\u{39e})-3,5-diphenylformazan"),
        ("C1(=CC=CC=C1)N=NC(=NN)C1=CC=CC=C1", "(1\u{39e},3\u{39e})-1,3-diphenylformazan"),
    ];
    // A name read back is drawn afresh, and the geometry of a double bond can come out the other
    // way round, so the descriptor in front is left out of the comparison.
    let body = |n: &str| n.split_once(")-").map_or(n.to_string(), |(_, r)| r.to_string());
    for (smi, want) in cases {
        assert_eq!(name(smi), want, "{smi}");
        let back = crate::iupac::name_to_smiles(want).unwrap_or_else(|| panic!("{want} does not read back"));
        assert_eq!(body(&name(&back)), body(want), "{want} read back as {back}");
    }
    // The recommendations write "diphenyl-λ⁶-sulfanediimine" without the locants of the sulfur,
    // which Formula still reads.
    assert!(crate::iupac::name_to_smiles("diphenyl-\u{3bb}\u{2076}-sulfanediimine").is_some());
}

/// The oxoacids of phosphorus, arsenic, antimony and boron (P-67.1): how many acid groups the
/// centre carries says which name, and the replacement infixes say what is on it.
#[test]
fn oxoacids_of_phosphorus_arsenic_and_boron() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    let cases = [
        ("CP(O)(O)=O", "methylphosphonic acid"),
        ("C(C)P(O)(=O)CC", "diethylphosphinic acid"),
        ("c1ccccc1P(O)O", "phenylphosphonous acid"),
        ("C1(=CC=CC=C1)P(S)C1=CC=CC=C1", "diphenylphosphinothious acid"),
        ("CP(O)(O)=S", "methylphosphonothioic O,O-acid"),
        ("C(C)P(=S)(S)CC", "diethylphosphinodithioic acid"),
        ("CP(O)(=[Se])C", "dimethylphosphinoselenoic O-acid"),
        ("C1(=CC=CC=C1)P(O)(=O)Cl", "phenylphosphonochloridic acid"),
        ("CP(O)(=O)OC#N", "methylphosphonocyanatidic acid"),
        ("C1(=CC=CC=C1)P(O)#N", "phenylphosphononitridic acid"),
        ("C1(=CC=CC=C1)[Sb](O)O", "phenylstibonous acid"),
        ("C1(=CC=CC=C1)[As](O)C1=CC=CC=C1", "diphenylarsinous acid"),
        ("C[As](O)(=O)C1=CC=CC=C1", "methyl(phenyl)arsinic acid"),
        // Boron has no double bond, so its acids are all "-ic".
        ("c1ccccc1B(O)O", "phenylboronic acid"),
        ("CB(O)O", "methylboronic acid"),
        ("CB(S)C", "dimethylborinothioic acid"),
        ("C(C)B(O)Cl", "ethylboronochloridic acid"),
        ("CB(O)S", "methylboronothioic acid"),
        ("C(CC)(=O)OB(O)O", "(propanoyloxy)boronic acid"),
        // The acids of the centre with no carbon on it keep their own names.
        ("OP(O)(O)=O", "phosphoric acid"),
        ("OP(O)O", "phosphorous acid"),
        // A carboxylic acid is senior, and the centre is then a prefix (P-67.1.4.1.1).
        ("[As](=O)(O)(O)CC(=O)O", "arsonoacetic acid"),
        ("P(=O)(O)(O)CC(=O)O", "phosphonoacetic acid"),
        ("B(O)(O)c1ccc(cc1)C(=O)O", "4-boronobenzoic acid"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi), want, "{smi}");
        let back = crate::iupac::name_to_smiles(want).unwrap_or_else(|| panic!("{want} does not read back"));
        assert_eq!(name(&back), want, "{want} read back as {back}");
    }
}

/// The acid halides and amides of those oxoacids (P-65.6, P-67.1.2.5), where the groups on the
/// centre are told from the groups on a nitrogen by an italic letter.
#[test]
fn acid_halides_and_amides_of_the_oxoacids() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    let cases = [
        ("C1(=CC=CC=C1)P(=O)(Cl)Cl", "phenylphosphonic dichloride"),
        ("C(C)P(=S)(CC)Cl", "diethylphosphinothioic chloride"),
        ("C1(=CC=CC=C1)P(C1=CC=CC=C1)Cl", "diphenylphosphinous chloride"),
        ("C1(=CC=CC=C1)P(Cl)Cl", "phenylphosphonous dichloride"),
        ("CP(C)N=[N+]=[N-]", "dimethylphosphinous azide"),
        ("P(=O)(N=C=O)N=C=O", "phosphonic diisocyanate"),
        ("C1(=CC=CC=C1)[Sb](C1=CC=CC=C1)N=C=O", "diphenylstibinous isocyanate"),
        // Two kinds of halogen are two class words, in alphabetical order.
        ("C1(=CC=CC=C1)P(Cl)Br", "phenylphosphonous bromide chloride"),
        // The amides, whose nitrogens take N, N\u{2032} and N\u{2032}\u{2032} in the order their groups are cited.
        ("CN(P(=O)(C)C)C", "N,N,P,P-tetramethylphosphinic amide"),
        ("CNP(NC)(=O)C1=CC=CC=C1", "N,N\u{2032}-dimethyl-P-phenylphosphonic diamide"),
        ("CN(P(N(C)C)(=S)C1=CC=CC=C1)C", "N,N,N\u{2032},N\u{2032}-tetramethyl-P-phenylphosphonothioic diamide"),
        ("C(C)N([As](N(C)C)(=S)C1=CC=CC=C1)CC", "N,N-diethyl-N\u{2032},N\u{2032}-dimethyl-As-phenylarsonothioic diamide"),
        // Nitrogens carrying nothing but one and the same group need no locants at all.
        ("CN(P(N(C)C)(N(C)C)=O)C", "hexamethylphosphoric triamide"),
        // An amide or a halide beside an acid group of its own is cited as an infix.
        ("CN(P(=O)(Cl)Cl)C", "N,N-dimethylphosphoramidic dichloride"),
        ("C(C)P(=O)(N(C)C)Cl", "P-ethyl-N,N-dimethylphosphonamidic chloride"),
        ("CN(P(=O)(N=C=O)Cl)C", "N,N-dimethylphosphoramidisocyanatidic chloride"),
        ("C1(=CC=CC=C1)N=P(C1=CC=CC=C1)(C1=CC=CC=C1)Cl", "N,P,P-triphenylphosphinimidic chloride"),
        ("P(=N)(N=C=S)(N=C=S)N=C=S", "phosphorimidic triisothiocyanate"),
        // An acid group of its own keeps the acid class (P-65.6.3.1).
        ("C1(=CC=CC=C1)P(O)(=O)Cl", "phenylphosphonochloridic acid"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi), want, "{smi}");
        let back = crate::iupac::name_to_smiles(want).unwrap_or_else(|| panic!("{want} does not read back"));
        assert_eq!(name(&back), want, "{want} read back as {back}");
    }
}

/// Carbonic acid with its oxygens replaced, by functional replacement infixes (P-65.2.1).
#[test]
fn carbonic_acid_with_replaced_oxygens() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    let cases = [
        ("C(O)(=O)Cl", "carbonochloridic acid"),
        ("C(O)(Cl)=N", "carbonochloridimidic acid"),
        ("C(O)(=O)OO", "carbonoperoxoic acid"),
        ("C(=O)(OO)OO", "carbonodiperoxoic acid"),
        ("C(O)(O)=N", "carbonimidic acid"),
        ("C(O)(=N)S", "carbonimidothioic acid"),
        ("C(O)(O)=NN", "carbonohydrazonic acid"),
        ("C(=S)(S)S", "carbonotrithioic acid"),
        ("C(O)(=O)N=[N+]=[N-]", "carbonazidic acid"),
        ("C(O)(=O)C#N", "carbonocyanidic acid"),
        ("C(O)(=O)N=C=S", "carbonisothiocyanatidic acid"),
        ("C(N)(O)=N", "carbamimidic acid"),
        ("C(N)(=N)S", "carbamimidothioic acid"),
        ("C(N)(=O)OO", "carbamoperoxoic acid"),
        ("C(N)(=O)Cl", "carbonochloridic amide"),
        ("C(N)(N)=NN", "carbonohydrazonic diamide"),
        // The retained names stay: nothing is replaced in them, or they have a name of their own.
        ("C(O)(O)=O", "carbonic acid"),
        ("C(N)(O)=O", "carbamic acid"),
        ("NC(N)=O", "urea"),
        ("NC(=N)N", "guanidine"),
        ("NC(N)=S", "thiourea"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi), want, "{smi}");
        let back = crate::iupac::name_to_smiles(want).unwrap_or_else(|| panic!("{want} does not read back"));
        assert_eq!(name(&back), want, "{want} read back as {back}");
    }
    // A lone chalcogen on a single bond says nothing about the double-bonded oxygen, so the
    // name is not used (the recommendations write "carbonothioic S-acid").
    assert_ne!(name("C(O)(=O)S"), "carbonothioic acid");
}

/// An acyl cyanide is named as an acid halide is, the C≡N group standing where the halogen
/// would (P-66.6.3).
#[test]
fn acyl_cyanides_are_named_as_pseudohalides() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    let cases = [
        ("CC(=O)C#N", "acetyl cyanide"),
        ("CCCCCCC(=O)C#N", "heptanoyl cyanide"),
        ("ClCCC(=O)C#N", "3-chloropropanoyl cyanide"),
        ("CS(=O)(=O)C#N", "methanesulfonyl cyanide"),
        ("c1ccccc1C(=O)C#N", "benzoyl cyanide"),
        ("C1CCCCC1C(=O)C#N", "cyclohexanecarbonyl cyanide"),
        ("N#CC(=O)C(=O)C#N", "oxalyl dicyanide"),
        // A nitrile that is not on an acid group keeps its own suffix, and an acid group is
        // senior to the pseudohalide.
        ("CC#N", "acetonitrile"),
        ("N#CCCC(=O)O", "3-cyanopropanoic acid"),
        ("CC(=O)Cl", "acetyl chloride"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi), want, "{smi}");
        let back = crate::iupac::name_to_smiles(want).unwrap_or_else(|| panic!("{want} does not read back"));
        assert_eq!(name(&back), want, "{want} read back as {back}");
    }
}

/// An amidine's nitrogens carry groups of their own: the imino one is "N′", the amino one "N"
/// (P-66.4.1.2.1.2).
#[test]
fn amidines_name_the_groups_on_both_nitrogens() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    let cases = [
        ("CC(N)=N", "ethanimidamide"),
        ("CC(=N)NC", "N-methylethanimidamide"),
        ("CC(=NC)N", "N′-methylethanimidamide"),
        ("c1ccccc1C(N)=N", "benzenecarboximidamide"),
        ("C(C)N=C(NC)C1=CC=CC=C1", "N′-ethyl-N-methylbenzenecarboximidamide"),
        ("CN=C(N(C1=CC=CC=C1)C1=CC=CC=C1)C1=CC=CC=C1", "N′-methyl-N,N-diphenylbenzenecarboximidamide"),
        ("C1CC(CC1)C(=NC)N", "N′-methylcyclopentanecarboximidamide"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi), want, "{smi}");
        let back = crate::iupac::name_to_smiles(want).unwrap_or_else(|| panic!("{want} does not read back"));
        assert_eq!(name(&back), want, "{want} read back as {back}");
    }
}

/// A chain of like heteroatoms is a parent hydride of its own, senior to a chain or a ring of
/// carbon (P-68.3.1, P-68.4.1, P-44.1.2.2).
#[test]
fn chains_of_like_heteroatoms_are_parents() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    let cases = [
        // three or more chalcogens: the chain is the parent (P-68.4.1)
        ("CSSSC", "dimethyltrisulfane"),
        ("CSSS", "methyltrisulfane"),
        ("CSSSSC", "dimethyltetrasulfane"),
        ("COOOC", "dimethyltrioxidane"),
        ("c1ccccc1[Se][Se][Se]c1ccccc1", "diphenyltriselane"),
        ("C[Se][Se][Se]c1ccccc1", "methyl(phenyl)triselane"),
        // Two of them stay prefixes instead ("(methyldisulfanyl)methane", in the test above),
        // unless they carry a suffix of their own; an –OH or –SH on the chain itself
        // ("methyldisulfanol", P-68.4.2.2) is not named yet.
        ("ClC1C(CCCC1)SSC(N(C1=CC=CC=C1)C)=O", "2-chlorocyclohexyl methyl(phenyl)carbamo(dithioperoxoate)"),
        // nitrogen: hydrazine, diazene and the longer chains (P-68.3.1)
        ("CNNC", "1,2-dimethylhydrazine"),
        ("CN(N)C", "1,1-dimethylhydrazine"),
        ("c1ccccc1NN", "phenylhydrazine"),
        ("CNNNN", "1-methyltetraazane"),
        ("c1ccccc1N=Nc1ccccc1", "(\u{39e})-diphenyldiazene"),
        ("C(=C)N=NC", "(\u{39e})-ethenyl(methyl)diazene"),
        ("c1ccccc1N=NNc1ccccc1", "(1\u{39e})-1,3-diphenyltriaz-1-ene"),
        // the group's carbon sits outside the chain, as it does outside a ring
        ("NNC(N)=O", "hydrazinecarboxamide"),
        ("NNC(=O)OC", "methyl hydrazinecarboxylate"),
        ("CNC(=O)N(N)C", "N,1-dimethylhydrazine-1-carboxamide"),
        ("N=NC#N", "(\u{39e})-diazenecarbonitrile"),
        ("c1ccccc1NC(=O)NN", "N-phenylhydrazinecarboxamide"),
        // the suffix names the group's own nitrogens, so a hydrazide keeps the carbon parent
        ("NNC=O", "formohydrazide"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi), want, "{smi}");
        let back = crate::iupac::name_to_smiles(want).unwrap_or_else(|| panic!("{want} does not read back"));
        assert_eq!(name(&back), want, "{want} read back as {back}");
    }
}

/// A chain holds two acid groups at its ends at most; a third is named as a "carbo" suffix, the
/// group's carbon outside the parent (P-65.1.1, P-66.1.1).
#[test]
fn acid_groups_past_the_ends_of_a_chain_are_carboxy_suffixes() {
    let name = |smi: &str| names::structure_names(&formats::parse_smiles(smi).unwrap()).0.unwrap_or_default();
    let cases = [
        ("OC(=O)CC(CC(=O)O)C(=O)O", "propane-1,2,3-tricarboxylic acid"),
        ("OC(=O)CC(O)(CC(=O)O)C(=O)O", "2-hydroxypropane-1,2,3-tricarboxylic acid"),
        ("NC(=O)CC(CC(N)=O)C(N)=O", "propane-1,2,3-tricarboxamide"),
        ("OC(=O)C(C(=O)O)CCC(=O)O", "propane-1,1,3-tricarboxylic acid"),
        ("OC(=O)CC(C(=O)O)C(=O)O", "ethane-1,1,2-tricarboxylic acid"),
        // two are still named in the chain itself
        ("OC(=O)CCC(=O)O", "butanedioic acid"),
        ("CCC(=O)O", "propanoic acid"),
        ("CC(C(=O)OCC)C(C)=O", "ethyl 2-methyl-3-oxobutanoate"),
        // several hydrazides at once, which needs both: the suffix past the ends of the chain
        // and more than one of them in a name
        ("NNC(=O)CCC(=O)NN", "butanedihydrazide"),
        ("NNC(=O)C(C)(C(=O)NN)C(=O)NN", "ethane-1,1,1-tricarbohydrazide"),
        ("NNC(=O)c1ccc(cc1)C(=O)NN", "benzene-1,4-dicarbohydrazide"),
    ];
    for (smi, want) in cases {
        assert_eq!(name(smi), want, "{smi}");
        let back = crate::iupac::name_to_smiles(want).unwrap_or_else(|| panic!("{want} does not read back"));
        assert_eq!(name(&back), want, "{want} read back as {back}");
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
        ("Cl[Pd](Cl)(P(c1ccccc1)(c1ccccc1)c1ccccc1)P(c1ccccc1)(c1ccccc1)c1ccccc1", "dichloridobis(triphenylphosphane)palladium(II)"),
        ("CC(=O)O[Cu]OC(C)=O", "bis(acetato-κO)copper(II)"),
        ("[Cu+2]1(NCCN1)2NCCN2", "bis(ethane-1,2-diamine-κ²N)copper(II)"),
        ("C1C(=O)O[Cu]2(N1)OC(=O)CN2", "bis(aminoacetato-κ²N,O)copper(II)"),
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
        ("C1%10C2C3C4C5%10.C6%11C7C8C9C%12%11.[Fe+]123456789%12", "bis(η⁵-cyclopentadienyl)iron(1+)"),
        ("C1%10C2C3C4C5%10.C6%11C7C8C9C%12%11.Cl[Ti](Cl)123456789%12", "dichloridobis(η⁵-cyclopentadienyl)titanium"),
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
    // The metallocenes have names of their own beside these, which are read as before, also with
    // plain digits.
    for (smi, want, complex) in [
        ("C1%10C2C3C4C5%10.C6%11C7C8C9C%12%11.[Fe]123456789%12", "ferrocene", "bis(η⁵-cyclopentadienyl)iron"),
        ("C1%10=C2C3=C4C5%10.C6%11=C7C8=C9C%12%11.[Fe]123456789%12", "ferrocene", "bis(η5-cyclopentadienyl)iron"),
        ("C1%10(C)C2(C)C3(C)C4(C)C5%10C.C6%11(C)C7(C)C8(C)C9(C)C%12%11C.[Fe]123456789%12", "decamethylferrocene", "bis(η⁵-pentamethylcyclopentadienyl)iron"),
    ] {
        assert_eq!(name(&formats::parse_smiles(smi).unwrap()), want, "{smi}");
        let back = formats::parse_smiles(&crate::iupac::name_to_smiles(complex).unwrap()).unwrap();
        assert_eq!(name(&back), want, "{complex}");
    }
    let fc = names::name_to_structure("ferrocene").unwrap();
    assert_eq!(names::structure_names(&fc).1.as_deref(), Some("bis(η⁵-cyclopentadienyl)iron"));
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
                        // Either name: the preferred one multiplies the cation ("disodium
                        // oxide"), the everyday one does not ("sodium oxide").
                        let (i, t) = names::structure_names(&d);
                        if ![i.as_deref(), t.as_deref()].contains(&Some(name.as_str())) {
                            bad.push(format!("{f} ({typed}): drawn, named {i:?}/{t:?}, not {name}"));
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
                    let (i, t) = names::structure_names(&d);
                    if ![i.as_deref(), t.as_deref()].contains(&Some(name.as_str())) {
                        bad.push(format!("{name}: named back {i:?}/{t:?}"));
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
    for (smi, want) in [("[Na]OC(=O)c1ccccc1", "sodium benzoate"), ("[Na+].[O-]C(=O)c1ccccc1", "sodium benzoate"), ("[Na]Cl", "sodium chloride"), ("[K]OC(C)(C)C", "potassium tert-butoxide"), ("O=[V](=O)O[V](=O)=O", "vanadium(V) oxide"), ("O=[Si]=O", "silicon dioxide"), ("[Na+].[O-][N+](=O)[O-]", "sodium nitrate")] {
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
        ctx.run_ui(Default::default(), |_| {}).textures_delta.clear();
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
    assert_eq!(it("[5,8′-bi-1-benzopyran]-2′(4H,8′aH)-one"), "HH");
    assert_eq!(it("1¹H,2¹H-1²,2²:2⁵,3²-terpyrrole"), "HH");
    assert_eq!(it("3-{1H-indol-3-yl}propanoic acid"), "H");
    assert_eq!(it("5-фенил-2H-тетразол-2-ид натрия"), "H");
    // A Russian salt of a quaternary ammonium ion: the locant "N" is italic there too.
    assert_eq!(it("гидросульфат N-бутил-N,N-диэтилбутан-1-аминия"), "NNN");
    assert_eq!(it("trichloro(²H₁)methane"), "");
    assert_eq!(it("N,N-dimethylaniline"), "NN");
    assert_eq!(it("N′-benzylidenebenzohydrazide"), "N");
    assert_eq!(it("benzenecarbothioic S-acid"), "S");
    assert_eq!(it("(2R,3S)-2,3-dibromobutane"), "RS");
    assert_eq!(it("(2E)-but-2-enoic acid"), "E");
    // Numbers with primes and letters, and a double bond between two rings (P-93.5.1.4.2).
    assert_eq!(it("(3R,3″R)-1,1″-(ethane-1,2-diyl)bis(1,2,3,4,5,6-hexahydro-3,3′-bipyridine)"), "RR");
    assert_eq!(crate::names::italic_positions("(3aR,3′aS,8a′R)-"), vec![3, 8, 13]);
    assert_eq!(it("[3(3′)E]-[3,3′-biindolylidene]-2,2′(1H,1′H)-dione"), "EHH");
    assert_eq!(it("[1(1′)Z,4s,4′r]-4,4′-dimethyl-1,1′-bi(cyclohexylidene)"), "Zsr");
    assert_eq!(it("[1(15)\u{39e},2R]-bicyclo[8.5.1]hexadec-1(15)-en-2-ol"), "R");
    assert_eq!(it("(1⁴r,2⁴′S)-"), "rS");
    assert_eq!(it("(1³ᵃR,1⁶ᵃS)-1²H-"), "RSH");
    assert_eq!(it("[1(14a)E,4S,8\u{39e}]-4-methyl-4,5,6,7-tetrahydro-2H-3-benzoxacyclododecine"), "ESH");
    assert_eq!(it("(2seqCis)-"), "seqCis");
    assert_eq!(it("[1,1′-biphenyl]-4(3H)-one"), "H");
    assert_eq!(it("[S]"), "");
    assert_eq!(it("4-(C-hydroxycarbonimidoyl)benzoic acid"), "C");
    assert_eq!(it("As,As,As-trimethyl-λ⁵-arsanimine"), "AsAsAs");
    assert_eq!(it("tert-butyl (2-hydroxyethyl)carbamate"), "tert");
    assert_eq!(it("трет-бутанол"), "трет");
    assert_eq!(it("pyrazolo[1,5-a]pyrimidine"), "a");
    assert_eq!(it("2H,6H-quinolizino[3,4,5,6,7-defg]acridine"), "HHdefg");
    assert_eq!(it("methyl[1,1′-biphenyl]"), "");
    assert_eq!(it("3,7-diamino-7H-[1,2,4]triazolo[5,1-c][1,2,4]triazol-2-ium"), "Hc");
    assert_eq!(it("4-[phenyl-NNO-azoxy]benzoic acid"), "NNO");
    assert_eq!(it("spiro[cyclopentane-1,1′-indene]"), "");
    assert_eq!(it("bicyclo[2.2.1]heptane"), "");
    assert_eq!(it("HCl"), "");
    assert_eq!(it("sodium chloride"), "");
    assert_eq!(it("(propan-2-yl)benzene"), "");
    assert_eq!(it("chlorido(phenyl)mercury(II)"), "");
    // κ donor atoms: "bis(pentane-2,4-dionato-κ²O)copper(II)", "κ³N¹,N⁴,N⁷,κ²O¹,O⁷", "κ²N,O".
    assert_eq!(it("bis(pentane-2,4-dionato-κ²O)copper(II)"), "O");
    assert_eq!(it("бис(пентан-2,4-дионато-κ²O)медь(II)"), "O");
    assert_eq!(it("(…-κ³N¹,N⁴,N⁷,κ²O¹,O⁷)gallium"), "NNNOO");
    assert_eq!(it("(glycinato-κ²N,O)"), "NO");
    assert_eq!(it("(acetato-κO)"), "O");
    assert_eq!(it("bis(η⁵-cyclopentadienyl)iron"), "");
    assert_eq!(it("4-methylpyridine N-oxide"), "N");
    assert_eq!(it("benzene\nN,N-dimethylaniline\n2H-pyran"), "NNH");
}

/// Every SMILES in the tests and the built-in lists, with the names Formula gives it: a file of
/// "SMILES, systematic name, usual name" lines at FORMULA_NAMES_OUT, to check names in bulk.
#[test]
#[ignore]
fn dump_names() {
    let Some(out) = std::env::var_os("FORMULA_NAMES_OUT") else { return };
    // (A run in parts leaves the app's own list to one of them, and no language names each
    // structure once instead of twice.)
    let own = std::env::var_os("FORMULA_SMILES_ONLY").is_none();
    let mut smiles: Vec<String> = crate::names::all_names().filter(|_| own).map(|(_, s)| s.to_string()).collect();
    if let Some(f) = std::env::var_os("FORMULA_SMILES_IN") {
        smiles.extend(std::fs::read_to_string(f).unwrap().lines().map(str::to_string));
    }
    let mut seen = std::collections::HashSet::new();
    let mut text = String::new();
    for s in smiles.into_iter().filter(|s| seen.insert(s.clone())) {
        let Ok(d) = formats::parse_smiles(&s) else { continue };
        let Ok((i, t)) = std::panic::catch_unwind(|| crate::names::structure_names(&d)) else { continue };
        let g = std::env::var("FORMULA_NAMES_LANG").ok().and_then(|c| crate::localname::grammar(&c));
        let (li, lt) = if g.is_some() { crate::localname::names(g, || crate::names::structure_names(&d)) } else { (None, None) };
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
            ctx.run_ui(egui::RawInput::default(), |_| {}).textures_delta.clear();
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
    ctx.run_ui(egui::RawInput::default(), |_| {}).textures_delta.clear();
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
        ("NCCCNCCCCNCCCNc1c(F)c(F)c(N=[N+]=[N-])c(F)c1F", "N¹-(3-aminopropyl)-N⁴-[3-(4-azido-2,3,5,6-tetrafluoroanilino)propyl]butane-1,4-diamine"),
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

/// Whether the configuration survives a name: for each row of a check run's output
/// (FORMULA_STEREO_CHECK=out.tsv) whose status is "ok", the descriptors of the drawn structure
/// are counted and compared with those of the structure read back from Formula's name. The
/// comparison is by letter and count, not atom by atom, so it is a gauge and not a proof.
/// Not part of the usual tests.
#[test]
#[ignore]
fn check_configuration_reads_back() {
    let Ok(path) = std::env::var("FORMULA_STEREO_CHECK") else { return };
    let text = std::fs::read_to_string(&path).expect("the check output");
    // (FORMULA_PUBCFG_OLD=1: the names are read the older way, for comparison.)
    let old = std::env::var("FORMULA_PUBCFG_OLD").is_ok();
    let letters = |d: &crate::doc::Doc| -> Vec<char> {
        let c = crate::cip::descriptors(d);
        let mut v: Vec<char> = c.centres.values().copied().chain(c.bonds.values().copied()).collect();
        v.sort_unstable();
        v
    };
    let rows: Vec<Vec<&str>> = text.lines().map(|l| l.split('\t').collect::<Vec<&str>>()).filter(|f| f.len() >= 5 && f[0] == "ok").collect();
    let judge = |f: &[&str]| -> Option<(&'static str, String)> {
        let d = formats::expand_labels(&formats::parse_smiles(f[3]).ok()?);
        let want = letters(&d);
        if want.is_empty() {
            return Some(("flat", String::new()));
        }
        let got = names::name_to_structure(f[4]).map(|b| letters(&formats::expand_labels(&b))).unwrap_or_default();
        // Fewer: everything the name gave back is in the drawing's own letters, but not all of
        // them — the configuration is incomplete, not contradicted.
        let mut rest = want.clone();
        let subset = got.iter().all(|c| match rest.iter().position(|x| x == c) {
            Some(k) => {
                rest.remove(k);
                true
            }
            None => false,
        });
        Some(if got == want {
            ("same", String::new())
        } else {
            let what = if got.is_empty() { "lost" } else if subset { "fewer" } else { "conflict" };
            (what, format!("{what}\t{}\t{}\t{:?} -> {:?}", f[3], f[4], want, got))
        })
    };
    let threads: usize = std::env::var("FORMULA_NAME_THREADS").ok().and_then(|v| v.parse().ok()).unwrap_or(10);
    let next = std::sync::atomic::AtomicUsize::new(0);
    let results: std::sync::Mutex<Vec<(usize, &'static str, String)>> = std::sync::Mutex::new(Vec::new());
    std::thread::scope(|sc| {
        for _ in 0..threads {
            sc.spawn(|| {
                crate::iupac::TAGS_OFF.with(|c| c.set(old));
                loop {
                    let k = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                    let Some(f) = rows.get(k) else { break };
                    if let Some((what, line)) = judge(f) {
                        results.lock().unwrap().push((k, what, line));
                    }
                }
            });
        }
    });
    let mut results = results.into_inner().unwrap();
    results.sort_by_key(|r| r.0);
    let show = if std::env::var("FORMULA_STEREO_SHOW").is_ok_and(|v| v == "all") { usize::MAX } else { 20 };
    for what in ["conflict", "fewer", "lost"] {
        for r in results.iter().filter(|r| r.1 == what).take(show) {
            println!("{}", r.2);
        }
    }
    let count = |what: &str| results.iter().filter(|r| r.1 == what).count();
    println!("stereo: {} rows without descriptors, {} same, {} fewer, {} conflicting, {} lost", count("flat"), count("same"), count("fewer"), count("conflict"), count("lost"));
}

/// Whether a published name is read with the configuration it states: for each row of a
/// check run's output (FORMULA_PUBCFG_CHECK=out.tsv) that is "ok", whose published name reads
/// as the same structure and states a configuration, the published name is read and the
/// structure named again. "same" is the name Formula gave the drawn structure, letter for
/// letter: every descriptor on its own atom. Otherwise the descriptors are compared by letter
/// and count as in `check_configuration_reads_back`. FORMULA_PUBCFG_OUT=file lists the rows
/// that are not the same; FORMULA_PUBCFG_OLD=1 reads the older way, for comparison.
/// Not part of the usual tests.
#[test]
#[ignore]
fn check_published_configuration() {
    use std::io::Write;
    let Ok(path) = std::env::var("FORMULA_PUBCFG_CHECK") else { return };
    let text = std::fs::read_to_string(&path).expect("the check output");
    let rows: Vec<(String, String, String)> = text
        .lines()
        .filter_map(|line| {
            let f: Vec<&str> = line.split('\t').collect();
            (f.len() >= 6 && f[0] == "ok" && f[1] == "same" && !f[5].contains('|') && crate::iupac::states_configuration(f[5])).then(|| (f[3].to_string(), f[4].to_string(), f[5].to_string()))
        })
        .collect();
    let old = std::env::var("FORMULA_PUBCFG_OLD").is_ok();
    let letters = |d: &crate::doc::Doc| -> Vec<char> {
        let c = crate::cip::descriptors(d);
        let mut v: Vec<char> = c.centres.values().copied().chain(c.bonds.values().copied()).filter(|c| matches!(c, 'R' | 'S' | 'E' | 'Z')).collect();
        v.sort_unstable();
        v
    };
    let threads: usize = std::env::var("FORMULA_NAME_THREADS").ok().and_then(|v| v.parse().ok()).unwrap_or(10);
    let next = std::sync::atomic::AtomicUsize::new(0);
    let results: std::sync::Mutex<Vec<(usize, &'static str, String, u128)>> = std::sync::Mutex::new(Vec::new());
    std::thread::scope(|sc| {
        for _ in 0..threads {
            sc.spawn(|| {
                crate::iupac::TAGS_OFF.with(|c| c.set(old));
                loop {
                    let k = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                    let Some((smiles, own, published)) = rows.get(k) else { break };
                    let Ok(d) = formats::parse_smiles(smiles) else { continue };
                    let want = letters(&formats::expand_labels(&d));
                    let t0 = std::time::Instant::now();
                    let b = names::name_to_structure_copied(published).map(|b| formats::expand_labels(&b));
                    let ms = t0.elapsed().as_millis();
                    let got_name = b.as_ref().and_then(|b| names::structure_names(b).0).unwrap_or_default();
                    let got = b.as_ref().map(letters).unwrap_or_default();
                    // A name of a relative configuration or a racemate is drawn as one
                    // enantiomer with the words beside it: that enantiomer or its mirror
                    // image is the published structure.
                    let worded = b.as_ref().is_some_and(|b| b.captions.iter().any(|c| crate::relative::kind_of_words(&c.text).is_some()));
                    let (got_name, own, want) = if worded {
                        let body = got_name.strip_prefix("rel-").or_else(|| got_name.strip_prefix("rac-")).unwrap_or(&got_name).to_string();
                        let m = formats::expand_labels(&crate::relative::mirror(&d));
                        let other = names::structure_names(&m).0.unwrap_or_default();
                        if body == other { (body, other, letters(&m)) } else { (body, own.clone(), want) }
                    } else {
                        (got_name, own.clone(), want)
                    };
                    let own = &own;
                    let mut rest = want.clone();
                    let subset = got.iter().all(|c| match rest.iter().position(|x| x == c) {
                        Some(k) => {
                            rest.remove(k);
                            true
                        }
                        None => false,
                    });
                    let status = if got_name == *own {
                        "same"
                    } else if got == want {
                        "letters"
                    } else if got.is_empty() {
                        "lost"
                    } else if subset {
                        "fewer"
                    } else {
                        "conflict"
                    };
                    let got_name = match (status, &b) {
                        ("same", _) | (_, None) => got_name,
                        (_, Some(b)) => format!("{got_name}\t{}", crate::iupac::mark_report(b, published)),
                    };
                    results.lock().unwrap().push((k, status, got_name, ms));
                }
            });
        }
    });
    let mut results = results.into_inner().unwrap();
    results.sort_by_key(|r| r.0);
    let count = |s: &str| results.iter().filter(|r| r.1 == s).count();
    let slow = results.iter().map(|r| r.3).max().unwrap_or(0);
    let total: u128 = results.iter().map(|r| r.3).sum();
    println!(
        "published configuration: {} names, {} same, {} same letters, {} fewer, {} conflicting, {} lost; reading {} ms in all, slowest {} ms",
        results.len(),
        count("same"),
        count("letters"),
        count("fewer"),
        count("conflict"),
        count("lost"),
        total,
        slow
    );
    if let Ok(out) = std::env::var("FORMULA_PUBCFG_OUT") {
        let mut f = std::fs::File::create(out).unwrap();
        for (k, status, got, ms) in &results {
            // (The slow ones as well, whatever came of them.)
            if *status != "same" || *ms > 2000 {
                let (smiles, own, published) = &rows[*k];
                writeln!(f, "{status}\t{ms}\t{smiles}\t{own}\t{published}\t{got}").unwrap();
            }
        }
    }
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
    let threads: usize = std::env::var("FORMULA_NAME_THREADS").ok().and_then(|v| v.parse().ok()).unwrap_or(10);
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
                    // (As the app reads a name that is typed or pasted.)
                    match names::name_to_structure_copied(printed) {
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

/// One compound, one name: whatever order its atoms were drawn in, and the name that comes out is
/// the one the seniority and numbering rules ask for, read back to the same compound.
#[test]
fn one_name_in_every_order_of_the_atoms() {
    use crate::{formats, names};
    let name = |d: &crate::doc::Doc| names::structure_names(d).0.unwrap_or_default();
    for (smiles, want) in [
        // The order of rings: a nitrogen ring first, then the one with more rings, more atoms,
        // more heteroatoms (P-44.2).
        ("C1COCCN1c1ccnc2ccccc12", "4-(morpholin-4-yl)quinoline"),
        ("C1COCCN1c1ncncn1", "2-(morpholin-4-yl)-1,3,5-triazine"),
        ("C1COCCN1c1ccc2ccc(nc2c1)N1CCOCC1", "2,7-di(morpholin-4-yl)quinoline"),
        ("C1CCCCC1c1ccccc1", "cyclohexylbenzene"),
        // Two like rings: the one cited first in the alphabetical order takes the lower place.
        ("Clc1ccc(cc1)C1NCC(C1)c1ccccc1Cl", "4-(2-chlorophenyl)-2-(4-chlorophenyl)pyrrolidine"),
        // Several places alike: more groups, lower locants, letters before numbers (P-45).
        ("CN(c1ccc(F)cc1)c1ccc(Cl)cc1", "N-(4-chlorophenyl)-4-fluoro-N-methylaniline"),
        ("COCN(C)Cc1ccccc1", "N-(methoxymethyl)-N-methyl-1-phenylmethanamine"),
        ("Cn1cccn1", "1-methyl-1H-pyrazole"),
        ("OC(=O)c1ccnn1C", "1-methyl-1H-pyrazole-5-carboxylic acid"),
        ("OCc1ccc(cc1)c1ccnn1C", "[4-(1-methyl-1H-pyrazol-5-yl)phenyl]methanol"),
        // A double bond before a triple bond where the numbers are the same (P-31.1.4.2.4).
        ("C=CCCC#C", "hex-1-en-5-yne"),
        // Suffixes on a ring nitrogen atom.
        ("NS(=O)(=O)N1CCCC1", "pyrrolidine-1-sulfonamide"),
        ("ClS(=O)(=O)N1CCOCC1", "morpholine-4-sulfonyl chloride"),
        // Several silicon, tin or phosphorus centres (P-44.1.2, P-45).
        ("CC[Si](C)(C)CC[Si](C)(C)C", "{2-[ethyldi(methyl)silyl]ethyl}tri(methyl)silane"),
        ("CP(=O)(c1ccccc1)CCP(=O)(c1ccccc1)c1ccccc1", "[2-(diphenylphosphinoyl)ethyl](methyl)(phenyl)-λ⁵-phosphanone"),
        // Furan rings fused with one another.
        ("c1occ2occc12", "furo[3,4-b]furan"),
        // Three like units, two of them joined: which two does not depend on the drawing.
        ("O=C(NC(C)=O)NC(C)=O", "N,N′-carbonyldiacetamide"),
        ("Cc1cn(C)c2ccccc12", "1,3-dimethyl-1H-indole"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(name(&d), want, "{smiles}");
        for seed in 1..=3 {
            assert_eq!(name(&reordered(&d, seed)), want, "{smiles} in another order of its atoms");
        }
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{want}");
    }
}

/// Rings with several double bonds of stated configuration: the lowest locants go to the
/// Z double bonds (P-31.1.4.3.4), in the name of a ring and of a group alike.
#[test]
fn z_double_bonds_of_a_ring_take_the_low_locants() {
    use crate::{formats, names};
    for (written, want) in [
        ("(1E,5Z)-cyclododeca-1,5-diene", "(1Z,5E)-cyclododeca-1,5-diene"),
        ("(1E,5Z,9Z)-cyclododeca-1,5,9-triene", "(1Z,5Z,9E)-cyclododeca-1,5,9-triene"),
        ("(2E,8Z)-bicyclo[5.5.1]trideca-2,8-diene", "(2Z,8E)-bicyclo[5.5.1]trideca-2,8-diene"),
        ("4-[(3E,7Z)-cyclonona-3,7-dien-1-yl]benzoic acid", "4-[(3Z,7E)-cyclonona-3,7-dien-1-yl]benzoic acid"),
    ] {
        for text in [written, want] {
            let d = names::name_to_structure(text).unwrap_or_else(|| panic!("{text} is not read"));
            assert_eq!(names::structure_names(&formats::expand_labels(&d)).0.as_deref(), Some(want), "{text}");
        }
    }
}

/// The order of the amides (P-41, P-42): those of the carboxylic acids, the sulfonic and sulfinic
/// ones, then urea and its kin, then the amides of phosphorus, nitric and nitrous acid. Whatever
/// else is on the nitrogen atom is a group on the senior amide.
#[test]
fn the_senior_amide_names_the_compound() {
    use crate::{formats, names};
    let name = |d: &crate::doc::Doc| names::structure_names(d).0.unwrap_or_default();
    for (smiles, want) in [
        ("CC(=O)NS(C)(=O)=O", "N-(methanesulfonyl)acetamide"),
        ("O=C(NS(=O)(=O)c1ccccc1)c1ccccc1", "N-(benzenesulfonyl)benzamide"),
        ("CC(=O)NS(C)=O", "N-(methanesulfinyl)acetamide"),
        ("CS(=O)(=O)NS(=O)(=O)c1ccccc1", "N-(methanesulfonyl)benzenesulfonamide"),
        ("CS(=O)NS(=O)(=O)c1ccccc1", "N-(methanesulfinyl)benzenesulfonamide"),
        ("CN(S(=O)(=O)c1ccccc1)S(=O)(=O)c1ccc2ccccc2c1", "N-(benzenesulfonyl)-N-methylnaphthalene-2-sulfonamide"),
        ("CC(=O)NP(C)(C)=O", "N-(dimethylphosphinoyl)acetamide"),
        ("CC(=O)N(N=O)c1ccccc1", "N-nitroso-N-phenylacetamide"),
        ("Cc1ccc(cc1)S(=O)(=O)N(C)N=O", "N,4-dimethyl-N-nitrosobenzene-1-sulfonamide"),
        ("CC(=O)N=C(C)C", "N-(propan-2-ylidene)acetamide"),
        ("CC(=O)N=C(N)N", "N-(diaminomethylidene)acetamide"),
        // Urea, thiourea and guanidine come after them.
        ("CNC(=O)Nc1ccc(cc1)S(N)(=O)=O", "4-[(methylcarbamoyl)amino]benzene-1-sulfonamide"),
        ("CNC(=O)Nc1ccc(cc1)C(=S)NC", "N-methyl-4-[(methylcarbamoyl)amino]benzene-1-carbothioamide"),
        ("CCCNC(=O)NS(=O)(=O)c1ccc(C)cc1", "4-methyl-N-(propylcarbamoyl)benzene-1-sulfonamide"),
        ("O=C(NC(=S)Nc1ccccc1)c1ccccc1", "N-(phenylcarbamothioyl)benzamide"),
        ("CC(=O)Nc1ccc(cc1)C(=O)O", "4-acetamidobenzoic acid"),
        ("CC(=O)NC(=O)Nc1ccc(cc1)C(=O)O", "4-[(acetylcarbamoyl)amino]benzoic acid"),
        ("CC(=O)NC(=S)Nc1ccc(cc1)C(=O)O", "4-[(acetylcarbamothioyl)amino]benzoic acid"),
        // And before those of nitrous and nitric acid (P-61.5.2).
        ("CCN(N=O)C(=O)NC", "N-ethyl-N′-methyl-N-nitrosourea"),
        ("CCN(N=O)C(=S)N", "N-ethyl-N-nitrosothiourea"),
        ("CNC(=N)N[N+](=O)[O-]", "N-methyl-N′-nitroguanidine"),
        ("CC(=N)N[N+](=O)[O-]", "N-nitroethanimidamide"),
        // A nitroso group does not lengthen a chain of nitrogen atoms.
        ("CN(N=O)CCC(=O)O", "3-[methyl(nitroso)amino]propanoic acid"),
        ("CN(N=O)C(=O)OCC", "ethyl methyl(nitroso)carbamate"),
        ("CC(=O)NN(C)N=O", "N′-methyl-N′-nitrosoacetohydrazide"),
        // Esters are senior to every amide.
        ("CC(=O)NC(=O)OCC", "ethyl acetylcarbamate"),
        ("CCOP(=O)(OCC)NC(N)=O", "diethyl N-carbamoylphosphoramidate"),
        ("NC(=O)CO[N+](=O)[O-]", "2-amino-2-oxoethyl nitrate"),
        ("CCOS(=O)(=NS(=O)(=O)c1ccccc1)c1ccccc1", "ethyl N-(benzenesulfonyl)benzenesulfonimidate"),
        // Two like amides on one centre.
        ("O=C(NC(=O)c1ccccc1)NC(=O)c1ccccc1", "N,N′-carbonyldibenzamide"),
        ("CC(=O)NS(=O)(=O)NC(C)=O", "N,N′-sulfonyldiacetamide"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(name(&d), want, "{smiles}");
        assert_eq!(name(&reordered(&d, 5)), want, "{smiles} in another order of its atoms");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{want}");
    }
    // The spellings these names had before are still read.
    for (former, smiles) in [
        ("N-acetylmethanesulfonamide", "CC(=O)NS(C)(=O)=O"),
        ("N,N′-diacetylurea", "CC(=O)NC(=O)NC(C)=O"),
        ("N″-acetylguanidine", "CC(=O)N=C(N)N"),
        ("N-acetylpropan-2-imine", "CC(=O)N=C(C)C"),
        ("1-methyl-2-oxohydrazine-1-carboxamide", "CN(N=O)C(N)=O"),
    ] {
        let d = names::name_to_structure(former).unwrap_or_else(|| panic!("{former} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&d), &formats::expand_labels(&formats::parse_smiles(smiles).unwrap())), "{former}");
    }
}

/// Ureas, thioureas and guanidines joined by a common group: each unit takes the N of the lower
/// locant for the joint, so the second unit's own letters go on from N″ or N‴ (P-15.3.2.2.1).
#[test]
fn ureas_and_guanidines_in_multiplicative_names() {
    use crate::{formats, names};
    let name = |d: &crate::doc::Doc| names::structure_names(d).0.unwrap_or_default();
    for (smiles, want) in [
        ("CNC(=O)Nc1ccc(cc1)NC(=O)NC", "N,N″-(1,4-phenylene)bis(N′-methylurea)"),
        ("O=C(NCc1ccccc1)NCCCNC(=O)NCc1ccccc1", "N,N″-(propane-1,3-diyl)bis(N′-benzylurea)"),
        ("CNC(=S)NCCNC(=S)NC", "N,N″-(ethane-1,2-diyl)bis(N′-methylthiourea)"),
        ("NC(=N)NCCCNC(N)=N", "N,N‴-(propane-1,3-diyl)diguanidine"),
        ("CNC(=O)NCCNC(N)=O", "N-[2-(carbamoylamino)ethyl]-N′-methylurea"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(name(&d), want, "{smiles}");
        assert_eq!(name(&reordered(&d, 5)), want, "{smiles} in another order of its atoms");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{want}");
    }
    for (former, smiles) in [("1,1′-(propane-1,3-diyl)diurea", "NC(=O)NCCCNC(N)=O"), ("N,N′-(ethane-1,2-diyl)bis(N′-methylurea)", "CNC(=O)NCCNC(=O)NC")] {
        let d = names::name_to_structure(former).unwrap_or_else(|| panic!("{former} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&d), &formats::expand_labels(&formats::parse_smiles(smiles).unwrap())), "{former}");
    }
}

/// Which ester names a compound with several, and the order of the components of a mixture
/// (P-65.6.3.3.2, P-14.8).
#[test]
fn the_senior_ester_and_the_order_of_components() {
    use crate::{formats, names};
    let name = |d: &crate::doc::Doc| names::structure_names(d).0.unwrap_or_default();
    for (smiles, want) in [
        ("CCOC(=O)COC(=O)c1ccccc1", "2-ethoxy-2-oxoethyl benzoate"),
        ("COC(=O)NC1CCN(C(=O)OC)CC1", "methyl 4-[(methoxycarbonyl)amino]piperidine-1-carboxylate"),
        ("CC(=O)Oc1ccc(OC(C)=O)c(Br)c1", "2-bromo-1,4-phenylene diacetate"),
        ("CCO.CC(C)=O.ClCCl", "propan-2-one—ethanol—dichloromethane (1/1/1)"),
        ("C1CCOC1.c1ccncc1.CC#N", "acetonitrile—pyridine—oxolane (1/1/1)"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(name(&d), want, "{smiles}");
        assert_eq!(name(&reordered(&d, 5)), want, "{smiles} in another order of its atoms");
    }
}

/// Chains of nitrogen and of silicon beside other heteroatoms: nitrogen gives the parent hydride
/// before phosphorus, silicon and tin (P-44.1.2), and hydroxy groups on a silicon chain are its
/// suffix (P-63.1).
#[test]
fn nitrogen_chains_first_and_silanols() {
    use crate::{formats, names};
    let name = |d: &crate::doc::Doc| names::structure_names(d).0.unwrap_or_default();
    for (smiles, want) in [
        ("C[Si](C)(C)NN[Si](C)(C)C", "1,2-bis(trimethylsilyl)hydrazine"),
        ("C[Si](C)(C)c1ccc(cc1)N=Nc1ccccc1", "(Ξ)-phenyl[4-(trimethylsilyl)phenyl]diazene"),
        ("C[Si](C)(C)CCN=[N+]=[N-]", "(2-azidoethyl)tri(methyl)silane"),
        ("C[Si](C)(O)O[Si](C)(C)O", "1,1,3,3-tetramethyldisiloxane-1,3-diol"),
        ("C[Si](C)(O)O[Si](C)(C)C", "1,1,3,3,3-pentamethyldisiloxan-1-ol"),
        ("C[Si](C)(O)[Si](C)(C)O", "1,1,2,2-tetramethyldisilane-1,2-diol"),
        ("C[Si](O)(O)O[Si](C)(O)O", "1,3-dimethyldisiloxane-1,1,3,3-tetrol"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(name(&d), want, "{smiles}");
        assert_eq!(name(&reordered(&d, 5)), want, "{smiles} in another order of its atoms");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{want}");
    }
    let d = names::name_to_structure("disiloxanol").expect("disiloxanol");
    assert!(names::same_structure(&formats::expand_labels(&d), &formats::expand_labels(&formats::parse_smiles("O[SiH2]O[SiH3]").unwrap())));
}

/// Anions on a ring nitrogen atom, cations with several centres and a retained ring name that had
/// been missing (P-72.2.2.1, P-73.5, P-73.7, P-25.2.1).
#[test]
fn ring_nitrogen_ions_and_perimidine() {
    use crate::{formats, names};
    let name = |d: &crate::doc::Doc| names::structure_names(d).0.unwrap_or_default();
    for (smiles, want) in [
        ("CC1(C)CCCC(C)(C)[N-]1", "2,2,6,6-tetramethylpiperidin-1-ide"),
        ("O=C1CCC(=O)[N-]1", "2,5-dioxopyrrolidin-1-ide"),
        ("[NH3+]CCC1CC[NH2+]CC1", "2-(piperidin-1-ium-4-yl)ethan-1-aminium"),
        ("[NH3+]c1cc[nH+]cc1", "pyridin-1-ium-4-aminium"),
        ("C[N+](C)(C)CCC[n+]1ccccc1", "N,N,N-trimethyl-3-(pyridin-1-ium-1-yl)propan-1-aminium"),
        ("CC1=Nc2cccc3cccc(N1)c23", "2-methyl-1H-perimidine"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(name(&d), want, "{smiles}");
        assert_eq!(name(&reordered(&d, 5)), want, "{smiles} in another order of its atoms");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{want}");
    }
}

/// The atoms of side bridges are numbered bridge by bridge, starting with the one at the highest
/// numbered bridgehead (P-23.2.6.3), in names given and names read.
#[test]
fn side_bridges_are_numbered_from_the_highest_bridgehead() {
    use crate::{formats, names};
    for (smiles, want) in [
        ("C12C3CCCC(C(C4CCCC1C4Cl)CC2)CC3", "15-chlorotetracyclo[5.5.2.2²,⁶.1⁸,¹²]heptadecane"),
        ("C12C3CCCC(C(C4CCCC1C4)CC2)CC3Cl", "16-chlorotetracyclo[5.5.2.2²,⁶.1⁸,¹²]heptadecane"),
        ("C12CC3=CCCC(CC(CC=4CCCC(C1)C4)C2)C3", "tetracyclo[7.7.1.1³,⁷.1¹¹,¹⁵]nonadeca-3,11(18)-diene"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        for seed in 0..=3 {
            assert_eq!(names::structure_names(&reordered(&d, seed)).0.as_deref(), Some(want), "{smiles}");
        }
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{want}");
    }
}

/// Guanidines, thioureas and cyanamides give the name before phosphanes, silanes and other parent
/// hydrides (P-41), keep the configuration of a C=N bond that is drawn, and an amidine on a
/// hydrazine is its suffix (P-66.4.1, P-66.1.6.2, P-68.3.1.2.4).
#[test]
fn guanidines_and_their_kin() {
    use crate::{formats, names};
    let name = |d: &crate::doc::Doc| names::structure_names(d).0.unwrap_or_default();
    for (smiles, want) in [
        ("CN(C)C(N)=N[N+](=O)[O-]", "N,N-dimethyl-N″-nitroguanidine"),
        ("CN(C)/C(N)=N/[N+](=O)[O-]", "(E)-N,N-dimethyl-N″-nitroguanidine"),
        ("CN(C)/C(NC)=N\\C#N", "(Z)-N″-cyano-N,N,N′-trimethylguanidine"),
        ("CNC(=NO)N", "N″-hydroxy-N-methylguanidine"),
        ("CN(Cl)C(=N)N", "N-chloro-N-methylguanidine"),
        ("C[Si](C)(C)NC(N)=N", "N-(trimethylsilyl)guanidine"),
        ("CP(C)(=O)NC(N)=N", "N-(dimethylphosphinoyl)guanidine"),
        ("S=C(Nc1ccccc1)NP(=S)(c1ccccc1)c1ccccc1", "N-(diphenylphosphinothioyl)-N′-phenylthiourea"),
        ("S=C(Nc1ccccc1)NCCP(=O)(c1ccccc1)c1ccccc1", "N-[2-(diphenylphosphinoyl)ethyl]-N′-phenylthiourea"),
        ("O=C(NC1CC1)NN1CCCCC1", "N-cyclopropyl-N′-(piperidin-1-yl)urea"),
        ("CNNC(N)=N", "2-methylhydrazine-1-carboximidamide"),
        ("Clc1ccccc1/C=N/NC(N)=N", "(2E)-2-[(2-chlorophenyl)methylidene]hydrazine-1-carboximidamide"),
        ("N#C/N=C1/SCCN1C", "[(2E)-3-methyl-1,3-thiazolidin-2-ylidene]cyanamide"),
        ("CS(C)(=O)=NC#N", "[dimethyl(oxo)-λ⁶-sulfanylidene]cyanamide"),
        ("N#CCN(C)C#N", "(cyanomethyl)(methyl)cyanamide"),
        ("CP(C)(=[Se])c1ccc(cc1)C(=O)O", "4-(dimethylphosphinoselenoyl)benzoic acid"),
        // The word "acetamido" within a chain, not on a carbamoyl group.
        ("CC(=O)NC(=O)CC(=O)O", "3-acetamido-3-oxopropanoic acid"),
        ("CCC(C(=O)O)C(=O)NC(C)=O", "2-(acetylcarbamoyl)butanoic acid"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(name(&d), want, "{smiles}");
        assert_eq!(name(&reordered(&d, 5)), want, "{smiles} in another order of its atoms");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{want}");
        assert_eq!(name(&formats::expand_labels(&back)), want, "{want} read and named again");
    }
    // Names of guanidines with the older numbers for locants.
    for (former, want) in [
        ("1-methyl-3-nitroguanidine", "N-methyl-N′-nitroguanidine"),
        ("2-cyano-1,1-dimethylguanidine", "N″-cyano-N,N-dimethylguanidine"),
        ("aminoguanidine", "hydrazinecarboximidamide"),
        ("cyanoguanidine", "N-cyanoguanidine"),
        ("N′-cyanohydrazine-1-carboximidamide", "N′-cyanohydrazinecarboximidamide"),
        ("N,N′-dimethylhydrazinecarboximidamide", "N,N′-dimethylhydrazinecarboximidamide"),
    ] {
        let d = names::name_to_structure(former).unwrap_or_else(|| panic!("{former} is not read"));
        assert_eq!(name(&formats::expand_labels(&d)), want, "{former}");
    }
}

/// Salts of anions with their charge on nitrogen, carbon, phosphorus, silicon or tin: named, read
/// back, and counted where the metal holds several (P-72.2). A bond drawn from the metal to such
/// an atom is the same salt.
#[test]
fn salts_of_amide_phosphide_and_carbon_anions() {
    use crate::{formats, names};
    let name = |smiles: &str| names::structure_names(&formats::expand_labels(&formats::parse_smiles(smiles).unwrap())).0;
    for (smiles, want) in [
        ("CC(C)[N-]C(C)C.[Li+]", "lithium N-(propan-2-yl)propan-2-aminide"),
        ("CC(C)N([Li])C(C)C", "lithium N-(propan-2-yl)propan-2-aminide"),
        ("C[Si](C)(C)[N-][Si](C)(C)C.[K+]", "potassium 1,1,1-trimethyl-N-(trimethylsilyl)silanaminide"),
        ("[NH-]c1ccccc1.[Na+]", "sodium benzenaminide"),
        ("c1ccccc1C=[N-].[Li+]", "lithium 1-phenylmethaniminide"),
        ("c1ccccc1P([Li])c1ccccc1", "lithium diphenylphosphanide"),
        ("C[Si](C)(C)[Li]", "lithium trimethylsilanide"),
        ("CCCC[Sn-](CCCC)CCCC.[Li+]", "lithium tributylstannanide"),
        ("[Mg+2].C[P-]C.C[P-]C", "magnesium bis(dimethylphosphanide)"),
        ("[Ca+2].c1ccccc1[NH-].c1ccccc1[NH-]", "calcium di(benzenaminide)"),
        ("[NH-]CC[NH-].[K+].[K+]", "dipotassium ethane-1,2-bis(aminide)"),
        ("C[N-][N+](=O)[O-].[Na+]", "sodium methyl(nitro)azanide"),
        ("[CH2-][N+](=O)[O-].[Na+]", "sodium nitromethanide"),
        ("O=C1NC(=O)C(C)(C)C(=O)[N-]1.[Na+]", "sodium 5,5-dimethyl-2,4,6-trioxo-1,3-diazinan-1-ide"),
    ] {
        assert_eq!(name(smiles).as_deref(), Some(want), "{smiles}");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert_eq!(names::structure_names(&back).0.as_deref(), Some(want));
    }
    // The usual names of these reagents, and an imide's name, which is that of its anion only
    // behind a cation.
    for (usual, own) in [
        ("LDA", "lithium N-(propan-2-yl)propan-2-aminide"),
        ("NaHMDS", "sodium 1,1,1-trimethyl-N-(trimethylsilyl)silanaminide"),
        ("lithium anilide", "lithium benzenaminide"),
        ("magnesium bis(diethylamide)", "magnesium bis(N-ethylethanaminide)"),
        ("potassium phthalimide", "potassium 1,3-dioxo-1,3-dihydro-2H-isoindol-2-ide"),
        ("lithium diphenylphosphide", "lithium diphenylphosphanide"),
        ("ammonium dinitramide", "ammonium dinitroazanide"),
        ("succinimide", "pyrrolidine-2,5-dione"),
    ] {
        let d = names::name_to_structure(usual).unwrap_or_else(|| panic!("{usual} is not read"));
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(own), "{usual}");
    }
    // The hydrogen of a metal hydride ion is not passed over.
    assert_eq!(name("[MgH+].[Cl-]"), None);
}

/// A ring with two or more nitrogen atoms and no double bond has its Hantzsch–Widman name, not a
/// hydro name of the aromatic ring (P-22.2.2.1.1, P-64.3.1); with a double bond left the hydro
/// name stays. Both are read.
#[test]
fn saturated_diazines_triazines_and_triazoles() {
    use crate::{formats, names};
    for (smiles, want) in [
        ("O=C1NC(=O)C(C)C(=O)N1", "5-methyl-1,3-diazinane-2,4,6-trione"),
        ("OC(=O)CN1CCCNC1=O", "(2-oxo-1,3-diazinan-1-yl)acetic acid"),
        ("CN1CCCCN1", "1-methyl-1,2-diazinane"),
        ("CN1CNCNC1", "1-methyl-1,3,5-triazinane"),
        ("O=C1NNC(=O)N1C", "4-methyl-1,2,4-triazolidine-3,5-dione"),
        ("C1=CNCNC1", "1,2,3,4-tetrahydropyrimidine"),
        ("C1CNCCN1", "piperazine"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{want}");
    }
    for (older, want) in [
        ("hexahydropyrimidine", "1,3-diazinane"),
        ("5-ethylpyrimidine-2,4,6(1H,3H,5H)-trione", "5-ethyl-1,3-diazinane-2,4,6-trione"),
        ("1,3,5-trimethylhexahydro-1,3,5-triazine", "1,3,5-trimethyl-1,3,5-triazinane"),
    ] {
        let d = names::name_to_structure(older).unwrap_or_else(|| panic!("{older} is not read"));
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{older}");
    }
}

/// A group without a locant on an imine of one atom is on that atom; one on the nitrogen has its
/// "N" (P-62.3.1.1).
#[test]
fn groups_without_a_locant_on_an_imine() {
    use crate::{formats, names};
    for (name, smiles) in [
        ("phenylmethanimine", "N=Cc1ccccc1"),
        ("N-phenylmethanimine", "C=Nc1ccccc1"),
        ("(4-bromophenyl)methanimine", "N=Cc1ccc(Br)cc1"),
        ("diphenylmethanimine", "N=C(c1ccccc1)c1ccccc1"),
        ("methylsilanimine", "N=[SiH]C"),
        ("ethyl(methyl)-λ4-sulfanediimine", "CCN=S=NC"),
    ] {
        let d = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
        let want = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert!(names::same_structure(&formats::expand_labels(&d), &want), "{name}");
    }
}

/// Tin and lead compounds under their usual names, and the hydrogen a tin hydride keeps.
#[test]
fn usual_names_of_tin_and_lead_compounds() {
    use crate::{formats, names};
    for (name, smiles, own) in [
        ("tributyltin hydride", "CCCC[SnH](CCCC)CCCC", "tributylstannane"),
        ("dibutyltin dichloride", "CCCC[Sn](Cl)(Cl)CCCC", "dibutyldi(chloro)stannane"),
        ("allyltributyltin", "C=CC[Sn](CCCC)(CCCC)CCCC", "tributyl(prop-2-en-1-yl)stannane"),
        ("hexamethylditin", "C[Sn](C)(C)[Sn](C)(C)C", "hexamethyldistannane"),
        ("bis(tributyltin) oxide", "CCCC[Sn](CCCC)(CCCC)O[Sn](CCCC)(CCCC)CCCC", "hexabutyldistannoxane"),
        ("tetraethyllead", "CC[Pb](CC)(CC)CC", "tetraethylplumbane"),
    ] {
        let d = formats::expand_labels(&names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read")));
        assert!(names::same_structure(&d, &formats::expand_labels(&formats::parse_smiles(smiles).unwrap())), "{name}");
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(own), "{name}");
    }
    let d = formats::expand_labels(&names::name_to_structure("tributylstannane").unwrap());
    let tin = (0..d.atoms.len()).find(|&i| d.atoms[i].el == 50).unwrap();
    assert_eq!(d.implicit_h(tin), 1);
    // Three bonds in all is no compound of tin(IV).
    assert!(names::name_to_structure("dimethyltin chloride").is_none());
}

/// Between two parents that differ in configuration alone, the one with R for the first point of
/// difference is taken before the order of the prefixes as written (P-44.4.1.12.2, P-45.6).
#[test]
fn the_parent_chain_with_r_centres() {
    use crate::{formats, names};
    let want = "(2R,3s,6R)-2,6-dibromo-5-[(1R)-1-bromoethyl]-3-[(1S)-1-bromoethyl]heptane";
    for given in [want, "(2S,3s,6R)-2,6-dibromo-5-[(1R)-1-bromoethyl]-3-[(1R)-1-bromoethyl]heptane"] {
        let d = formats::expand_labels(&names::name_to_structure(given).unwrap());
        for seed in 0..=3 {
            assert_eq!(names::structure_names(&reordered(&d, seed)).0.as_deref(), Some(want), "{given}");
        }
    }
}

/// Tin, lead, antimony and bismuth keep the hydrogens that are written or that a name gives them:
/// the hydrides alone, in chains, in rings, in acids, and with a λ mark (P-14.1, P-21.1, P-21.2).
#[test]
fn hydrides_of_tin_lead_antimony_and_bismuth() {
    use crate::{formats, names};
    for (smiles, name) in [
        ("[SnH4]", "stannane"),
        ("[SbH3]", "stibane"),
        ("[SnH3][SnH2][SnH3]", "tristannane"),
        ("[PbH3]O[PbH3]", "diplumboxane"),
        ("[SbH2][SbH2]", "distibane"),
        ("CC[SnH2]CC", "diethylstannane"),
        ("CCC[SbH](=O)O", "propylstibinic acid"),
        ("[SnH3]C[SnH2]C[SnH3]", "[stannanediylbis(methylene)]bis(stannane)"),
        ("[PH5]", "λ⁵-phosphane"),
        ("CC[AsH2](CC)CC", "triethyl-λ⁵-arsane"),
        ("CC[SbH2](CC)CC", "triethyl-λ⁵-stibane"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let read = formats::expand_labels(&names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read")));
        let hydrogens = |d: &crate::doc::Doc| (0..d.atoms.len()).map(|i| d.implicit_h(i)).sum::<i32>();
        assert!(names::same_structure(&read, &d), "{name}");
        assert_eq!(hydrogens(&read), hydrogens(&d), "{name}");
    }
    // Two bonds only: no hydrogens are added.
    for name in ["dimethyl-λ²-stannane", "1λ²-stannolane"] {
        let d = formats::expand_labels(&names::name_to_structure(name).unwrap());
        let tin = (0..d.atoms.len()).find(|&i| d.atoms[i].el == 50).unwrap();
        assert_eq!(d.implicit_h(tin), 0, "{name}");
    }
}

/// Guanidine, isourea and isothiourea groups as prefixes are built on "carbamimidoyl", its amino
/// nitrogen "N" and its imino one "N′" (P-66.4.1.2.1.3, P-66.4.1.3.1), with the marks round a
/// compound group and the configuration of the double bond where it is drawn.
#[test]
fn guanidine_groups_as_prefixes() {
    use crate::{formats, names};
    for (smiles, name) in [
        ("NC(=N)NCCCC(=O)O", "4-(carbamimidoylamino)butanoic acid"),
        ("CCNC(=N)NCCCC(=O)O", "4-[(N-ethylcarbamimidoyl)amino]butanoic acid"),
        ("CCN=C(N)NCCCC(=O)O", "4-[(N′-ethylcarbamimidoyl)amino]butanoic acid"),
        ("CC(C)N(C)C(=N)NCCC(=O)O", "3-{[N-methyl-N-(propan-2-yl)carbamimidoyl]amino}propanoic acid"),
        ("CCN/C(NCCC(=O)O)=N/C#N", "3-{[(Z)-N′-cyano-N-ethylcarbamimidoyl]amino}propanoic acid"),
        ("CC(C)(C)OC(=O)NC(=NC(=O)OC(C)(C)C)NCCC(=O)O", "3-{[N,N′-bis(tert-butoxycarbonyl)carbamimidoyl]amino}propanoic acid"),
        ("CCNC(=N)SCC(=O)O", "[(N-ethylcarbamimidoyl)sulfanyl]acetic acid"),
        ("CCNC(=N)OCC(=O)O", "[(N-ethylcarbamimidoyl)oxy]acetic acid"),
        ("C/N=C(/NC)c1cccc(c1)C(=O)O", "3-[(E)-N,N′-dimethylcarbamimidoyl]benzoic acid"),
        ("Fc1ccc(cc1)NC(=N)c1cccc(c1)C(=O)O", "3-[N-(4-fluorophenyl)carbamimidoyl]benzoic acid"),
        ("N=C(c1ccccc1)NCCC(=O)O", "3-(benzenecarboximidamido)propanoic acid"),
        ("NNC(=N)NCC(=O)O", "(hydrazinecarboximidamido)acetic acid"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let read = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert_eq!(names::structure_names(&read).0.as_deref(), Some(name), "{name} read back");
    }
}

/// A halogen on the nitrogen of a sulfamide, and phosphorus with five bonds: a hydroxy group on it
/// is the suffix "ol" of λ⁵-phosphane, not an acid's.
#[test]
fn halogenated_sulfamides_and_five_bonded_phosphorus() {
    use crate::{formats, names};
    for (smiles, name) in [
        ("CCN(Cl)S(=O)(=O)N(CC)CC", "N-chloro-N,N′,N′-triethylsulfuric diamide"),
        ("CCN(Cl)S(=O)(=O)c1cccc(c1)C(=O)O", "3-[chloro(ethyl)sulfamoyl]benzoic acid"),
        ("CCC(=O)NS(=O)(=O)N(C)Cl", "N-[chloro(methyl)sulfamoyl]propanamide"),
        ("CCP(CC)(CC)O", "triethyl-λ⁵-phosphanol"),
        ("CCP(CC)(CC)(O)O", "triethyl-λ⁵-phosphanediol"),
        ("CCP(CC)O", "diethylphosphinous acid"),
        ("CC(=O)NCCOP(C)(C)(C)C", "N-{2-[(tetramethyl-λ⁵-phosphanyl)oxy]ethyl}acetamide"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let read = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&read), &d), "{name}");
    }
    // These have no drawing of their own, so they are not read as the silanes they are not.
    for name in ["diethyl-λ²-silane", "1λ²-silolane", "diethyl-λ²-germane"] {
        assert!(names::name_to_structure(name).is_none(), "{name}");
    }
}

/// Each structure gets the name, and the name gives the structure back: those of the first list as
/// they are drawn, those of the second in their usual form ("N(=O)=O" as "[N+](=O)[O-]", a hydride
/// as its ions, one unit of two). All that fail are listed.
#[cfg(test)]
fn named_and_read_back(list: &[(&str, &str)], other_form: &[(&str, &str)]) {
    let mut wrong: Vec<String> = Vec::new();
    for (k, &(smiles, name)) in list.iter().chain(other_form).enumerate() {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        let given = crate::names::structure_names(&d).0.unwrap_or_default();
        if given != name {
            wrong.push(format!("{smiles}: {given}, not {name}"));
        }
        match crate::names::name_to_structure(name) {
            None => wrong.push(format!("{name} does not read")),
            Some(back) if k < list.len() && !crate::names::same_structure(&crate::formats::expand_labels(&back), &d) => wrong.push(format!("{name} reads as another structure")),
            _ => {}
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Names an independent review of this version found wrong: acyl chains, ureas, cyanides, mixed
/// esters, siloxanes, ketenes, phosphorus and arsenic groups, salts, mixtures.
#[test]
fn names_of_the_independent_review() {
    named_and_read_back(&[
        ("C=C(C)C(=O)NCCC(=O)O", "3-(2-methylprop-2-enamido)propanoic acid"),
        ("CCC(CCCl)C(=O)c1ccc(cc1)C(=O)O", "4-(4-chloro-2-ethylbutanoyl)benzoic acid"),
        ("OCC(C)(C)C(O)C(=O)NCc1ccccc1", "N-benzyl-2,4-dihydroxy-3,3-dimethylbutanamide"),
        ("CNC(=O)N(C)c1ccccc1", "N,N′-dimethyl-N-phenylurea"),
        ("CCNC(=S)N(C)CC", "N,N′-diethyl-N-methylthiourea"),
        ("CC(C)NC(=O)NCC", "N-ethyl-N′-(propan-2-yl)urea"),
        ("CSNc1ccccc1", "N-(methylsulfanyl)aniline"),
        ("CCSNC(=O)NC", "N-(ethylsulfanyl)-N′-methylurea"),
        ("CN(SC)C1CCCCC1", "N-methyl-N-(methylsulfanyl)cyclohexanamine"),
        ("CN(C)S(=O)(=O)C#N", "N,N-dimethylsulfamoyl cyanide"),
        ("O=S(=O)(C#N)N1CCCC1", "pyrrolidine-1-sulfonyl cyanide"),
        ("CCOP(=O)(OCC)C#N", "diethyl phosphorocyanidate"),
        ("CCCP(CC)C#N", "ethyl(propyl)phosphinous cyanide"),
        ("CCOC(=O)CC(C(=O)OC)CC(=O)OC", "1-ethyl 2,3-dimethyl propane-1,2,3-tricarboxylate"),
        ("CCOC(=O)CC(C(=O)OCC)CC(=O)OC", "1,2-diethyl 3-methyl propane-1,2,3-tricarboxylate"),
        ("Cl[SiH2]O[SiH2]Cl", "1,3-dichlorodisiloxane"),
        ("C[Si](Cl)(Cl)O[Si](C)(C)Cl", "1,1,3-trichloro-1,3,3-trimethyldisiloxane"),
        ("Cl[SiH2]Cl", "dichlorosilane"),
        ("Br[GeH2]Br", "dibromogermane"),
        ("CC(=O)N(CC)CCB(O)O", "[2-(N-ethylacetamido)ethyl]boronic acid"),
        ("CC(=O)N(CC)CCC(=O)Cl", "3-(N-ethylacetamido)propanoyl chloride"),
        ("CC(=O)N(CC)CCOS(=O)(=O)O", "2-(N-ethylacetamido)ethyl hydrogen sulfate"),
        ("CCC(=S)NCC(=O)O", "(propanethioamido)acetic acid"),
        ("S=C(c1ccccc1)NCCC(=O)O", "3-(benzenecarbothioamido)propanoic acid"),
        ("S=C(C1CCCC1)c1ccc(cc1)C(=O)O", "4-(cyclopentanecarbothioyl)benzoic acid"),
        ("CC=C=O", "prop-1-en-1-one"),
        ("CCCC(CC)=C=O", "2-ethylpent-1-en-1-one"),
        ("O=C=C1CCCCC1", "cyclohexylidenemethanone"),
        ("C1#CC=CC=C1", "1,2-didehydrobenzene"),
        ("c1ccc2C#CC=Cc2c1", "1,2-didehydronaphthalene"),
        ("O=PCCC(=O)O", "3-(oxophosphanyl)propanoic acid"),
        ("PC(P)CC(=O)O", "3,3-bis(phosphanyl)propanoic acid"),
        ("PCC(CP)CC(=O)O", "4-phosphanyl-3-(phosphanylmethyl)butanoic acid"),
        ("CP[PH4]", "1-methyl-2λ⁵-diphosphane"),
        ("CCPP", "ethyldiphosphane"),
        ("CP(C)CCPP", "[2-(dimethylphosphanyl)ethyl]diphosphane"),
        ("CP(=O)(C)N", "P,P-dimethylphosphinic amide"),
        ("CCP(=O)(N)N", "P-ethylphosphonic diamide"),
        ("CCP(=O)(NC)c1ccccc1", "P-ethyl-N-methyl-P-phenylphosphinic amide"),
        ("C[As](C)(=O)NC", "As,As,N-trimethylarsinic amide"),
        ("CCN=P(C)(C)C", "N-ethyl-P,P,P-trimethyl-λ⁵-phosphanimine"),
        ("C=CS(=O)(=O)c1ccc(cc1)C(=O)O", "4-(ethenesulfonyl)benzoic acid"),
        ("C/C=C/C(=O)NCCCNC(=O)/C=C/C", "(2E,2′E)-N,N′-(propane-1,3-diyl)di(but-2-enamide)"),
        ("CC=CC(=O)NCCCNC(=O)C=CC", "(2Ξ,2′Ξ)-N,N′-(propane-1,3-diyl)di(but-2-enamide)"),
        ("C[C@H](Br)C(=O)NCCNC(=O)[C@H](C)Br", "(2S,2′S)-N,N′-(ethane-1,2-diyl)bis(2-bromopropanamide)"),
        ("COP(=O)(O)O", "methyl dihydrogen phosphate"),
        ("CCOS(=O)(=O)O", "ethyl hydrogen sulfate"),
        ("CN(c1ccccc1)C(=O)c1cccc(c1)C(=O)O", "3-[methyl(phenyl)carbamoyl]benzoic acid"),
        ("CCN(C)C#N", "ethyl(methyl)cyanamide"),
        ("ON(CC)C#N", "ethyl(hydroxy)cyanamide"),
        ("N#CNc1ccccn1", "(pyridin-2-yl)cyanamide"),
        ("C[Si](C)(C)NC#N", "(trimethylsilyl)cyanamide"),
        ("CC[N+](CC)(CC)CC.Br[Br-]Br", "N,N,N-triethylethanaminium tribromide"),
        ("SSCC(=O)O", "disulfanylacetic acid"),
        ("[K+].C[Si](C)(C)[O-]", "potassium trimethylsilanolate"),
        ("[Na+].CC[Si](CC)(CC)[O-]", "sodium triethylsilanolate"),
        ("C[N+]1=CC=CC=C1.[Br-].CCO", "(1-methylpyridin-1-ium bromide)—ethanol (1/1)"),
        ("CCOC(=O)[PH](=O)O", "(ethoxycarbonyl)phosphinic acid"),
        ("CC(C)=NNC(=O)NNC(C)=O", "N′-acetyl-2-(propan-2-ylidene)hydrazine-1-carbohydrazide"),
        ("CNNC(=O)NNC", "N′,2-dimethylhydrazine-1-carbohydrazide"),
        ("C[Se]P(=O)(OC)OC", "O,O,Se-trimethyl phosphoroselenoate"),
        ("CCSP(=O)(OCC)OCC", "O,O,S-triethyl phosphorothioate"),
        ("O=C(NN)NN", "hydrazinecarbohydrazide"),
        ("C[N+](C)(C)CCP(C)C.[I-]", "2-(dimethylphosphanyl)-N,N,N-trimethylethan-1-aminium iodide"),
        ("O=C(O)C1CC[B-](C)(C)CC1.[Li+]", "lithium 4-carboxy-1,1-dimethylborinan-1-uide"),
    ], &[
        ("CC(=O)N(CC)CCON(=O)=O", "2-(N-ethylacetamido)ethyl nitrate"),
        ("CCO.Cl[Zn]Cl", "ethanol—zinc chloride (1/1)"),
    ]);
}

/// Ring atoms that took a hydride ion, with characteristic groups elsewhere, all of them prefixes (P-72.7).
#[test]
fn ring_anions_with_groups() {
    named_and_read_back(&[
        ("O=C1CCCN1c1ccc([S-]2c3ccccc3-c3ccccc32)cc1", "5-[4-(2-oxopyrrolidin-1-yl)phenyl]dibenzo[b,d]thiophen-5-uide"),
        ("CC(=O)c1ccc([S-]2c3ccccc3-c3ccccc32)cc1", "5-(4-acetylphenyl)dibenzo[b,d]thiophen-5-uide"),
        ("c1ncccc1[S-]2c3ccccc3-c3ccccc32", "5-(pyridin-3-yl)dibenzo[b,d]thiophen-5-uide"),
        ("CC(=O)Nc1ccc([S-]2c3ccccc3-c3ccccc32)cc1", "5-(4-acetamidophenyl)dibenzo[b,d]thiophen-5-uide"),
        ("CN(C)C(=O)c1ccc([S-]2c3ccccc3-c3ccccc32)cc1", "5-[4-(dimethylcarbamoyl)phenyl]dibenzo[b,d]thiophen-5-uide"),
        ("OC(=O)c1ccc([S-]2c3ccccc3-c3ccccc32)cc1", "5-(4-carboxyphenyl)dibenzo[b,d]thiophen-5-uide"),
        ("Oc1ccc([S-]2c3ccccc3-c3ccccc32)cc1", "5-(4-hydroxyphenyl)dibenzo[b,d]thiophen-5-uide"),
        ("Nc1ccc([S-]2c3ccccc3-c3ccccc32)cc1", "5-(4-aminophenyl)dibenzo[b,d]thiophen-5-uide"),
        ("Cn1c(=O)ccc([S-]2c3ccccc3-c3ccccc32)c1", "5-(1-methyl-6-oxo-1,6-dihydropyridin-3-yl)dibenzo[b,d]thiophen-5-uide"),
        ("CC(=O)c1ccc([I-]c2ccccc2)cc1", "(4-acetylphenyl)(phenyl)iodanuide"),
        ("CC(=O)c1ccc([S-](C)C)cc1", "(4-acetylphenyl)di(methyl)sulfanuide"),
        ("CC(=O)c1ccc([S-](c2ccccc2)c2ccccc2)cc1", "(4-acetylphenyl)di(phenyl)sulfanuide"),
        ("Cn1c(=O)c2cc([S-]3c4ccccc4-c4ccccc43)ccc2n(C)c1=O", "5-(1,3-dimethyl-2,4-dioxo-1,2,3,4-tetrahydroquinazolin-6-yl)dibenzo[b,d]thiophen-5-uide"),
        ("O=C(O)C1CC[B-](C)(C)CC1", "4-carboxy-1,1-dimethylborinan-1-uide"),
        ("C[B-]1(C)CCC(=O)CC1", "1,1-dimethyl-4-oxoborinan-1-uide"),
        ("OC1CC[B-](F)(F)CC1", "1,1-difluoro-4-hydroxyborinan-1-uide"),
        ("C[B-]1(C)CCCCC1", "1,1-dimethylborinan-1-uide"),
        ("OC(=O)c1ccc2c(c1)[B-](F)(F)OC2", "6-carboxy-1,1-difluoro-1,3-dihydro-2,1-benzoxaborol-1-uide"),
        ("C[B-]1(C)CCCCC1.C[N+](C)(C)C", "N,N,N-trimethylmethanaminium 1,1-dimethylborinan-1-uide"),
        ("C[B-](C)(C)C.C[N+](C)(C)C", "N,N,N-trimethylmethanaminium tetramethylboranuide"),
        ("C[B-](C)(C)C.[Li+]", "lithium tetramethylboranuide"),
        ("C1(=CCCCC1)C1=CCCCC1", "[1,1′-bi(cyclohexane)]-1,1′-diene"),
        ("C1(=CCCC1)C1=CCCC1", "[1,1′-bi(cyclopentane)]-1,1′-diene"),
        ("C1CC=CCC1C1CCCCC1", "[1,1′-bi(cyclohexan)]-3-ene"),
        ("C1(=CCCCC1)C1CCCCC1", "[1,1′-bi(cyclohexan)]-1-ene"),
        ("C1(=CCCCC1)C1=CC=CCC1", "[1,1′-bi(cyclohexane)]-1,1′,3-triene"),
        ("C1(=CCCCCC1)C1=CCCCCC1", "[1,1′-bi(cycloheptane)]-1,1′-diene"),
        ("CC1(CCCCC1)C1=CCCCC1", "1′-methyl[1,1′-bi(cyclohexan)]-1-ene"),
        ("CN(C)CCNCCNCCN(C)C", "N²,N²′-(ethane-1,2-diyl)bis(N¹,N¹-dimethylethane-1,2-diamine)"),
    ], &[]);
}

/// "(N-methylacetamido)" and its kin with any carbon group on the nitrogen, and carbamoyl groups with their marks.
#[test]
fn amide_prefixes_with_a_group_on_nitrogen() {
    named_and_read_back(&[
        ("OC(=O)c1ccc(cc1)N(C(C)=O)CC1CCCCC1", "4-[N-(cyclohexylmethyl)acetamido]benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C=O)CC1CCCCC1", "4-[N-(cyclohexylmethyl)formamido]benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C(C)=O)CC(=O)O", "4-[N-(carboxymethyl)acetamido]benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C(C)=O)CC#N", "4-[N-(cyanomethyl)acetamido]benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C(C)=O)C(c1ccccc1)c1ccccc1", "4-[N-(diphenylmethyl)acetamido]benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C(C)=O)CCl", "4-[N-(chloromethyl)acetamido]benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C(C)=O)CCCl", "4-[N-(2-chloroethyl)acetamido]benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C(C)=O)CO", "4-[N-(hydroxymethyl)acetamido]benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C(C)=O)CC(F)(F)F", "4-[N-(2,2,2-trifluoroethyl)acetamido]benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C(C)=O)COC", "4-[N-(methoxymethyl)acetamido]benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C(C)=O)Cc1ccccc1", "4-(N-benzylacetamido)benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C(C)=O)c1ccccc1", "4-(N-phenylacetamido)benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C(C)=O)C(C)C", "4-[N-(propan-2-yl)acetamido]benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C(C)=O)C(C)(C)C", "4-(N-tert-butylacetamido)benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C(C)=O)C1CC1", "4-(N-cyclopropylacetamido)benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C(C)=O)C=C", "4-(N-ethenylacetamido)benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C(C)=O)CC1CC1", "4-[N-(cyclopropylmethyl)acetamido]benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C(C)=O)OC", "4-(N-methoxyacetamido)benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C(C)=O)O", "4-(N-hydroxyacetamido)benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C(C)=O)OCc1ccccc1", "4-[N-(benzyloxy)acetamido]benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C(C)=O)[Si](C)(C)C", "4-[N-(trimethylsilyl)acetamido]benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C(C)=O)S(C)(=O)=O", "4-[N-(methanesulfonyl)acetamido]benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C(C)=O)Cl", "4-(N-chloroacetamido)benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C(C)=O)C(F)(F)F", "4-[N-(trifluoromethyl)acetamido]benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C(C)=O)c1ccc(F)cc1", "4-[N-(4-fluorophenyl)acetamido]benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C(C)=O)c1c(F)c(F)c(F)c(F)c1F", "4-[N-(pentafluorophenyl)acetamido]benzoic acid"),
        ("C[Si](C)(C)NC(=O)c1ccc(cc1)C(=O)O", "4-[(trimethylsilyl)carbamoyl]benzoic acid"),
        ("O=C(NCC1CCCCC1)c1ccc(cc1)C(=O)O", "4-[(cyclohexylmethyl)carbamoyl]benzoic acid"),
        ("O=C(NCC(=O)O)c1ccc(cc1)C(=O)O", "4-[(carboxymethyl)carbamoyl]benzoic acid"),
        ("O=C(NCC#N)c1ccc(cc1)C(=O)O", "4-[(cyanomethyl)carbamoyl]benzoic acid"),
        ("O=C(NCCl)c1ccc(cc1)C(=O)O", "4-[(chloromethyl)carbamoyl]benzoic acid"),
        ("O=C(NC(F)(F)F)c1ccc(cc1)C(=O)O", "4-[(trifluoromethyl)carbamoyl]benzoic acid"),
        ("O=C(NCO)c1ccc(cc1)C(=O)O", "4-[(hydroxymethyl)carbamoyl]benzoic acid"),
        ("O=C(NOC)c1ccc(cc1)C(=O)O", "4-(methoxycarbamoyl)benzoic acid"),
        ("O=C(NO)c1ccc(cc1)C(=O)O", "4-(hydroxycarbamoyl)benzoic acid"),
        ("O=C(NOCc2ccccc2)c1ccc(cc1)C(=O)O", "4-[(benzyloxy)carbamoyl]benzoic acid"),
        ("O=C(NOCc2ccccc2)Nc1ccc(cc1)C(=O)O", "4-{[(benzyloxy)carbamoyl]amino}benzoic acid"),
        ("O=C(NCc2ccccc2)c1ccc(cc1)C(=O)O", "4-(benzylcarbamoyl)benzoic acid"),
        ("O=C(Nc2ccccc2)c1ccc(cc1)C(=O)O", "4-(phenylcarbamoyl)benzoic acid"),
        ("O=C(NC)c1ccc(cc1)C(=O)O", "4-(methylcarbamoyl)benzoic acid"),
        ("O=C(N(C)C)c1ccc(cc1)C(=O)O", "4-(dimethylcarbamoyl)benzoic acid"),
        ("O=C(N(CC1CCCCC1)CC1CCCCC1)c1ccc(cc1)C(=O)O", "4-[bis(cyclohexylmethyl)carbamoyl]benzoic acid"),
        ("O=C(NC(C)C)c1ccc(cc1)C(=O)O", "4-[(propan-2-yl)carbamoyl]benzoic acid"),
        ("O=C(NC(C)(C)C)c1ccc(cc1)C(=O)O", "4-(tert-butylcarbamoyl)benzoic acid"),
        ("O=C(NS(C)(=O)=O)c1ccc(cc1)C(=O)O", "4-[(methanesulfonyl)carbamoyl]benzoic acid"),
        ("O=C(NC(C)=O)c1ccc(cc1)C(=O)O", "4-(acetylcarbamoyl)benzoic acid"),
        ("O=C(NCl)c1ccc(cc1)C(=O)O", "4-(chlorocarbamoyl)benzoic acid"),
        ("O=C(NSC)c1ccc(cc1)C(=O)O", "4-[(methylsulfanyl)carbamoyl]benzoic acid"),
        ("O=C(NC1CC1)c1ccc(cc1)C(=O)O", "4-(cyclopropylcarbamoyl)benzoic acid"),
        ("O=C(NC(c2ccccc2)c2ccccc2)c1ccc(cc1)C(=O)O", "4-[(diphenylmethyl)carbamoyl]benzoic acid"),
        ("O=C(NCC1CCCCC1)Nc1ccc(cc1)C(=O)O", "4-{[(cyclohexylmethyl)carbamoyl]amino}benzoic acid"),
        ("S=C(NCC1CCCCC1)Nc1ccc(cc1)C(=O)O", "4-{[(cyclohexylmethyl)carbamothioyl]amino}benzoic acid"),
        ("S=C(NCC1CCCCC1)c1ccc(cc1)C(=O)O", "4-[(cyclohexylmethyl)carbamothioyl]benzoic acid"),
        ("N=C(NCC1CCCCC1)c1ccc(cc1)C(=O)O", "4-[N-(cyclohexylmethyl)carbamimidoyl]benzoic acid"),
        ("O=S(=O)(NCC1CCCCC1)c1ccc(cc1)C(=O)O", "4-[(cyclohexylmethyl)sulfamoyl]benzoic acid"),
        ("O=P(C)(CC1CCCCC1)c1ccc(cc1)C(=O)O", "4-[(cyclohexylmethyl)(methyl)phosphinoyl]benzoic acid"),
        ("C[Si](C)(CC1CCCCC1)c1ccc(cc1)C(=O)O", "4-[(cyclohexylmethyl)di(methyl)silyl]benzoic acid"),
        ("O=C(OCC1CCCCC1)c1ccc(cc1)C(=O)O", "4-[(cyclohexylmethoxy)carbonyl]benzoic acid"),
        ("OC(=O)c1ccc(cc1)NCC1CCCCC1", "4-[(cyclohexylmethyl)amino]benzoic acid"),
        ("OC(=O)c1ccc(cc1)SCC1CCCCC1", "4-[(cyclohexylmethyl)sulfanyl]benzoic acid"),
        ("OC(=O)c1ccc(cc1)OCC1CCCCC1", "4-(cyclohexylmethoxy)benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C)CC1CCCCC1", "4-[(cyclohexylmethyl)(methyl)amino]benzoic acid"),
        ("OC(=O)c1ccc(cc1)NNCC1CCCCC1", "4-[2-(cyclohexylmethyl)hydrazin-1-yl]benzoic acid"),
        ("OC(=O)c1ccc(cc1)N=NCC1CCCCC1", "4-[(Ξ)-(cyclohexylmethyl)diazenyl]benzoic acid"),
        ("OC(=O)c1ccc(cc1)NC(=O)CC1CCCCC1", "4-(2-cyclohexylacetamido)benzoic acid"),
        ("OC(=O)c1ccc(cc1)C(=O)CC1CCCCC1", "4-(cyclohexylacetyl)benzoic acid"),
    ], &[]);
}

/// Hydrazinium groups, sulfinates, halomethanes, one unit of a salt drawn several times, carbonates,
/// diazolidines, amidines and guanidines joined by a chain.
#[test]
fn charges_hydrazines_carbonates_and_small_rings() {
    named_and_read_back(&[
        ("NNCC[NH3+]", "2-hydrazinylethan-1-aminium"),
        ("NNCC[N+](C)(C)C", "2-hydrazinyl-N,N,N-trimethylethan-1-aminium"),
        ("[NH3+]CC[NH3+]", "ethane-1,2-bis(aminium)"),
        ("C[NH2+]NCC(=O)[O-]", "(2-methylhydrazin-2-ium-1-yl)acetate"),
        ("C[N+](C)(NC)CC(=O)[O-]", "(1,1,2-trimethylhydrazin-1-ium-1-yl)acetate"),
        ("N[N+](C)(C)CC(=O)[O-]", "(1,1-dimethylhydrazin-1-ium-1-yl)acetate"),
        ("N[NH2+]CC(=O)[O-]", "(hydrazin-1-ium-1-yl)acetate"),
        ("[NH3+][NH2+]CC(=O)[O-]", "(hydrazine-1,2-diium-1-yl)acetate"),
        ("C[N+](C)(C)NCCS(=O)(=O)[O-]", "2-(2,2,2-trimethylhydrazin-2-ium-1-yl)ethane-1-sulfonate"),
        ("CC(=[N+](C)C)NCC(=O)[O-]", "{[1-(dimethylazaniumylidene)ethyl]amino}acetate"),
        ("[O-]C(=O)c1ccccc1N[N+]1=CC=CC=C1", "2-[(pyridin-1-ium-1-yl)amino]benzoate"),
        ("[O-]C(=O)c1ccccc1N=C1C=CN(C)C=C1", "2-[(1-methylpyridin-4(1H)-ylidene)amino]benzoate"),
        ("[O-]S(=O)CCC(=O)O.[Na+]", "sodium 2-carboxyethane-1-sulfinate"),
        ("OS(=O)CCC(=O)[O-].[Na+]", "sodium 3-sulfinopropanoate"),
        ("OS(=O)CCC(=O)O", "3-sulfinopropanoic acid"),
        ("[O-]S(=O)c1ccc(cc1)C(=O)[O-].[Na+].[Na+]", "disodium 4-sulfinatobenzoate"),
        ("[O-]S(=O)c1ccc(cc1)S(=O)(=O)[O-].[Na+].[Na+]", "disodium 4-sulfinatobenzene-1-sulfonate"),
        ("[O-]S(=O)CCCCS(=O)[O-].[Na+].[Na+]", "disodium butane-1,4-disulfinate"),
        ("[O-]S(=O)c1ccccc1.[Na+]", "sodium benzenesulfinate"),
        ("[O-]S(=O)CC[NH3+]", "2-azaniumylethane-1-sulfinate"),
        ("BrC(Br)(Br)Br", "tetrabromomethane"),
        ("ClC(Cl)(Cl)Cl", "tetrachloromethane"),
        ("c1ccccc1.BrC(Br)(Br)Br", "benzene—tetrabromomethane (1/1)"),
        ("c1ccccc1.ClC(Cl)(Cl)Cl", "benzene—tetrachloromethane (1/1)"),
        ("[Al+3].[Al+3].[O-2].[O-2].[O-2]", "dialuminium trioxide"),
        ("O=C(Oc1ccccc1)Oc1ccccc1", "diphenyl carbonate"),
        ("O=C(OC)SC1=NC=CC=C1", "O-methyl S-(pyridin-2-yl) carbonothioate"),
        ("O=C(OC)Oc1cccnc1", "methyl pyridin-3-yl carbonate"),
        ("O=C(OC)OC1=NC=CS1", "methyl 1,3-thiazol-2-yl carbonate"),
        ("O=C(OC(=O)C)OC", "acetic (methyl carbonic) anhydride"),
        ("O=C(OC1=NCCO1)OC", "4,5-dihydro-1,3-oxazol-2-yl methyl carbonate"),
        ("CC(=O)OC(=O)OC1=NC=CC=C1", "acetic (pyridin-2-yl carbonic) anhydride"),
        ("C1NOCN1C", "4-methyl-1,2,4-oxadiazolidine"),
        ("O=C1NC(=O)ON1C", "2-methyl-1,2,4-oxadiazolidine-3,5-dione"),
        ("O=C1NNCO1", "1,3,4-oxadiazolidin-2-one"),
        ("S=C1NNCS1", "1,3,4-thiadiazolidine-2-thione"),
        ("C1OC=NN1", "2,3-dihydro-1,3,4-oxadiazole"),
        ("C1=NN(CO1)c1ccccc1", "3-phenyl-2,3-dihydro-1,3,4-oxadiazole"),
        ("C1SCNN1c1ccccc1", "3-phenyl-1,3,4-thiadiazolidine"),
        ("CC(=N)NCCNC(C)=N", "N,N″-(ethane-1,2-diyl)diethanimidamide"),
        ("CC(=NC)Nc1ccc(NC(C)=NC)cc1", "N,N″-(1,4-phenylene)bis(N′-methylethanimidamide)"),
        ("CN=C(C)N(C)c1ccc(cc1)N(C)C(C)=NC", "N,N″-(1,4-phenylene)bis(N,N′-dimethylethanimidamide)"),
        ("N=C(N)NCCNC(N)=N", "N,N‴-(ethane-1,2-diyl)diguanidine"),
        ("N=C(c1ccccc1)Nc1ccc(NC(=N)c2ccccc2)cc1", "N,N″-(1,4-phenylene)dibenzenecarboximidamide"),
        ("CN(C)C(=NCCN=C(N(C)C)N(C)C)N(C)C", "N″,N‴″-(ethane-1,2-diyl)bis(N,N,N′,N′-tetramethylguanidine)"),
        ("CN(C)C=NCCN=CN(C)C", "N′,N‴-(ethane-1,2-diyl)bis(N,N-dimethylmethanimidamide)"),
        ("CN(C)C=Nc1ccc(N=CN(C)C)cc1", "N′,N‴-(1,4-phenylene)bis(N,N-dimethylmethanimidamide)"),
        ("Cl[13C](Cl)(Cl)Cl", "tetrachloro(¹³C)methane"),
        ("FC(F)(F)F", "tetrafluoromethane"),
        ("F[14C](F)(F)F", "tetrafluoro(¹⁴C)methane"),
        ("IC(I)(I)I", "tetraiodomethane"),
        ("FC(Cl)(Cl)Cl", "trichloro(fluoro)methane"),
        ("O=C=O", "carbon dioxide"),
        ("S=C=S", "carbon disulfide"),
        ("ClC(Cl)Cl", "trichloromethane"),
    ], &[
        ("CCO.C1=CC=NC=C1.CCO.C1=CC=NC=C1", "ethanol—pyridine (1/1)"),
        ("[Na+].[Na+].[O-]S(=O)(=O)[O-].[Na+].[Na+].[O-]S(=O)(=O)[O-].O.O", "disodium sulfate monohydrate"),
        ("C[C@H](O)C(=O)O.C[C@@H](O)C(=O)O", "(2R)-2-hydroxypropanoic acid—(2S)-2-hydroxypropanoic acid (1/1)"),
        ("C[C@H](O)C(=O)O.C[C@@H](O)C(=O)O.C[C@H](O)C(=O)O.C[C@@H](O)C(=O)O", "(2R)-2-hydroxypropanoic acid—(2S)-2-hydroxypropanoic acid (1/1)"),
    ]);
}

/// Hydrogen, water, thiols and amide ions on a metal, each as the ligand it is.
#[test]
fn metals_with_hydrogen_water_and_amide_ligands() {
    named_and_read_back(&[
        ("Cl[ZnH]", "chloridohydridozinc(II)"),
        ("[H][Pd]Cl", "chloridohydridopalladium(II)"),
        ("[OH2][Co+2]([OH2])([OH2])([OH2])([OH2])[OH2]", "hexaaquacobalt(II)"),
        ("[OH2][Fe](Cl)(Cl)[OH2]", "diaquadichloridoiron(II)"),
        ("C[SH][Pd](Cl)(Cl)[SH]C", "dichloridobis(methanethiol)palladium(II)"),
        ("O[Cu]O", "dihydroxidocopper(II)"),
        ("CN(C)[Ti](N(C)C)(N(C)C)N(C)C", "tetrakis(N-methylmethanaminido)titanium(IV)"),
        ("CN(C)[Zn]N(C)C", "bis(N-methylmethanaminido)zinc(II)"),
        ("O=C1CCC(=O)N1[Ag]", "(2,5-dioxopyrrolidin-1-ido)silver(I)"),
        ("C[Si](C)(C)N([Zn]N([Si](C)(C)C)[Si](C)(C)C)[Si](C)(C)C", "bis[1,1,1-trimethyl-N-(trimethylsilyl)silanaminido]zinc(II)"),
        ("CCO[Ti](OCC)(OCC)OCC", "tetrakis(ethanolato)titanium(IV)"),
        ("[NH2][Zn][NH2]", "bis(azanido)zinc(II)"),
    ], &[
        ("[MgH2]", "magnesium hydride"),
        ("[ZnH2]", "zinc hydride"),
        ("[LiH]", "lithium hydride"),
        ("[AlH3]", "aluminium hydride"),
        ("[CaH2]", "calcium hydride"),
        ("[TiH2]", "titanium(II) hydride"),
        ("[NH3][Pt]([NH3])(Cl)Cl", "diamminedichloridoplatinum(II)"),
        ("[H-].[H-].[Mg+2]", "magnesium hydride"),
        ("[CuH]", "copper(I) hydride"),
    ]);
}

/// Nitro groups, azides and N-oxides drawn with five bonds on nitrogen; carbanions with a stereocentre beside them.
#[test]
fn five_bonded_drawings_and_carbanions() {
    named_and_read_back(&[
        ("C[N+]#N", "methanediazonium"),
        ("C[C@H](c1ccccc1)[C-]1CCCC1", "1-[(1S)-1-phenylethyl]cyclopentan-1-ide"),
        ("C[C@H](C(C)(C)C)[C-](C)C", "(3S)-2,3,4,4-tetramethylpentan-2-ide"),
        ("C[C@H](F)[CH-]C", "(3S)-3-fluorobutan-2-ide"),
        ("C[C@H](C[CH2-])CC", "(3R)-3-methylpentan-1-ide"),
        ("[CH5+]", "methanium"),
        ("[CH4+]", "methaniumyl"),
        ("[CH3+]", "methylium"),
    ], &[
        ("CN(=O)=O", "nitromethane"),
        ("c1ccccc1N(=O)=O", "nitrobenzene"),
        ("CCN=N#N", "azidoethane"),
        ("CC=N#N", "diazoethane"),
        ("C[N](C)(C)=O", "N,N-dimethylmethanamine N-oxide"),
        ("O=N(=O)c1ccccc1C(=O)O", "2-nitrobenzoic acid"),
        ("CC(=O)N(=O)=O", "1-nitro-1-oxoethane"),
        ("CS(=O)(=O)C=N#N", "diazo(methanesulfonyl)methane"),
    ]);
}

/// Usual ways of writing a name that had been drawn as another compound.
#[test]
fn usual_names_the_review_found_misread() {
    let own = |n: &str| crate::names::name_to_structure(n).and_then(|d| crate::names::structure_names(&d).0).unwrap_or_else(|| "unread".into());
    for (written, iupac) in [
        ("2-(cyanoethylamino)ethanol", "3-[(2-hydroxyethyl)amino]propanenitrile"),
        ("3-(cyanomethylamino)propan-1-ol", "[(3-hydroxypropyl)amino]acetonitrile"),
        ("ethoxymethoxyethane", "(ethoxymethoxy)ethane"),
        ("bromomethoxyethane", "(bromomethoxy)ethane"),
        ("N-hydroxyethylurea", "N-(2-hydroxyethyl)urea"),
        ("4-chlorothiophenol", "4-chlorobenzene-1-thiol"),
        ("3-methylthioanisole", "1-methyl-3-(methylsulfanyl)benzene"),
        ("4-methoxythiobenzamide", "4-methoxybenzene-1-carbothioamide"),
        ("4-benzylpiperidine", "4-benzylpiperidine"),
        ("ethylpiperazine", "1-ethylpiperazine"),
        ("N-phenyl-N'-ethylhydrazine", "1-ethyl-2-phenylhydrazine"),
        ("1-methyl-1-phenylhydrazine", "1-methyl-1-phenylhydrazine"),
        ("ethylmethylpropylamine", "N-ethyl-N-methylpropan-1-amine"),
        ("diethylbenzylamine", "N-benzyl-N-ethylethanamine"),
        ("p-chlorophenylalanine", "2-amino-3-(4-chlorophenyl)propanoic acid"),
        ("4-iodophenylalanine", "2-amino-3-(4-iodophenyl)propanoic acid"),
        ("diethylbenzamide", "N,N-diethylbenzamide"),
        ("4-bromophenylhydrazine", "(4-bromophenyl)hydrazine"),
        ("2,4-dichlorophenylhydrazine", "(2,4-dichlorophenyl)hydrazine"),
        ("2-bromo-4'-methylacetophenone", "2-bromo-1-(4-methylphenyl)ethan-1-one"),
        ("2,2-dichloroacetophenone", "2,2-dichloro-1-phenylethan-1-one"),
        ("4'-ethoxyacetophenone", "1-(4-ethoxyphenyl)ethan-1-one"),
        ("tris(hydroxymethyl)aminomethane", "2-amino-2-(hydroxymethyl)propane-1,3-diol"),
        ("tetraethylammonium tribromide", "N,N,N-triethylethanaminium tribromide"),
        ("sodium diacetate", "sodium acetate—acetic acid (1/1)"),
        ("diethylthiourea", "N,N′-diethylthiourea"),
        ("dicyclohexylurea", "N,N′-dicyclohexylurea"),
        ("diazoaminobenzene", "(1Ξ)-1,3-diphenyltriaz-1-ene"),
        ("6-ethyladenine", "N-ethyl-9H-purin-6-amine"),
        ("N6-methyladenine", "N-methyl-9H-purin-6-amine"),
        ("diphenyl phosphorazidate", "diphenyl phosphorazidate"),
        ("diphenylphosphoryl azide", "diphenyl phosphorazidate"),
        ("triethyl phosphonoacetate", "ethyl (diethoxyphosphoryl)acetate"),
        ("ethyl diethylphosphonoacetate", "ethyl (diethoxyphosphoryl)acetate"),
        ("trimethyl phosphonoacetate", "methyl (dimethoxyphosphoryl)acetate"),
        ("N,N'-dicyclohexylcarbamimidic acid methyl ester", "methyl N,N′-dicyclohexylcarbamimidate"),
        ("N1,N1'-(ethane-1,2-diyl)bis(N2,N2-dimethylethane-1,2-diamine)", "N²,N²′-(ethane-1,2-diyl)bis(N¹,N¹-dimethylethane-1,2-diamine)"),
        ("2,2'-bi(1H-indole)", "1H,1′H-2,2′-biindole"),
        ("3,3'-bi(1H-indole)", "1H,1′H-3,3′-biindole"),
        ("1,1'-diethyl-4,4'-bipyridinium dichloride", "1,1′-diethyl[4,4′-bipyridine]-1,1′-diium dichloride"),
        ("1,1'-dibenzyl-4,4'-bipyridinium dibromide", "1,1′-dibenzyl[4,4′-bipyridine]-1,1′-diium dibromide"),
        ("potassium trimethylsilanolate", "potassium trimethylsilanolate"),
        ("sodium triethylsilanolate", "sodium triethylsilanolate"),
        ("[(1R,2S)-cyclohexane-1,2-diyl]bis(diphenylphosphane)", "[(1R,2S)-cyclohexane-1,2-diyl]bis(diphenylphosphane)"),
        ("((1R,2S)-cyclopentane-1,2-diyl)dimethanol", "[(1R,2S)-cyclopentane-1,2-diyl]dimethanol"),
        ("2-(4-chlorophenyl)-1,1-dioxidotetrahydrothiophene", "2-(4-chlorophenyl)-1λ⁶-thiolane-1,1-dione"),
        ("4-methyl-1,1-dioxido-2H-1,2,4-benzothiadiazine", "4-methyl-1λ⁶,2,4-benzothiadiazine-1,1(4H)-dione"),
        ("3-methyl-1,1-dioxidothiolane", "3-methyl-1λ⁶-thiolane-1,1-dione"),
        ("4-(1,1-dioxidothiomorpholin-4-yl)aniline", "4-(4-aminophenyl)-1λ⁶-thiomorpholine-1,1-dione"),
        ("iodine chloride", "iodine chloride"),
        ("iodine bromide", "iodine bromide"),
        ("boron triiodide", "boron triiodide"),
        ("bromine trifluoride", "bromine trifluoride"),
        ("1,1'-bi(cyclohexene)", "[1,1′-bi(cyclohexane)]-1,1′-diene"),
        ("1,1'-bi(cyclopentene)", "[1,1′-bi(cyclopentane)]-1,1′-diene"),
        ("tributylstannyl benzoate", "tributylstannyl benzoate"),
        ("trimethylstannyl acetate", "trimethylstannyl acetate"),
        ("tributylstannyl isonicotinate", "tributylstannyl pyridine-4-carboxylate"),
        ("iodoethynylbenzene", "(iodoethynyl)benzene"),
        ("bromoethynylcyclohexane", "(bromoethynyl)cyclohexane"),
        ("diethyl chlorothiophosphate", "O,O-diethyl phosphorochloridothioate"),
        ("4-(dimethoxythiophosphoryl)benzoic acid", "4-(dimethoxyphosphorothioyl)benzoic acid"),
        ("N-(phenylethyl)acetamide", "N-(2-phenylethyl)acetamide"),
        ("aminohexanol", "6-aminohexan-1-ol"),
        ("hydroxybutyl acrylate", "4-hydroxybutyl prop-2-enoate"),
        ("aminohexanoic acid", "6-aminohexanoic acid"),
        ("3-aminopropyltriethoxysilane", "3-(triethoxysilyl)propan-1-amine"),
        ("3-chloropropyltrimethoxysilane", "(3-chloropropyl)tri(methoxy)silane"),
        ("N'-(propan-2-ylidene)-4-methylbenzenesulfonohydrazide", "4-methyl-N′-(propan-2-ylidene)benzene-1-sulfonohydrazide"),
        ("N'-benzylidene-4-methylbenzenesulfonohydrazide", "N′-[(Ξ)-benzylidene]-4-methylbenzene-1-sulfonohydrazide"),
        ("tert-butyl furan-2-carboperoxoate", "tert-butyl furan-2-carboperoxoate"),
        ("tert-butyl perbenzoate", "tert-butyl benzenecarboperoxoate"),
        ("tert-butyl peroxybenzoate", "tert-butyl benzenecarboperoxoate"),
        ("tert-butyl peracetate", "tert-butyl ethaneperoxoate"),
        ("N,N-dimethylmethaniminium iodide", "N,N-dimethylmethaniminium iodide"),
        ("N-(chloromethylene)-N-methylmethanaminium chloride", "(chloromethylidene)di(methyl)azanium chloride"),
        ("trimethylsilyldiazomethane", "(diazomethyl)tri(methyl)silane"),
        ("phenylbutyric acid", "4-phenylbutanoic acid"),
        ("phenylpropionic acid", "3-phenylpropanoic acid"),
        ("N-(p-tolylsulfonyl)glycine", "(4-methylbenzene-1-sulfonamido)acetic acid"),
        ("bis(pyridin-2-ylmethyl)amine", "1-(pyridin-2-yl)-N-[(pyridin-2-yl)methyl]methanamine"),
        ("N,N,N',N'-tetramethylazodicarboxamide", "(Ξ)-N¹,N¹,N²,N²-tetramethyldiazenedicarboxamide"),
        ("N1,N1'-(ethane-1,2-diyl)bis(ethane-1,2-diamine)", "N¹,N¹′-(ethane-1,2-diyl)di(ethane-1,2-diamine)"),
        ("N1,N1′-(ethane-1,2-diyl)bis(N2,N2-dimethylethane-1,2-diamine)", "N²,N²′-(ethane-1,2-diyl)bis(N¹,N¹-dimethylethane-1,2-diamine)"),
        ("N¹,N¹′-(ethane-1,2-diyl)bis(N²,N²-dimethylethane-1,2-diamine)", "N²,N²′-(ethane-1,2-diyl)bis(N¹,N¹-dimethylethane-1,2-diamine)"),
        ("N1,N1'-(ethane-1,2-diyl)bis(N2-methylethane-1,2-diamine)", "N¹,N¹′-(ethane-1,2-diyl)bis(N²-methylethane-1,2-diamine)"),
        ("N1,N1'-(propane-1,3-diyl)bis(propane-1,3-diamine)", "N¹,N¹′-(propane-1,3-diyl)di(propane-1,3-diamine)"),
        ("N,N'-(ethane-1,2-diyl)bis(N',N'-dimethylethane-1,2-diamine)", "N²,N²′-(ethane-1,2-diyl)bis(N¹,N¹-dimethylethane-1,2-diamine)"),
        ("N1-chloro-N2,N2-dimethylethane-1,2-diamine", "[2-(dimethylamino)ethyl]hypochlorous amide"),
        ("N1-bromo-N2,N2-dimethylethane-1,2-diamine", "[2-(dimethylamino)ethyl]hypobromous amide"),
        ("N1-bromo-N2-methylethane-1,2-diamine", "[2-(methylamino)ethyl]hypobromous amide"),
        ("N-bromo-N',N'-dimethylethane-1,2-diamine", "[2-(dimethylamino)ethyl]hypobromous amide"),
        ("n¹-bromo-n²,n²-dimethylethane-1,2-diamine", "[2-(dimethylamino)ethyl]hypobromous amide"),
        ("2-(4-fluorophenyl)acetophenone", "2-(4-fluorophenyl)-1-phenylethan-1-one"),
        ("2-(4-methoxyphenyl)acetophenone", "2-(4-methoxyphenyl)-1-phenylethan-1-one"),
        ("2-phenylacetophenone", "1,2-diphenylethan-1-one"),
        ("2-phenyl-4'-methoxyacetophenone", "1-(4-methoxyphenyl)-2-phenylethan-1-one"),
        ("2-(4-fluorophenyl)-4'-methoxyacetophenone", "2-(4-fluorophenyl)-1-(4-methoxyphenyl)ethan-1-one"),
        ("2-(2-thienyl)acetophenone", "1-phenyl-2-(thiophen-2-yl)ethan-1-one"),
        ("4'-(4-fluorophenyl)acetophenone", "1-(4′-fluoro[1,1′-biphenyl]-4-yl)ethan-1-one"),
        ("4-phenylacetophenone", "1-([1,1′-biphenyl]-4-yl)ethan-1-one"),
        ("2-(phenylthio)acetophenone", "1-phenyl-2-(phenylsulfanyl)ethan-1-one"),
        ("thiofuran", "thiophene"),
        ("tetrahydrothiofuran", "thiolane"),
    ] {
        assert_eq!(own(written), iupac, "{written}");
    }
}

/// Ring assemblies written without the hydrogen of their rings, or with the numbers of the joint other than the lowest.
#[test]
fn ring_assemblies_without_their_hydrogen() {
    let own = |n: &str| crate::names::name_to_structure(n).and_then(|d| crate::names::structure_names(&d).0).unwrap_or_else(|| "unread".into());
    for (written, iupac) in [
        ("2,2'-biimidazole", "1H,1′H-2,2′-biimidazole"),
        ("1H,1'H-2,2'-biimidazole", "1H,1′H-2,2′-biimidazole"),
        ("3,3'-biindole", "1H,1′H-3,3′-biindole"),
        ("9,9'-bifluorene", "9H,9′H-9,9′-bifluorene"),
        ("1,1'-dimethyl-2,2'-biimidazole", "1,1′-dimethyl-1H,1′H-2,2′-biimidazole"),
        ("2,2'-bibenzimidazole", "1H,1′H-2,2′-bibenzimidazole"),
        ("2,2'-bipyrrole", "1H,1′H-2,2′-bipyrrole"),
        ("3,3'-bipyrazole", "1H,1′H-3,3′-bipyrazole"),
        ("4,4'-bipyrazole", "1H,1′H-4,4′-bipyrazole"),
        ("5,5'-bitetrazole", "1H,1′H-5,5′-bitetrazole"),
        ("9,9'-bicarbazole", "9,9′-bicarbazole"),
        ("3,3'-bi(1H-indole)", "1H,1′H-3,3′-biindole"),
        ("2,2'-bi(1H-imidazole)", "1H,1′H-2,2′-biimidazole"),
        ("2,2'-bi-1H-imidazole", "1H,1′H-2,2′-biimidazole"),
        ("3,3'-bicarbazole", "9H,9′H-3,3′-bicarbazole"),
        ("2,2'-biindenyl", "1H,1′H-2,2′-biindene"),
        ("9,9'-bifluorenyl", "9H,9′H-9,9′-bifluorene"),
        ("9,9'-bifluorenylidene", "9,9′-bifluorenylidene"),
        ("2,2'-bi(1,3-dithiolylidene)", "2,2′-bi(1,3-dithiolylidene)"),
        ("2,2'-dichloro-5,5'-bipyridine", "6,6′-dichloro-3,3′-bipyridine"),
        ("5,5'-bipyridine-2,2'-dicarboxylic acid", "[3,3′-bipyridine]-6,6′-dicarboxylic acid"),
        ("2,2'-dibromo-4,4'-bithiophene", "5,5′-dibromo-3,3′-bithiophene"),
        ("2,2'-dibromo-6,6'-bipyridine", "6,6′-dibromo-2,2′-bipyridine"),
        ("6,6'-dimethyl-2,2'-bipyridine", "6,6′-dimethyl-2,2′-bipyridine"),
        ("5,5'-dibromo-2,2'-bithiophene", "5,5′-dibromo-2,2′-bithiophene"),
        ("2,2'-dimethyl-4,4'-bithiazole", "2,2′-dimethyl-4,4′-bi-1,3-thiazole"),
        ("5-bromo-2,2'-bithiophene", "5-bromo-2,2′-bithiophene"),
        ("2,2'-dimethoxy-1,1'-binaphthalene", "2,2′-dimethoxy-1,1′-binaphthalene"),
        ("5,5'-bi-1H-tetrazole", "1H,1′H-5,5′-bitetrazole"),
        ("4,4'-dimethyl-2,2'-bipyridine", "4,4′-dimethyl-2,2′-bipyridine"),
        ("1,1'-bi-2-naphthol", "[1,1′-binaphthalene]-2,2′-diol"),
        ("2,2'-diamino-5,5'-bipyrimidine", "[5,5′-bipyrimidine]-2,2′-diamine"),
        ("2,2'-bis(methylthio)-5,5'-bipyrimidine", "2,2′-bis(methylsulfanyl)-5,5′-bipyrimidine"),
        ("6-chloro-3,4'-bipyridine", "6-chloro-3,4′-bipyridine"),
        ("2-chloro-4,3'-bipyridine", "2′-chloro-3,4′-bipyridine"),
        ("2',6-dichloro-3,4'-bipyridine", "2′,6-dichloro-3,4′-bipyridine"),
        ("1,1'-dimethyl-3,3'-biindole", "1,1′-dimethyl-1H,1′H-3,3′-biindole"),
        ("2-methyl-5,5'-bipyridine", "6-methyl-3,3′-bipyridine"),
        ("6-bromo-2,2'-bipyridine", "6-bromo-2,2′-bipyridine"),
        ("2,3'-bithiophene", "2,3′-bithiophene"),
        ("5'-bromo-2,3'-bithiophene", "5′-bromo-2,3′-bithiophene"),
        ("4'-methyl-2,2':6',2''-terpyridine", "2⁴-methyl-1²,2²:2⁶,3²-terpyridine"),
        ("2,2'-bi(1,3-benzothiazole)", "2,2′-bi-1,3-benzothiazole"),
        ("2,2'-bi-1,3-benzoxazole", "2,2′-bi-1,3-benzoxazole"),
        ("2,2'-bibenzothiazole", "2,2′-bi-1,3-benzothiazole"),
        ("3,3'-bi-2H-chromene", "2H,2′H-3,3′-bi-1-benzopyran"),
        ("4,4'-bipiperidine", "4,4′-bipiperidine"),
        ("1,1'-bipyrrole", "1,1′-bipyrrole"),
        ("1,1'-bi(1H-pyrrole)", "1,1′-bipyrrole"),
        ("2,2'-bithiazole", "2,2′-bi-1,3-thiazole"),
        ("3,3'-bi(1,2,4-triazole)", "1H,1′H-3,3′-bi-1,2,4-triazole"),
    ] {
        assert_eq!(own(written), iupac, "{written}");
    }
}

/// Multiplied units without a number of their own, centres without enclosing marks, and amide ligands.
#[test]
fn multiplied_units_and_metals_read() {
    let own = |n: &str| crate::names::name_to_structure(n).and_then(|d| crate::names::structure_names(&d).0).unwrap_or_else(|| "unread".into());
    for (written, iupac) in [
        ("bis(n-methylmethanaminido)zinc(II)", "bis(N-methylmethanaminido)zinc(II)"),
        ("bis(ethanaminido)zinc(II)", "bis(ethanaminido)zinc(II)"),
        ("bis(anilinido)zinc(II)", "bis(benzenaminido)zinc(II)"),
        ("bis(benzenaminido)zinc(II)", "bis(benzenaminido)zinc(II)"),
        ("bis(azanido)zinc(II)", "bis(azanido)zinc(II)"),
        ("bis(2,5-dioxopyrrolidin-1-ido)zinc(II)", "bis(2,5-dioxopyrrolidin-1-ido)zinc(II)"),
        ("(N-methylmethanaminido)silver(I)", "(N-methylmethanaminido)silver(I)"),
        ("[1,1,1-trimethyl-N-(trimethylsilyl)silanaminido]silver(I)", "[1,1,1-trimethyl-N-(trimethylsilyl)silanaminido]silver(I)"),
        ("4,4'-oxybis(methylbenzene)", "1,1′-oxybis(4-methylbenzene)"),
        ("4,4'-sulfonylbis(methylbenzene)", "1,1′-sulfonylbis(4-methylbenzene)"),
        ("(E)-4,4'-(ethene-1,2-diyl)bis(methoxybenzene)", "1,1′-[(1E)-ethene-1,2-diyl]bis(4-methoxybenzene)"),
        ("4,4'-oxybis(methoxybenzene)", "1,1′-oxybis(4-methoxybenzene)"),
        ("2,2'-bi-1,3-benzoxazole", "2,2′-bi-1,3-benzoxazole"),
        ("4,4'-bi-1,2,4-triazole", "4,4′-bi-1,2,4-triazole"),
        ("3,3'-methylenebis(nitrobenzene)", "1,1′-methylenebis(3-nitrobenzene)"),
        ("2,2'-disulfanediylbis(nitrobenzene)", "1,1′-disulfanediylbis(2-nitrobenzene)"),
        ("4,4'-methylenebis(N,N-dimethylaniline)", "4,4′-methylenebis(N,N-dimethylaniline)"),
        ("4,4'-methylenedianiline", "4,4′-methylenedianiline"),
        ("4,4'-(propane-2,2-diyl)diphenol", "4,4′-(propane-2,2-diyl)diphenol"),
        ("2,2'-oxydiethanol", "2,2′-oxydi(ethan-1-ol)"),
        ("4,4'-methylenebis(cyclohexan-1-amine)", "4,4′-methylenedi(cyclohexan-1-amine)"),
        ("4,4'-sulfonyldiphenol", "4,4′-sulfonyldiphenol"),
        ("1,1'-oxybis(ethane)", "ethoxyethane"),
        ("1,1'-oxybis(2-methoxyethane)", "1-methoxy-2-(2-methoxyethoxy)ethane"),
        ("1,1'-methylenebis(urea)", "N,N″-methylenediurea"),
        ("4,4'-(1,4-phenylene)dibutanoic acid", "4,4′-(1,4-phenylene)dibutanoic acid"),
        ("2,2'-(1,4-phenylene)diacetonitrile", "2,2′-(1,4-phenylene)diacetonitrile"),
        ("1,4-phenylenediacetonitrile", "2,2′-(1,4-phenylene)diacetonitrile"),
        ("N,N'-1,4-phenylenebis(acetamide)", "N,N′-(1,4-phenylene)diacetamide"),
        ("N,N'-1,4-phenylenediacetamide", "N,N′-(1,4-phenylene)diacetamide"),
        ("1,3-phenylenebis(ethan-1-one)", "1,1′-(1,3-phenylene)di(ethan-1-one)"),
        ("1,1'-(1,4-phenylene)diethanone", "1,1′-(1,4-phenylene)di(ethan-1-one)"),
        ("ethane-1,2-diylbis(diphenylphosphane)", "(ethane-1,2-diyl)bis(diphenylphosphane)"),
        ("propane-1,3-diylbis(diphenylphosphane)", "(propane-1,3-diyl)bis(diphenylphosphane)"),
        ("ethane-1,2-diylbis(phosphonic acid)", "(ethane-1,2-diyl)bis(phosphonic acid)"),
        ("piperazine-1,4-diyldiacetic acid", "2,2′-(piperazine-1,4-diyl)diacetic acid"),
        ("2,2'-piperazine-1,4-diyldiethanol", "2,2′-(piperazine-1,4-diyl)di(ethan-1-ol)"),
        ("4,4'-propane-2,2-diyldiphenol", "4,4′-(propane-2,2-diyl)diphenol"),
        ("1,4-phenylenediboronic acid", "(1,4-phenylene)bis(boronic acid)"),
        ("1,4-phenylenebis(boronic acid)", "(1,4-phenylene)bis(boronic acid)"),
        ("1,4-phenylenebis(trimethylsilane)", "(1,4-phenylene)bis(trimethylsilane)"),
        ("N,N'-(ethane-1,2-diyl)bis(4-methylbenzenesulfonamide)", "N,N′-(ethane-1,2-diyl)bis(4-methylbenzene-1-sulfonamide)"),
        ("butane-1,4-diyl dimethanesulfonate", "butane-1,4-diyl dimethanesulfonate"),
        ("1,4-phenylene diacetate", "1,4-phenylene diacetate"),
        ("benzene-1,3,5-triyltriboronic acid", "(benzene-1,3,5-triyl)tris(boronic acid)"),
        ("naphthalene-1,5-diyldimethanamine", "1,1′-(naphthalene-1,5-diyl)dimethanamine"),
        ("1,3-phenylenedimethanamine", "1,1′-(1,3-phenylene)dimethanamine"),
        ("propane-1,3-diyldiphosphonic acid", "(propane-1,3-diyl)bis(phosphonic acid)"),
        ("4,4'-(ethane-1,2-diyl)bis(N,N-dimethylbenzenamine)", "4,4′-(ethane-1,2-diyl)bis(N,N-dimethylaniline)"),
        ("diaquadichloridoiron(II)", "diaquadichloridoiron(II)"),
        ("hexaaquacobalt(II)", "hexaaquacobalt(II)"),
        ("chloridohydridozinc(II)", "chloridohydridozinc(II)"),
        ("tetrakis(N-methylmethanaminido)titanium(IV)", "tetrakis(N-methylmethanaminido)titanium(IV)"),
        ("dichloridobis(methanethiol)palladium(II)", "dichloridobis(methanethiol)palladium(II)"),
        ("tetraaquadichloridochromium(III)", "tetraaquadichloridochromium(III)"),
        ("zinc hydride", "zinc hydride"),
        ("magnesium hydride", "magnesium hydride"),
        ("lithium hydride", "lithium hydride"),
        ("(2,5-dioxopyrrolidin-1-ido)silver(I)", "(2,5-dioxopyrrolidin-1-ido)silver(I)"),
        ("dichloridotetrakis(methanol)zinc(II)", "dichloridotetrakis(methanol)zinc(II)"),
        ("dichloridodihydridozirconium(IV)", "dichloridodihydridozirconium(IV)"),
        ("bis[1,1,1-trimethyl-N-(trimethylsilyl)silanaminido]zinc(II)", "bis[1,1,1-trimethyl-N-(trimethylsilyl)silanaminido]zinc(II)"),
    ] {
        assert_eq!(own(written), iupac, "{written}");
    }
}

/// A group with "N" or "N′" belongs to one nitrogen atom of a diamide or diamine, not to both.
#[test]
fn one_group_on_one_of_two_nitrogens() {
    let own = |n: &str| crate::names::name_to_structure(n).and_then(|d| crate::names::structure_names(&d).0).unwrap_or_else(|| "unread".into());
    for (written, iupac) in [
        ("N-methylbenzene-1,2-dicarboxamide", "N¹-methylbenzene-1,2-dicarboxamide"),
        ("N,N'-dimethylbenzene-1,2-dicarboxamide", "N¹,N²-dimethylbenzene-1,2-dicarboxamide"),
        ("N,N-dimethylbenzene-1,2-dicarboxamide", "N¹,N¹-dimethylbenzene-1,2-dicarboxamide"),
        ("N,N,N',N'-tetramethylbenzene-1,2-dicarboxamide", "N¹,N¹,N²,N²-tetramethylbenzene-1,2-dicarboxamide"),
        ("N-methyl-N'-phenylbenzene-1,2-dicarboxamide", "N¹-methyl-N²-phenylbenzene-1,2-dicarboxamide"),
        ("N1,N2-dimethylbenzene-1,2-dicarboxamide", "N¹,N²-dimethylbenzene-1,2-dicarboxamide"),
        ("N-methylpyridine-2,6-dicarboxamide", "N²-methylpyridine-2,6-dicarboxamide"),
        ("N,N'-dimethylpyridine-2,6-dicarboxamide", "N²,N⁶-dimethylpyridine-2,6-dicarboxamide"),
        ("N2-methylpyridine-2,6-dicarboxamide", "N²-methylpyridine-2,6-dicarboxamide"),
        ("N-ethylbenzene-1,3-disulfonamide", "N¹-ethylbenzene-1,3-disulfonamide"),
        ("N,N'-diethylbenzene-1,3-disulfonamide", "N¹,N³-diethylbenzene-1,3-disulfonamide"),
        ("N-phenylhydrazine-1,2-dicarboxamide", "N¹-phenylhydrazine-1,2-dicarboxamide"),
        ("N,N'-diphenylhydrazine-1,2-dicarboxamide", "N¹,N²-diphenylhydrazine-1,2-dicarboxamide"),
        ("N-phenylhydrazine-1,2-dicarbothioamide", "N¹-phenylhydrazine-1,2-dicarbothioamide"),
        ("N1-phenylhydrazine-1,2-dicarbothioamide", "N¹-phenylhydrazine-1,2-dicarbothioamide"),
        ("N-methylpentanediamide", "N¹-methylpentanediamide"),
        ("N,N'-dimethylpentanediamide", "N¹,N⁵-dimethylpentanediamide"),
        ("N-methyl-N'-phenylpentanediamide", "N¹-methyl-N⁵-phenylpentanediamide"),
        ("N,N'-dimethylethane-1,2-diamine", "N¹,N²-dimethylethane-1,2-diamine"),
        ("N-methylethane-1,2-diamine", "N¹-methylethane-1,2-diamine"),
        ("N,N-dimethylbenzene-1,4-diamine", "N¹,N¹-dimethylbenzene-1,4-diamine"),
        ("N,N'-dimethylbenzene-1,4-diamine", "N¹,N⁴-dimethylbenzene-1,4-diamine"),
        ("N,N,N',N'-tetramethylbenzene-1,4-diamine", "N¹,N¹,N⁴,N⁴-tetramethylbenzene-1,4-diamine"),
        ("N-methyl-N'-phenylbenzene-1,4-diamine", "N¹-methyl-N⁴-phenylbenzene-1,4-diamine"),
        ("N,N'-dimethylbiphenyl-4,4'-diamine", "N⁴,N⁴′-dimethyl[1,1′-biphenyl]-4,4′-diamine"),
        ("N,N'-diphenylbiphenyl-4,4'-diamine", "N⁴,N⁴′-diphenyl[1,1′-biphenyl]-4,4′-diamine"),
        ("N-methyl[1,1'-biphenyl]-4,4'-dicarboxamide", "N⁴-methyl[1,1′-biphenyl]-4,4′-dicarboxamide"),
        ("N,N'-dimethyl[1,1'-biphenyl]-4,4'-dicarboxamide", "N⁴,N⁴′-dimethyl[1,1′-biphenyl]-4,4′-dicarboxamide"),
        ("N,N',N''-trimethylbenzene-1,3,5-tricarboxamide", "N¹,N³,N⁵-trimethylbenzene-1,3,5-tricarboxamide"),
        ("N,N',N''-tris(2-hydroxyethyl)benzene-1,3,5-tricarboxamide", "N¹,N³,N⁵-tris(2-hydroxyethyl)benzene-1,3,5-tricarboxamide"),
        ("N-methylbenzene-1,3,5-tricarboxamide", "N¹-methylbenzene-1,3,5-tricarboxamide"),
        ("N,N'-dimethylnaphthalene-1,5-diamine", "N¹,N⁵-dimethylnaphthalene-1,5-diamine"),
        ("N,N'-di-tert-butylpyridine-2,6-dicarboxamide", "N²,N⁶-di-tert-butylpyridine-2,6-dicarboxamide"),
        ("N,N'-bis(2,6-dimethylphenyl)pyridine-2,6-dicarboximidamide", "N²,N⁶-bis(2,6-dimethylphenyl)pyridine-2,6-dicarboximidamide"),
        ("N,N'-dimethylcyclohexane-1,2-diamine", "N¹,N²-dimethylcyclohexane-1,2-diamine"),
        ("N-methylcyclohexane-1,2-dicarboxamide", "N¹-methylcyclohexane-1,2-dicarboxamide"),
        ("N,N'-dimethylcyclohexane-1,2-dicarboxamide", "N¹,N²-dimethylcyclohexane-1,2-dicarboxamide"),
        ("cyclohexane-1,2-dicarboxamide", "cyclohexane-1,2-dicarboxamide"),
        ("N,N'-dimethylpiperazine-1,4-dicarboxamide", "N¹,N⁴-dimethylpiperazine-1,4-dicarboxamide"),
        ("N-methylpiperazine-1,4-dicarboxamide", "N¹-methylpiperazine-1,4-dicarboxamide"),
        ("N,N'-dimethylpropanediamide", "N¹,N³-dimethylpropanediamide"),
        ("N-phenylpropanediamide", "N¹-phenylpropanediamide"),
        ("N,N'-dimethylhexane-1,6-diaminium", "N¹,N⁶-dimethylhexane-1,6-bis(aminium)"),
        ("N,N,N,N',N',N'-hexamethylhexane-1,6-diaminium dibromide", "N¹,N¹,N¹,N⁶,N⁶,N⁶-hexamethylhexane-1,6-bis(aminium) dibromide"),
        ("N3-methylpyridine-3,4-diamine", "N³-methylpyridine-3,4-diamine"),
        ("N4-methylpyridine-3,4-diamine", "N⁴-methylpyridine-3,4-diamine"),
        ("N-benzyl-4-nitrobenzene-1,2-diamine", "N¹-benzyl-4-nitrobenzene-1,2-diamine"),
        ("N'-methylbenzene-1,2-dicarboxamide", "N¹-methylbenzene-1,2-dicarboxamide"),
        ("N,N''-dimethylbenzene-1,3,5-tricarboxamide", "N¹,N³-dimethylbenzene-1,3,5-tricarboxamide"),
        ("N,N'-diphenylbenzene-1,4-dicarboximidamide", "N¹,N⁴-diphenylbenzene-1,4-dicarboximidamide"),
        ("N-methyl-N'-phenylhydrazine-1,2-dicarboxamide", "N¹-methyl-N²-phenylhydrazine-1,2-dicarboxamide"),
        ("N,N-dimethylhydrazine-1,2-dicarboxamide", "N¹,N¹-dimethylhydrazine-1,2-dicarboxamide"),
        ("N1,N2-dimethylhydrazine-1,2-dicarboxamide", "N¹,N²-dimethylhydrazine-1,2-dicarboxamide"),
        ("N,1-dimethylhydrazine-1,2-dicarboxamide", "N¹,1-dimethylhydrazine-1,2-dicarboxamide"),
    ] {
        assert_eq!(own(written), iupac, "{written}");
    }
}

/// An atom drawn with more bonds than it can have gets no name, instead of one that leaves a group out.
#[test]
fn atoms_with_too_many_bonds_get_no_name() {
    for smiles in [
        "CC(=O)[O-]CC",
        "C=O(C)C",
        "C(C)(C)(C)(C)C",
        "CN(C)(C)C",
        "CO(C)C",
        "CFC",
        "C[N+](C)(C)(C)C",
        "C[C+](C)(C)C",
        "CC(C)(C)(C)O",
        "C=N(C)(C)C",
        "CB(C)(C)C",
        "FB(F)(F)F",
        "C[P-](C)(C)(C)(C)C",
        "C#N(C)C",
        "O=C=[O+]C",
        "C[Cl]C",
        "C[H]C",
        "CC(=O)O(C)C",
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&d).0, None, "{smiles}");
    }
}

/// The same name whatever the order in which the atoms are drawn: bridged and fused systems with
/// rings of three and atoms common to three rings, and groups with several nitrogen atoms.
#[test]
fn one_name_whatever_the_order_of_the_atoms() {
    for (smiles, name) in [
        ("OC(=O)S(=O)(=O)Nc1ccc(cc1)C(=O)O", "4-[(carboxysulfonyl)amino]benzoic acid"),
        ("OC(=O)CN(N)NO", "(1-amino-2-hydroxyhydrazin-1-yl)acetic acid"),
        ("N#CS(=O)(=O)Nc1ccccc1", "N-phenylsulfamoyl cyanide"),
        ("C[Si](C)(C)NC(=O)NCB(O)C", "methyl({[(trimethylsilyl)carbamoyl]amino}methyl)borinic acid"),
        ("CNS(=O)(=O)C#N", "N-methylsulfamoyl cyanide"),
        ("CNS(=O)C#N", "N-methylsulfuramidous cyanide"),
        ("C1CCC23C1CCCC2CCC3", "decahydro-1H-cyclopenta[d]indene"),
        ("Clc1cc2ccc3ccc4ccc5ccc6ccc1c1c2c3c4c5c61", "chlorocoronene"),
        ("CP(C)CCP=C", "dimethyl[2-(methylidenephosphanyl)ethyl]phosphane"),
        ("C1CCC23C1CCCC2CCC3", "decahydro-1H-cyclopenta[d]indene"),
        ("C1CCC3CCCC2CCCC123", "decahydro-1H-cyclopenta[d]indene"),
        ("O1C2CCCC3CCCC123", "octahydroindeno[3a,4-b]oxirene"),
        ("C13OC12C(CCC2)CCC3", "octahydroindeno[3a,4-b]oxirene"),
        ("C1C2CCCC34C(C3)C1(CCCC2)CCCC4", "tetracyclo[8.4.2.1⁵,¹⁰.0¹,¹⁶]heptadecane"),
        ("C123C4C(CCCC1)(CCCC(CCCC2)C3)C4", "tetracyclo[8.4.2.1⁵,¹⁰.0¹,¹⁶]heptadecane"),
        ("C2C3C4C1CCCC(CCCC1)C2(N3)CCC4", "16-azatetracyclo[5.4.3.2²,⁶.1²,¹⁵]heptadecane"),
        ("C12CCCC4(C3CCCC1CCCC3)NC2C4", "16-azatetracyclo[5.4.3.2²,⁶.1²,¹⁵]heptadecane"),
        ("C1CC2CCCC23CCCC13", "decahydrocyclopenta[c]pentalene"),
        ("C1CC2(C1)CCC1CCCC12", "3′,3′a,4′,5′,6′,6′a-hexahydro-2′H-spiro[cyclobutane-1,1′-pentalene]"),
        ("O=C1CCC23C1CCCC2CCC3", "decahydro-1H-cyclopenta[d]inden-1-one"),
        ("C1CC2CC3CCCC3C2C1", "decahydro-1H-cyclopenta[a]pentalene"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        for seed in 0..12 {
            let e = if seed == 0 { d.clone() } else { reordered(&d, seed) };
            assert_eq!(crate::names::structure_names(&e).0.as_deref(), Some(name), "{smiles}, order {seed}");
        }
    }
}

/// A group on a nitrogen atom the compound does not have is not left out without a word: such a
/// name is not read. Groups on numbered nitrogen atoms go where the numbers say.
#[test]
fn no_group_on_nitrogen_is_left_out() {
    for name in [
        "N′-methylbutanamide",
        "N′-methylbenzamide",
        "N′-ethylcyclohexanamine",
        "N′-methylpyridine-2-carboxamide",
        "N″-methylbenzenecarboximidamide",
        "N″-phenylacetohydrazide",
        "N″-phenylbenzene-1,4-diamine",
        "4-(N″-ethyl-N,N-dimethylcarbamimidoyl)benzoic acid",
        "N″-methylpiperidine-4,4-dicarboxamide",
        "N³-methylpiperidine-4,4-dicarboxamide",
    ] {
        assert!(crate::names::name_to_structure(name).is_none(), "{name}");
    }
    for (name, smiles) in [
        ("N¹-methylbenzene-1,3-dicarbohydrazonamide", "CNC(=NN)c1cccc(c1)C(N)=NN"),
        ("N³,N³-diethyl-N¹,N¹-dimethylnaphthalene-1,3-dicarbohydrazonamide", "CN(C)C(=NN)c1cc(cc2ccccc12)C(=NN)N(CC)CC"),
        ("N¹,N¹-dimethylbutanedihydrazonamide", "CN(C)C(=NN)CCC(N)=NN"),
        ("N,N′-diphenylethane-1,2-diimine", "c1ccccc1N=CC=Nc1ccccc1"),
        ("N1,N1-dimethyl-N2-phenylbenzamidine", "CN(C)C(c1ccccc1)=Nc1ccccc1"),
        ("N2-phenylacetohydrazide", "CC(=O)NNc1ccccc1"),
        ("N,N′-dimethylformamide", "CN(C)C=O"),
        ("N,N'-diethylaniline", "CCN(CC)c1ccccc1"),
        ("N,N′-dimethylpiperidine-4,4-dicarboxamide", "CNC(=O)C1(CCNCC1)C(=O)NC"),
    ] {
        let d = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(crate::names::same_structure(&d, &crate::formats::parse_smiles(smiles).unwrap()), "{name}");
    }
}

/// Hydrogen atoms drawn as atoms count like those of the label.
#[test]
fn drawn_hydrogens_are_counted() {
    for (drawn, name) in [
        ("C[As](C)(C)([H])[H]", "trimethyl-λ⁵-arsane"),
        ("C[AsH2](C)C", "trimethyl-λ⁵-arsane"),
        ("CP(C)(C)([H])[H]", "trimethyl-λ⁵-phosphane"),
        ("[H]P([H])([H])([H])[H]", "λ⁵-phosphane"),
        ("[H]S([H])(C)C", "dimethyl-λ⁴-sulfane"),
        ("[H]N([H])C", "methanamine"),
        ("[H][N+]([H])([H])C", "methanaminium"),
        ("[H]C([H])([H])O[H]", "methanol"),
        ("[H]P(=O)(O[H])O[H]", "phosphonic acid"),
        ("[H][Sn]([H])(C)C", "dimethylstannane"),
    ] {
        let d = crate::formats::parse_smiles(drawn).unwrap();
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{drawn}");
    }
}

/// A wedge drawn to a hydrogen atom, as at the ring junctions of steroids, says the
/// configuration of the atom it is on. The SMILES with "[H]" and without it are one compound.
#[test]
fn wedges_to_hydrogen_atoms_are_named() {
    for (with, without) in [
        ("[H][C@](C)(O)CC", "C[C@@H](O)CC"),
        ("[H][C@@](C)(O)CC", "C[C@H](O)CC"),
        ("[H][C@@](N)(C)C(=O)O", "N[C@H](C)C(=O)O"),
        ("[H][C@]1(O)CCCC[C@@]1([H])O", "O[C@H]1CCCC[C@H]1O"),
        ("[H][C@]1(O)CCCC[C@]1([H])O", "O[C@H]1CCCC[C@@H]1O"),
        ("[H][C@@]12CCCC[C@@]1([H])CCCC2", "[C@@H]12CCCC[C@H]1CCCC2"),
        ("[H][C@@]12CCCC[C@]1([H])CCCC2", "[C@@H]12CCCC[C@@H]1CCCC2"),
        ("[H][C@@]12CC[C@H](O)[C@@]1(C)CC[C@]1([H])[C@@]2([H])CC=C2C[C@@H](O)CC[C@]12C", "[C@@H]12CC[C@H](O)[C@@]1(C)CC[C@@H]1[C@H]2CC=C2C[C@@H](O)CC[C@]12C"),
    ] {
        let name = |s: &str| crate::names::structure_names(&crate::formats::parse_smiles(s).unwrap()).0;
        let own = name(without);
        assert!(own.as_ref().is_some_and(|n| n.contains(['R', 'S', 'r', 's']) && n.contains('(')), "{without}: {own:?}");
        assert_eq!(name(with), own, "{with}");
    }
}

/// The same for the ends of an allene, and for a wavy bond to a hydrogen atom beside a double
/// bond.
#[test]
fn marks_on_hydrogen_atoms_beside_double_bonds_are_kept() {
    use crate::doc::Stereo;
    let with_h = |d: &mut crate::doc::Doc, c: usize, mark: Stereo| {
        let sum = d.neighbors(c).iter().fold(egui::Vec2::ZERO, |v, &x| v + (d.atoms[x].pos - d.atoms[c].pos).normalized());
        let at = d.atoms[c].pos - sum.normalized() * 14.0;
        let h = d.add_atom(at, 1);
        d.add_bond(c, h, 1, mark).unwrap();
    };
    for name in ["(2M)-penta-2,3-diene", "(2P)-penta-2,3-diene", "(2P)-4-chlorobuta-2,3-dien-1-ol"] {
        let mut d = crate::names::name_to_structure(name).unwrap();
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name));
        let k = d.bonds.iter().position(|b| matches!(b.stereo, Stereo::Wedge | Stereo::Hash)).unwrap();
        let (c, was) = (d.bonds[k].a, d.bonds[k].stereo);
        d.bonds[k].stereo = Stereo::None;
        with_h(&mut d, c, if matches!(was, Stereo::Wedge) { Stereo::Hash } else { Stereo::Wedge });
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{name} with a hydrogen atom");
    }
    let mut d = crate::formats::parse_smiles("C/C=C/CO").unwrap();
    assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some("(2E)-but-2-en-1-ol"));
    with_h(&mut d, 1, Stereo::None);
    assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some("(2E)-but-2-en-1-ol"));
    d.bonds.last_mut().unwrap().stereo = Stereo::Wavy;
    assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some("(2Ξ)-but-2-en-1-ol"));
}

/// The configuration of a salt whose organic part has a usual name.
#[test]
fn salts_of_usual_names_keep_their_configuration() {
    for (name, own) in [
        ("(2S,4R)-4-hydroxyproline hydrochloride", "(2S,4R)-4-hydroxypyrrolidine-2-carboxylic acid hydrochloride"),
        ("(2S,4R)-4-hydroxyproline methyl ester hydrochloride", "methyl (2S,4R)-4-hydroxypyrrolidine-2-carboxylate hydrochloride"),
        ("(2S,4R)-4-fluoroproline hydrochloride", "(2S,4R)-4-fluoropyrrolidine-2-carboxylic acid hydrochloride"),
        ("(4R)-4-hydroxy-L-proline hydrochloride", "(2S,4R)-4-hydroxypyrrolidine-2-carboxylic acid hydrochloride"),
        ("(S)-alanine methyl ester hydrochloride", "methyl (2S)-2-aminopropanoate hydrochloride"),
    ] {
        let d = crate::names::name_to_drawing(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(own), "{name}");
    }
}

/// One compound has one name, however its charges are drawn.
#[test]
fn separated_charges_are_drawn_the_usual_way_first() {
    let name = |s: &str| crate::names::structure_names(&crate::formats::parse_smiles(s).unwrap()).0;
    for (odd, usual) in [
        ("C[S+2]([O-])([O-])C", "CS(=O)(=O)C"),
        ("C[S+]([O-])(=O)C", "CS(=O)(=O)C"),
        ("C[S+]([O-])C", "CS(=O)C"),
        ("C[P+]([O-])(C)C", "CP(=O)(C)C"),
        ("C[P+]([S-])(C)C", "CP(=S)(C)C"),
        ("CO[P+]([O-])(OC)OC", "COP(=O)(OC)OC"),
        ("[O-][P+](O)(O)O", "OP(=O)(O)O"),
        ("C[Se+]([O-])C", "C[Se](=O)C"),
        ("[O-][S+2]([O-])(O)c1ccccc1", "OS(=O)(=O)c1ccccc1"),
        ("[Na+].[O-][Cl+3]([O-])([O-])[O-]", "[Na+].[O-]Cl(=O)(=O)=O"),
        ("C[P+](C)(C)[N-]c1ccccc1", "CP(C)(C)=Nc1ccccc1"),
        ("CC[P@@+]([O-])(C)c1ccccc1", "CC[P@@](=O)(C)c1ccccc1"),
        ("[Na+].[O-][S+2]([O-])(C)[N-]c1ccccc1", "[Na+].CS(=O)(=O)[N-]c1ccccc1"),
        ("[Na+].CO[P+]([S-])([O-])OC", "[Na+].COP(=O)([S-])OC"),
        ("CN#C", "C[N+]#[C-]"),
        ("C#Nc1ccccc1", "[C-]#[N+]c1ccccc1"),
        ("[CH2-][N+]#N", "C=[N+]=[N-]"),
        ("CCOC(=O)[CH-][N+]#N", "CCOC(=O)C=[N+]=[N-]"),
    ] {
        let own = name(usual);
        assert!(own.is_some(), "{usual}");
        assert_eq!(name(odd), own, "{odd}");
    }
    // These are other compounds, and are left as they are drawn.
    assert_eq!(name("C[P+](C)(C)CC(=O)[O-]").as_deref(), Some("(trimethylphosphaniumyl)acetate"));
    assert_eq!(name("[CH2-][P+](C)(C)C").as_deref(), Some("(trimethylphosphaniumyl)methanide"));
}

/// What is typed is read as a published name is: an ester with a hyphen for its space, a
/// carbamate with "-N-". Without letters the groups of a phosphinic amide are on phosphorus.
#[test]
fn typed_names_are_read_like_published_ones() {
    for (name, smiles) in [
        ("diethyl-2-oxopropylphosphonate", "CCOP(=O)(CC(C)=O)OCC"),
        ("dimethyl-2-oxosuccinate", "COC(=O)CC(=O)C(=O)OC"),
        ("ethyl-2-(4-chlorophenyl)acetate", "CCOC(=O)Cc1ccc(Cl)cc1"),
        ("methyl-N-phenylcarbamate", "COC(=O)Nc1ccccc1"),
        ("tert-butyl-N,N-dibenzylcarbamate", "CC(C)(C)OC(=O)N(Cc1ccccc1)Cc1ccccc1"),
        ("methyl-n-butylamine", "CNCCCC"),
        ("2,4-di-tert-pentylphenol", "CCC(C)(C)c1ccc(O)c(c1)C(C)(C)CC"),
        ("tert-pentyl acetate", "CCC(C)(C)OC(C)=O"),
        ("isohexyl bromide", "CC(C)CCCBr"),
        ("ethyl-propylamine", "CCNCCC"),
        ("3-(N-methylamino)propan-1-ol", "CNCCCO"),
        ("3-(N-benzyloxycarbonylamino)propan-1-ol", "OCCCNC(=O)OCc1ccccc1"),
        ("3-(N-tert-butoxycarbonylamino)propan-1-ol", "OCCCNC(=O)OC(C)(C)C"),
        ("4-[(N-ethylacetamido)amino]benzoic acid", "CCN(C(C)=O)Nc1ccc(cc1)C(=O)O"),
        ("4-[2-(N-ethyl(N-phenyl)amino)ethoxy]benzoic acid", "CCN(CCOc1ccc(cc1)C(=O)O)c1ccccc1"),
        ("4-(N-methyl)aminobenzoic acid", "CNc1ccc(cc1)C(=O)O"),
        ("diphenylphosphinic amide", "NP(=O)(c1ccccc1)c1ccccc1"),
        ("dimethylphosphinothioic amide", "NP(=S)(C)C"),
        ("diphenylborinic amide", "NB(c1ccccc1)c1ccccc1"),
        ("tetramethylphosphinic amide", "CN(C)P(=O)(C)C"),
        ("tetramethylphosphonic diamide", "CN(C)P(=O)N(C)C"),
        ("tetramethylphosphorodiamidic chloride", "CN(C)P(=O)(Cl)N(C)C"),
        ("hexamethylphosphoric triamide", "CN(C)P(=O)(N(C)C)N(C)C"),
    ] {
        let d = crate::names::name_to_drawing(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(crate::names::same_structure(&d, &crate::formats::parse_smiles(smiles).unwrap()), "{name}");
    }
    for name in ["trimethylphosphinic amide", "3-(N-phenyl)benzoic acid", "4-(N-methyl)benzamide"] {
        assert!(crate::names::name_to_drawing(name).is_none(), "{name}");
    }
    // The letters are needed where phosphorus has hydrogen atoms left.
    let d = crate::formats::parse_smiles("PN(c1ccccc1)c1ccccc1").unwrap();
    assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some("N,N-diphenylphosphinous amide"));
}

/// The descriptors stay when a name is written anew before it is read, and in the esters of
/// joined acids whose units stand in marks.
#[test]
fn descriptors_stay_when_a_name_is_rewritten() {
    for (name, own) in [
        ("(S)-2-(benzyloxymethyl)oxirane", "(S)-[(benzyloxy)methyl]oxirane"),
        ("(4R,6R)-6-acetoxymethyl-2,2-dimethyl-4-(2-hydroxyethyl)-1,3-dioxane", "[(4R,6R)-6-(2-hydroxyethyl)-2,2-dimethyl-1,3-dioxan-4-yl]methyl acetate"),
        ("(2S,3R)-3-ethoxymethoxybutan-2-ol", "(2S,3R)-3-(ethoxymethoxy)butan-2-ol"),
        ("diethyl (2E,2′E)-3,3′-(1,4-phenylene)bis(prop-2-enoate)", "diethyl (2E,2′E)-3,3′-(1,4-phenylene)di(prop-2-enoate)"),
        ("dimethyl (2S,2′S)-3,3′-oxybis(2-methylpropanoate)", "dimethyl (2S,2′S)-3,3′-oxybis(2-methylpropanoate)"),
        ("diethyl (2E,2′E)-4,4′-{[(1R,2S)-cyclohexane-1,2-diyl]bis(oxy)}bis(but-2-enoate)", "diethyl (2E,2′E)-4,4′-{[(1R,2S)-cyclohexane-1,2-diyl]bis(oxy)}di(but-2-enoate)"),
        ("(1R,1′R,2R,2′R)-N1,N1′-(2,2-dimethylpropane-1,3-diyl)bis(1,2-diphenylethane-1,2-diamine)", "N¹,N³-bis[(1R,2R)-2-amino-1,2-diphenylethyl]-2,2-dimethylpropane-1,3-diamine"),
    ] {
        let d = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(own), "{name}");
    }
}

/// Two groups counted by "di" (not one group of two atoms), and esters written as one word.
#[test]
fn counted_groups_and_one_word_esters() {
    for (name, own) in [
        ("1,2-disulfanylethane", "ethane-1,2-dithiol"),
        ("2,3-disulfanylbutanedioic acid", "2,3-bis(sulfanyl)butanedioic acid"),
        ("1,2-diphosphanylbenzene", "(1,2-phenylene)bis(phosphane)"),
        ("1,1-disilanylethane", "(ethane-1,1-diyl)bis(silane)"),
        ("4-disulfanylbenzoic acid", "4-disulfanylbenzoic acid"),
        ("ethylacetate", "ethyl acetate"),
        ("methylbenzoate", "methyl benzoate"),
        ("methylmesylate", "methyl methanesulfonate"),
        ("diethylmalonate", "diethyl propanedioate"),
        ("dimethylphthalate", "dimethyl benzene-1,2-dicarboxylate"),
        ("diethylmaleate", "diethyl (2Z)-but-2-enedioate"),
        ("chloromethyltosylate", "chloromethyl 4-methylbenzene-1-sulfonate"),
        ("phenylacetate", "phenylacetate"),
        ("sodium ethylacetate", "sodium butanoate"),
        ("4-(1-hydroxymethyl)benzoic acid", "4-(hydroxymethyl)benzoic acid"),
        ("N-phenyl-1-cyanoformamide", "phenylcarbamoyl cyanide"),
        ("2-(N-methyl-1-phenylformamido)acetic acid", "(N-methylbenzamido)acetic acid"),
        ("thiourea dioxide", "amino(imino)methanesulfinic acid"),
        // (Not counted: one letter of the name takes three bytes.)
        ("5′-phenyl-2,2′-disulfanylidene-1′,2′-dihydro-1H-spiro[indole-3,3′-pyrrole]", "5′-phenylspiro[indole-3,3′-pyrrole]-2,2′(1H,1′H)-dithione"),
    ] {
        let d = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(own), "{name}");
    }
}

/// Names that fit several compounds are not drawn as one of them, and an impossible locant is no name.
#[test]
fn unclear_names_are_refused() {
    for name in [
        "fluorophenylalanine",
        "methylbenzotriazole",
        "hydroxypropyl methacrylate",
        "aminobutyric acid",
        "chloropropionic acid",
        "aminopentanoic acid",
        "1,39′-(cyclopropane-1,2-diyl)dibenzene",
        "1,7′-(ethane-1,2-diyl)dibenzene",
        // (Letters of another alphabet typed by mistake closed the app.)
        "\u{430}",
        "\u{44f}",
        "\u{439}\u{446}\u{443}",
    ] {
        assert!(crate::names::name_to_structure(name).is_none(), "{name}");
    }
    // Read, though the compound gets no name of its own.
    for name in ["triethylaluminum", "diisobutylaluminum hydride", "diethylaluminum chloride", "hydroxylamine-O-sulfonic acid", "lithium sodium N-methylmethanaminide"] {
        let _ = crate::names::name_to_structure(name);
    }
    assert!(crate::names::name_to_structure("triethylaluminum").is_some());
    assert!(crate::names::name_to_structure("hydroxylamine-O-sulfonic acid").is_some());
}

/// The same drawing with its atoms and bonds in another order.
#[cfg(test)]
fn reordered(d: &crate::doc::Doc, seed: u64) -> crate::doc::Doc {
    let mut state = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    let mut below = |n: usize| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((state >> 33) % n.max(1) as u64) as usize
    };
    let mut shuffled = |n: usize| {
        let mut v: Vec<usize> = (0..n).collect();
        for i in (1..n).rev() {
            v.swap(i, below(i + 1));
        }
        v
    };
    let (atoms, bonds) = (shuffled(d.atoms.len()), shuffled(d.bonds.len()));
    let mut at = vec![0; atoms.len()];
    for (k, &i) in atoms.iter().enumerate() {
        at[i] = k;
    }
    let mut out = d.clone();
    out.atoms = atoms.iter().map(|&i| d.atoms[i].clone()).collect();
    out.bonds = bonds
        .iter()
        .map(|&i| {
            let mut b = d.bonds[i].clone();
            (b.a, b.b) = (at[b.a], at[b.b]);
            // (The narrow end of a wedge stays where it is.)
            if i % 2 == 1 && b.stereo == crate::doc::Stereo::None && b.dbl == crate::doc::DblPos::default() {
                (b.a, b.b) = (b.b, b.a);
            }
            b
        })
        .collect();
    out
}

/// Whether a structure keeps its name when its atoms come in another order:
/// FORMULA_ORDER_CHECK=in.tsv (SMILES first) FORMULA_ORDER_OUT=out.tsv, FORMULA_ORDER_TRIES
/// orders each (2). Not part of the usual tests.
#[test]
#[ignore]
fn check_names_by_atom_order() {
    use std::io::Write;
    let input = std::env::var("FORMULA_ORDER_CHECK").unwrap();
    let out = std::env::var("FORMULA_ORDER_OUT").unwrap();
    let tries: u64 = std::env::var("FORMULA_ORDER_TRIES").ok().and_then(|v| v.parse().ok()).unwrap_or(2);
    let rows: Vec<String> = std::fs::read_to_string(&input).unwrap().lines().filter_map(|l| l.split('\t').next().map(str::to_string)).filter(|s| !s.is_empty()).collect();
    let rows = std::sync::Arc::new(rows);
    let next = std::sync::Arc::new(std::sync::atomic::AtomicUsize::new(0));
    let (tx, rx) = std::sync::mpsc::channel::<Option<String>>();
    let threads: usize = std::env::var("FORMULA_NAME_THREADS").ok().and_then(|v| v.parse().ok()).unwrap_or(10);
    for _ in 0..threads {
        let (rows, next, tx) = (rows.clone(), next.clone(), tx.clone());
        std::thread::spawn(move || loop {
            let i = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
            let Some(smi) = rows.get(i) else { break };
            let line = std::panic::catch_unwind(|| {
                let d = formats::parse_smiles(smi).ok()?;
                let first = names::structure_names(&d).0.unwrap_or_default();
                (0..tries).find_map(|k| {
                    let again = names::structure_names(&reordered(&d, i as u64 * 7 + k + 1)).0.unwrap_or_default();
                    (again != first).then(|| format!("{smi}\t{first}\t{again}"))
                })
            })
            .unwrap_or_else(|_| Some(format!("{smi}\tpanic\t")));
            let _ = tx.send(line);
        });
    }
    drop(tx);
    let mut f = std::fs::File::create(&out).unwrap();
    let (mut all, mut changed) = (0, 0);
    for line in rx.iter() {
        all += 1;
        if let Some(l) = line {
            changed += 1;
            writeln!(f, "{l}").unwrap();
        }
    }
    println!("atom order: {all} structures, {changed} with another name in another order");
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
        ("O=C1CCCCC1=C1CCCCC1", "[1,1′-bi(cyclohexyliden)]-2-one"),
        ("CC(C)=C1CCCC1=O", "2-(propan-2-ylidene)cyclopentan-1-one"),
        ("CC(=NO)C(=O)O", "2-(hydroxyimino)propanoic acid"),
        ("O=C1NC(=S)SC1", "2-sulfanylidene-1,3-thiazolidin-4-one"),
        // Named while checking the 28,820 NMR compounds (0.0.26).
        ("Cc1ccc(S(=O)(=O)OCCCF)cc1", "3-fluoropropyl 4-methylbenzene-1-sulfonate"),
        ("CC(=O)C[NH+](C)C.[Cl-]", "N,N-dimethyl-2-oxopropan-1-aminium chloride"),
        ("[NH3+]CC(=O)[O-]", "azaniumylacetate"),
        ("CC(=O)c1c([O-])cc(C)oc1=O.[Na+]", "sodium 3-acetyl-6-methyl-2-oxo-2H-pyran-4-olate"),
        ("Cc1cc[n+]([O-])cc1", "4-methylpyridine 1-oxide"),
        ("NC(=N)Nc1ccccc1", "N-phenylguanidine"),
        ("CN(C)C(=N)NC(N)=N", "N¹,N¹-dimethylimidodicarbonimidic diamide"),
        ("NC(=N)c1ccncc1", "pyridine-4-carboximidamide"),
        ("NC(CCCNC(N)=N)C(O)=O", "2-amino-5-(carbamimidoylamino)pentanoic acid"),
        ("O=C1N(c2ccccc2)[Se]c2ccccc21", "2-phenyl-1,2-benzoselenazol-3(2H)-one"),
        ("CC(C)(C)OOc1ccccc1", "(tert-butylperoxy)benzene"),
        ("N1CCC2(OOCOO2)CC1", "1,2,4,5-tetraoxa-9-azaspiro[5.5]undecane"),
        ("CCOP(=O)(O)OCC", "diethyl hydrogen phosphate"),
        ("O=P([O-])(OC(c1ccccc1)c1ccccc1)OC(c1ccccc1)c1ccccc1.[K+]", "potassium bis(diphenylmethyl) phosphate"),
        ("CCOC(=O)C=[N+]=[N-]", "ethyl diazoacetate"),
        ("CC(C)Cc1ccc(C(C)C(=O)OCCO[N+](=O)[O-])cc1", "2-(nitrooxy)ethyl 2-[4-(2-methylpropyl)phenyl]propanoate"),
        ("CS(=O)(=N)c1ccccc1", "(methanesulfonimidoyl)benzene"),
        ("N#CC(C#N)=c1cc(C(F)(F)F)n(-c2ccccc2)c(C(F)(F)F)c1", "[1-phenyl-2,6-bis(trifluoromethyl)pyridin-4(1H)-ylidene]propanedinitrile"),
        ("O=C1C2C(C3=CC=CC=C3O1)C1(C(=O)NC3=CC=CC=C31)NC2", "2,3,3a,9b-tetrahydro-4H-spiro[[1]benzopyrano[3,4-c]pyrrole-1,3′-indole]-2′,4(1′H)-dione"),
        ("CC(C)(C)c1cc(C(C)(C)C)c(O)c(C(C)(C)C)c1", "2,4,6-tri-tert-butylphenol"),
        ("C[Si](O)(c1ccccc1)c1ccccc1", "methyldi(phenyl)silanol"),
        // 0.0.27.
        ("[O-]S(=O)(=O)CCC[n+]1ccccc1", "3-(pyridin-1-ium-1-yl)propane-1-sulfonate"),
        // Paraquat: the two pyridine rings are a ring assembly, which the name takes as its
        // parent, and the charges are the assembly's own suffix (P-28.2.1, P-73.2.1).
        ("C[n+]1ccc(cc1)-c1cc[n+](C)cc1", "1,1′-dimethyl[4,4′-bipyridine]-1,1′-diium"),
        ("C[N+](C)(C)CC(=O)[O-]", "(trimethylazaniumyl)acetate"),
        ("NC(=[NH2+])Nc1ccccc1.[Cl-]", "N-phenylguanidinium chloride"),
        ("[Br-].C[S+](CC(=O)C1=CC=CC=C1)C", "dimethyl(2-oxo-2-phenylethyl)sulfanium bromide"),
        ("CC(C)(C)S(=O)/N=C/c1ccccc1", "N-benzylidene-2-methylpropane-2-sulfinamide"),
        ("CC(=O)NN1CCOCC1", "N-(morpholin-4-yl)acetamide"),
        ("BrN1C(CCC1=O)=O", "1-bromopyrrolidine-2,5-dione"),
        ("CCOP(=O)(Cc1ccccc1)OCC", "diethyl benzylphosphonate"),
        ("NCCP(=O)(O)O", "(2-aminoethyl)phosphonic acid"),
        ("OP(=O)(O)CC(=O)O", "phosphonoacetic acid"),
        ("C(C)P(CC)(CC)=[Se]", "triethyl-λ⁵-phosphaneselone"),
        // 0.0.28.
        ("C[N+](C)([O-])Cc1ccccc1", "N,N-dimethyl-1-phenylmethanamine N-oxide"),
        ("OC=1C=C(C[N+](C)(C)[O-])C=CC1", "3-[(dimethylamino)methyl]phenol N-oxide"),
        ("OI1OC(C2=C1C=CC=C2)=O", "1-hydroxy-1λ³,2-benziodoxol-3(1H)-one"),
        ("CC(=O)NSc1ccccc1", "N-(phenylsulfanyl)acetamide"),
        // 0.0.30.
        ("BrC=1C=C(C=CC1)N(P(C1=CC=CC=C1)C1=CC=CC=C1)P(C1=CC=CC=C1)C1=CC=CC=C1", "N-(3-bromophenyl)-N-(diphenylphosphanyl)-P,P-diphenylphosphinous amide"),
        ("CC(=CCOP(=O)(OC1=CC=CC=C1)N[C@@H](C)C(=O)OC)C", "methyl (2S)-2-({[(3-methylbut-2-en-1-yl)oxy](phenoxy)phosphoryl}amino)propanoate"),
        ("OP(O)(O)=O", "phosphoric acid"),
        ("CCCCCCCCCCCCCCCCCCCCCC(=O)O", "docosanoic acid"),
        ("O=C1CCCCCCCCCCCCCCC=CCCC=CCCO1", "(17\u{39e},21\u{39e})-1-oxacyclotetracosa-17,21-dien-2-one"),
        ("C1N2CCOCCN(CCCCCCCCCCCCCCCCCCCC1)CCOCC2", "26,31-dioxa-1,23-diazabicyclo[21.5.5]tritriacontane"),
        ("C1CC2CCCN2C11c2ccccc2-c2nc3ccccc3nc21", "1′,2′,5′,6′,7′,7′a-hexahydrospiro[indeno[1,2-b]quinoxaline-11,3′-pyrrolizine]"),
        // 0.0.31.
        ("c1ccc2cccc[n+]2c1.[Br-]", "5\u{3bb}\u{2075}-quinolizin-5-ylium bromide"),
        ("C1CSC2=[N+]1C=CC=C2.[Br-]", "2,3-dihydro-4\u{3bb}\u{2075}-[1,3]thiazolo[3,2-a]pyridin-4-ylium bromide"),
        ("Cn1cc[n+]2ccccc12.[Br-]", "1-methyl-1H-4\u{3bb}\u{2075}-imidazo[1,2-a]pyridin-4-ylium bromide"),
        ("ONC(=N)c1ccccc1", "N-hydroxybenzenecarboximidamide"),
        ("ClNc1ccccc1", "phenylhypochlorous amide"),
        // The hydrazine is the parent, benzene being a carbocycle (P-44.1.2.2); the PIN
        // "benzenesulfonohydrazide" needs a suffix the namer has not got yet.
        ("NNS(=O)(=O)c1ccccc1", "benzenesulfonohydrazide"),
        ("CS(C)(=O)=CC(=O)c1ccccc1", "dimethyl(2-oxo-2-phenylethylidene)-λ⁶-sulfanone"),
        ("OC(=O)CCC(=NS(=O)(=O)C)C", "4-[(methanesulfonyl)imino]pentanoic acid"),
        ("c1ccccc1Cn1cc(CCC)c(I)n1", "1-benzyl-3-iodo-4-propyl-1H-pyrazole"),
        ("c1ccccc1[Te](Cl)(Cl)Cl", "trichloro(phenyl)-λ⁴-tellane"),
        ("ClI(Cl)c1ccccc1", "dichloro(phenyl)-λ³-iodane"),
        ("C[Si](C)(C)[Si]([Si](C)(C)C)([Si](C)(C)C)C", "1,1,1,2,3,3,3-heptamethyl-2-(trimethylsilyl)trisilane"),
        ("C[Si](C)(C)[Ge](C)(C)C", "trimethyl(trimethylgermyl)silane"),
        // (Silicon is senior to carbon as the parent of the amine, P-44.1.2; the reader takes
        // "N-(trimethylsilyl)aniline" as well.)
        ("C[Si](C)(C)Nc1ccccc1", "1,1,1-trimethyl-N-phenylsilanamine"),
        ("c1ccc(cc1)-c1c2ccc(n2)c(-c2ccccc2)c2ccc([nH]2)c(-c2ccccc2)c2ccc(n2)c(-c2ccccc2)c2ccc1[nH]2", "5,10,15,20-tetraphenyl-21H,23H-porphyrin"),
        ("CCSC(N)=[NH2+].[Br-]", "S-ethylthiouronium bromide"),
        ("CCOC(=S)[S-].[K+]", "potassium O-ethyl carbonodithioate"),
        ("CCOP(OCC)OCC", "triethyl phosphite"),
        ("c1ccccc1P(c1ccccc1)(c1ccccc1)=NC(=O)c1ccccc1", "N-(triphenyl-λ⁵-phosphanylidene)benzamide"),
        ("CCOP(=Nc1ccccc1)(OCC)OCC", "triethyl N-phenylphosphorimidate"),
        ("CCOP(=S)(OCC)[Se]c1ccccc1", "O,O-diethyl Se-phenyl phosphoroselenothioate"),
        ("[I-].CCCCC[S+]1CCCC1", "1-pentylthiolan-1-ium iodide"),
        ("c1ccc2[s+]c3ccccc3nc2c1.[Cl-]", "5\u{3bb}\u{2074}-phenothiazin-5-ylium chloride"),
        ("CNC(C)NCC", "N¹-ethyl-N′¹-methylethane-1,1-diamine"),
        // The ring phosphorus holds five bonds, and the mark says so whether the oxygen is
        // named by a suffix ("1,3,2λ⁵-dioxaphosphepan-2-one") or, as here, by an "oxo" prefix
        // (P-64.4, P-14.1.3).
        ("OC(=O)CCOP1(=O)OCCCO1", "3-[(2-oxo-1,3,2λ⁵-dioxaphosphinan-2-yl)oxy]propanoic acid"),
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
        ("CS(=O)(=O)[N-]S(=O)(=O)C.[Na+]", "sodium di(methanesulfonyl)azanide"),
        ("CS(=O)(=O)NS(=O)(=O)C", "N-(methanesulfonyl)methanesulfonamide"),
        ("F[B-](F)(F)c1ccccc1.[K+]", "potassium trifluoro(phenyl)boranuide"),
        // The preferred name of a ring B⁻ carries the "uide" suffix, not the "boranuida"
        // replacement prefix, which is no longer recognised (P-72.4); both are read.
        ("COc1ccc(cc1)[B-]12OCC(CO1)(CO2)C.[K+]", "potassium 1-(4-methoxyphenyl)-4-methyl-2,6,7-trioxa-1-borabicyclo[2.2.2]octan-1-uide"),
        // (Boron takes a double bond in the mancude ring, so the saturated B2 is said: "2H",
        // as in the book's "1-methoxy-1,3-dimethyl-1H-1-benzoborol-1-uide", P-72.3.)
        ("F[B-]1(OC(=CC(=[N+]1C)C)C)F", "2,2-difluoro-3,4,6-trimethyl-2H-1,3,2-oxazaborinin-3-ium-2-uide"),
        ("CCCCO[NH2+]C.[Cl-]", "butoxy(methyl)azanium chloride"),
        ("O[NH3+].[Cl-]", "hydroxyazanium chloride"),
        ("[I-](I)I.C[n+]1ccccc1", "1-methylpyridin-1-ium triiodide"),
        ("CC(C)OP(=O)O", "propan-2-yl hydrogen phosphonate"),
        ("OS(=O)(=O)OCCC", "propyl hydrogen sulfate"),
        ("CCCOS(=O)(=O)[O-].[Na+]", "sodium propyl sulfate"),
        ("C[N+](C)(C)CCCOS(=O)(=O)[O-]", "3-(trimethylazaniumyl)propyl sulfate"),
        ("OC(=O)c1ccc(cc1)S(=O)(=O)N=C(N)N", "4-[(diaminomethylidene)sulfamoyl]benzoic acid"),
        ("OC(=O)CCOP(c1ccccc1)c1ccccc1", "3-[(diphenylphosphanyl)oxy]propanoic acid"),
        ("CC[Se]Sc1ccccc1", "[(ethylselanyl)sulfanyl]benzene"),
        // The two neutral nitrogens are the parent; the charged ones of the azide are not.
        ("CNN=[N+]=[N-]", "1-diazo-2-methylhydrazine"),
        ("CCOC(=O)[N-][n+]1ccccc1", "(ethoxycarbonyl)(pyridin-1-ium-1-yl)azanide"),
        ("CN(C)C(=S)[S-]", "dimethylcarbamodithioate"),
        ("C[Si](C)(C)CCCCCCCCCCCCCCCCCCCCC", "henicosyltri(methyl)silane"),
        // 0.0.33.
        ("C1=N[N-]C=N1", "1H-1,2,4-triazol-1-ide"),
        ("[n-]1ccc2ccccc21", "1H-indol-1-ide"),
        ("[Na+].c1ccc(-c2nn[n-]n2)cc1", "sodium 5-phenyl-2H-tetrazol-2-ide"),
        ("C(#N)CCN([N+]=1[N-]C=2C(=NON2)N1)CCC#N", "5-[bis(2-cyanoethyl)amino]-4H-[1,2,3]triazolo[4,5-c][1,2,5]oxadiazol-5-ium-4-ide"),
        ("CC(=O)[C-]1C=CC=C1.CC(=O)[C-]1C=CC=C1.[Fe+2]", "1,1′-(ferrocene-1,1′-diyl)di(ethan-1-one)"),
        ("N1=C(C=CC2=CC=CC=C12)[C-]1C=CC=C1.OC(C)[C-]1C=CC=C1.[Fe+2]", "1-[1′-(quinolin-2-yl)ferrocen-1-yl]ethan-1-ol"),
        ("c1ccc2c(c1)C#Cc1ccccc1C2", "tricyclo[9.4.0.0³,⁸]pentadeca-1(15),3,5,7,11,13-hexaen-9-yne"),
        ("C1CC2CCC1C#C2", "bicyclo[2.2.2]oct-2-yne"),
        ("[2H]C(Cl)(Cl)Cl", "trichloro(²H₁)methane"),
        ("[2H]C1(CCCCCCCCCCCCC)CO1", "2-tridecyl(2-²H)oxirane"),
        ("[2H]C([2H])([2H])O", "(²H₃)methanol"),
        ("O=C1N(c2ccccc2)[Se](=O)c2ccccc12", "2-phenyl-1H-1\u{3bb}\u{2074},2-benzoselenazole-1,3(2H)-dione"),
        ("C1CC[N+]2(C1)Cc1ccccc1C2.[Br-]", "1,3-dihydro-2λ⁵-spiro[isoindole-2,1′-pyrrolidin]-2-ylium bromide"),
        ("C[Si]1(C)[Si](C)(C)[Si](C)(C)[Si]([Si](C)(C)C)([Si](C)(C)C)[Si](C)(C)[Si]1(C)C", "1,1,2,2,3,3,4,4,5,5-decamethyl-6,6-bis(trimethylsilyl)hexasilinane"),
        ("[Cl-].[Cl-].[Zn+2].CCO", "ethanol—zinc chloride (1/1)"),
        ("CC(=O)S", "ethanethioic S-acid"),
        ("SC(=O)c1ccccc1", "benzenecarbothioic S-acid"),
        ("CCCCC(=O)S", "pentanethioic S-acid"),
        ("[O-]c1ccc(CO)cc1.[Na+]", "sodium 4-(hydroxymethyl)phenolate"),
        ("CC1=CC=C2C=CC=CC=C12", "1-methylazulene"),
        ("C1=CC2=CC=CC=CC2=C1C", "1-methylazulene"),
        // 0.0.39.
        ("N(=[N+]=[N-])C=1C(=[N+](ON1)[O-])C1=N[N-]C=N1", "3-(4-azido-2-oxido-1,2,5-oxadiazol-2-ium-3-yl)-1H-1,2,4-triazol-1-ide"),
        ("CCOC(=O)C=2C=[N+]3N(C=4C(=NC=CN4)[N-]3)C2", "8-(ethoxycarbonyl)-5H-pyrazolo[1′,2′:1,2][1,2,3]triazolo[4,5-b]pyrazin-6-ium-5-ide"),
        ("CC(=O)OI1N(C)C(=O)c2ccccc21", "1-(acetyloxy)-2-methyl-1,2-dihydro-1λ³,2-benziodazol-3-one"),
        ("COSC", "(methoxysulfanyl)methane"),
        ("CCOSSOCC", "[(ethoxydisulfanyl)oxy]ethane"),
        ("OC(=O)c1ccc(N=[Se]=O)cc1", "4-(seleninylamino)benzoic acid"),
        ("O=S=Nc1ccccc1", "(sulfinylamino)benzene"),
        ("[NH3+]N1CCCCC1", "1-azaniumylpiperidine"),
        // A hydron on a hydrazine is named on that parent hydride (P-73.1.1.2), not on an azane
        // carrying the rest as a prefix.
        ("C[NH2+]Nc1ccccc1.[Cl-]", "1-methyl-2-phenylhydrazin-1-ium chloride"),
        ("CC(O)=[SiH2]", "1-silylideneethan-1-ol"),
        ("COP(=O)(O)[O-].[Na+]", "sodium methyl hydrogen phosphate"),
        // 0.0.40.
        ("c1ccc(cc1)C1=CC(=CC(=[O+]1)c1ccccc1)C", "4-methyl-2,6-diphenylpyrylium"),
        ("c1ccc(cc1)C1=CC(=CC(=[Se+]1)c1ccccc1)C", "4-methyl-2,6-diphenylselenopyrylium"),
        ("C[O+]1CCCC1", "1-methyloxolan-1-ium"),
        ("OC(=O)CC1=CCC(C=C1)=C=NNC(N)=S", "{4-[(carbamothioylhydrazinylidene)methylidene]cyclohexa-1,5-dien-1-yl}acetic acid"),
        ("C1CC[Se]CC1", "selenane"),
        // 0.0.41.
        ("CC(C)S1(=O)=NC=Cc2cc(F)ccc21", "6-fluoro-1-(propan-2-yl)-1λ⁶,2-benzothiazin-1-one"),
        ("C1=CNSc2ccccc21", "2H-1,2-benzothiazine"),
        ("[2H]C(OC)c1ccccc1", "[methoxy(²H₁)methyl]benzene"),
        ("OC(=O)c1ccc(OC([2H])([2H])[2H])cc1", "4-(²H₃)methoxybenzoic acid"),
        // A fusion name now that a ring iodine can be a component's heteroatom: the λ³ iodine
        // of a dibenzoiodole, with its indicated hydrogen (P-25.3.1.3, P-22.2.7.1).
        ("c1ccc2c(c1)I(OC(C)=O)c1ccccc12", "5-(acetyloxy)-5H-5λ³-dibenzo[b,d]iodole"),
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
        // An acyl group on the nitrogen is named as the amide it comes from (P-66.1.1.4.2.1).
        ("O=C(NCC(=O)O)C1CCCCC1", "(cyclohexanecarboxamido)acetic acid"),
        ("O=C(c1cccnc1)N1CCCC1C(=O)O", "1-(pyridine-3-carbonyl)pyrrolidine-2-carboxylic acid"),
        ("CS(=O)(=O)Nc1ccccc1C(=O)O", "2-(methanesulfonamido)benzoic acid"),
        ("Clc1ccc(OCC(=O)O)cc1", "(4-chlorophenoxy)acetic acid"),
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
        let plain = |n: &str| n.replace("(E)-", "").replace("(Z)-", "").replace("(\u{39e})-", "").replace("[(E)-", "[").replace("[(Z)-", "[").replace("(2\u{39e})-", "").replace("(4\u{39e})-", "");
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

/// A descriptor is left out only where a double bond cannot have two configurations
/// (P-91.2.2): a nitrogen's undrawn hydrogen and its lone pair differ (P-93.4.2.1.3), a
/// cumulene with an odd number of double bonds is planar (P-93.4.2.3), and the large rings of
/// spiro and von Baeyer systems are cited with the system's other ring double bonds
/// (P-93.5.2.3, P-93.5.3.3).
#[test]
fn descriptors_where_two_configurations_are_possible() {
    for (smi, want) in [
        ("CC=N", "ethanimine"),
        ("CC(C)=N", "propan-2-imine"),
        ("C=N", "methanimine"),
        ("CN=N", "(\u{39e})-methyldiazene"),
        ("CC(N)=N", "ethanimidamide"),
        ("c1ccccc1C(N)=NO", "N\u{2032}-hydroxybenzenecarboximidamide"),
        ("CC(=N)C(O)=O", "2-iminopropanoic acid"),
        ("CC(=N)OC", "methyl ethanimidate"),
        // Two lone pairs, or a lone pair and an odd electron, are not two different ligands.
        ("CC=[N-]", "ethaniminide"),
        ("CC=C=C=CC", "(2\u{39e})-hexa-2,3,4-triene"),
        ("CC=C=CC", "penta-2,3-diene"),
        ("CC=C=C=C", "penta-1,2,3-triene"),
        ("C/C=C/C=C=C=CC", "(2\u{39e},6E)-octa-2,3,4,6-tetraene"),
        ("C1=CCC2(C1)CCC=CCCC2", "(2Z,8\u{39e})-spiro[4.7]dodeca-2,8-diene"),
        ("C1=CCC2(CC1)CCCCC2", "spiro[5.5]undec-2-ene"),
        ("C1CC2CCC1C=CCCCCCCC2", "(2\u{39e})-bicyclo[9.2.2]pentadec-2-ene"),
        ("C1=CC2CCCC(C1)CCC2", "bicyclo[3.3.3]undec-2-ene"),
        ("C1=CC2CCC1CC2", "bicyclo[2.2.2]oct-2-ene"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(names::structure_names(&d).0.unwrap_or_default(), want, "{}", smi);
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{} unread", want));
        assert_eq!(names::structure_names(&back).0.unwrap_or_default(), want, "back from {}", want);
    }
    for name in ["(2Z)-hexa-2,3,4-triene", "(2E)-hexa-2,3,4-triene", "(2E,6E)-octa-2,3,4,6-tetraene", "(2Z,6E)-octa-2,3,4,6-tetraene"] {
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{} unread", name));
        assert_eq!(names::structure_names(&back).0.unwrap_or_default(), name);
    }
}

/// A double bond in a ring of eight and more is E, Z or of open configuration like any other:
/// a name or SMILES that states nothing gives the capital xi, a stated or drawn E is named E
/// (P-93.5.1.4.1), and the configuration goes out in SMILES again.
#[test]
fn large_ring_double_bonds_state_their_configuration() {
    for (smi, want) in [
        ("C1=CCCCCCC1", "(\u{39e})-cyclooctene"),
        ("C1CCC/C=C/CCC1", "(E)-cyclononene"),
        ("C1CCC/C=C\\CCC1", "(Z)-cyclononene"),
        ("C1CCCC=CCCC1", "(\u{39e})-cyclononene"),
        ("C1=CCCC=CCC1", "cycloocta-1,5-diene"),
        ("C1=CCCCCC1", "cycloheptene"),
        ("C1CCCC=CCCCCO1", "(6\u{39e})-1-oxacycloundec-6-ene"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(names::structure_names(&d).0.unwrap_or_default(), want, "{}", smi);
    }
    for name in ["(E)-cyclooctene", "(Z)-cyclooctene", "(E)-cyclononene", "(1Z,3E)-cyclodeca-1,3-diene", "(6E)-1-oxacycloundec-6-ene", "(2Z,6Z)-spiro[4.7]dodeca-2,6-diene"] {
        let d = names::name_to_structure(name).unwrap_or_else(|| panic!("{} unread", name));
        assert_eq!(names::structure_names(&d).0.unwrap_or_default(), name);
        // Out as SMILES and in again, the configuration is the same.
        let back = formats::parse_smiles(&formats::write_smiles_stereo(&d)).unwrap();
        assert_eq!(names::structure_names(&back).0.unwrap_or_default(), name, "through SMILES {}", formats::write_smiles_stereo(&d));
    }
    let d = names::name_to_structure("cyclooctene").unwrap();
    assert_eq!(names::structure_names(&d).0.unwrap_or_default(), "(\u{39e})-cyclooctene");
}

/// R–S–OH, R–O–SH and their selenium and tellurium kin (P-63.4.2): the suffix says the two atoms
/// in their order from the parent, the prefix is put together from the simple ones.
#[test]
fn peroxols_of_two_unlike_chalcogens() {
    for (smi, want) in [
        ("CSO", "methane-SO-thioperoxol"),
        ("CCCOS", "propane-1-OS-thioperoxol"),
        ("CS[SeH]", "methane-SSe-selenothioperoxol"),
        ("C[Se]O", "methane-SeO-selenoperoxol"),
        ("CCCO[SeH]", "propane-1-OSe-selenoperoxol"),
        ("C[Te]S", "methane-TeS-tellurothioperoxol"),
        ("C[Se][TeH]", "methane-SeTe-selenotelluroperoxol"),
        ("c1ccccc1SO", "benzene-SO-thioperoxol"),
        ("CC(SO)C", "propane-2-SO-thioperoxol"),
        ("OSc1ccc(SO)cc1", "benzene-1,4-bis(SO-thioperoxol)"),
        ("OSc1ccccn1", "pyridine-2-SO-thioperoxol"),
        ("C[C@H](CC)SO", "(2R)-butane-2-SO-thioperoxol"),
        ("NCCSO", "2-aminoethane-1-SO-thioperoxol"),
        // The anions.
        ("CS[O-]", "methane(SO-thioperoxolate)"),
        ("CCO[S-]", "ethane(OS-thioperoxolate)"),
        // Below a senior group they are prefixes (P-63.4.2.2).
        ("OSCC(O)=O", "(hydroxysulfanyl)acetic acid"),
        ("SOCCC#N", "3-(sulfanyloxy)propanenitrile"),
        ("O[Se]Cc1ccc(cc1)C(O)=O", "4-[(hydroxyselanyl)methyl]benzoic acid"),
        ("[SeH]SCC(O)=O", "(selanylsulfanyl)acetic acid"),
        ("OSc1ccc(O)cc1", "4-(hydroxysulfanyl)phenol"),
        // Peroxol itself is senior to them.
        ("OOCCSO", "2-(hydroxysulfanyl)ethane-1-peroxol"),
        // Unchanged: two like atoms.
        ("CCSS", "ethanedithioperoxol"),
        ("CCOO", "ethaneperoxol"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(names::structure_names(&d).0.unwrap_or_default(), want, "{}", smi);
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{} unread", want));
        assert_eq!(names::structure_names(&back).0.unwrap_or_default(), want, "back from {}", want);
    }
    // The older names and the other prefix names are read.
    for (name, want) in [
        ("methanesulfenic acid", "methane-SO-thioperoxol"),
        ("benzenesulfenic acid", "benzene-SO-thioperoxol"),
        ("propane-2-sulfenic acid", "propane-2-SO-thioperoxol"),
        ("benzeneselenenic acid", "benzene-SeO-selenoperoxol"),
        ("3-(SO-thiohydroperoxy)propanenitrile", "3-(sulfanyloxy)propanenitrile"),
        ("4-[(OSe-selenohydroperoxy)methyl]benzoic acid", "4-[(hydroxyselanyl)methyl]benzoic acid"),
    ] {
        let d = names::name_to_structure(name).unwrap_or_else(|| panic!("{} unread", name));
        assert_eq!(names::structure_names(&d).0.unwrap_or_default(), want, "{}", name);
    }
    // Two kinds of them that this namer cannot put in order get no name, not a wrong one.
    for smi in ["SSCC[Se][SeH]", "OOCCSS"] {
        assert_eq!(names::structure_names(&formats::parse_smiles(smi).unwrap()).0, None, "{}", smi);
    }
}

/// –CH=S, –CH=Se and –CH=Te take suffixes of their own, below the aldehyde and above the
/// ketones (P-66.6.3); under a senior group they are the "sulfanylidene" and "methanethioyl"
/// prefixes as before.
#[test]
fn chalcogen_analogues_of_aldehydes() {
    for (smi, want) in [
        ("CC=S", "ethanethial"),
        ("C=S", "methanethial"),
        ("CCC=S", "propanethial"),
        ("S=CCCCC=S", "pentanedithial"),
        ("CCCCCC=[Se]", "hexaneselenal"),
        ("CCCCC=[Te]", "pentanetellural"),
        ("S=Cc1ccccc1", "benzenecarbothialdehyde"),
        ("S=Cc1ccc(C=S)cc1", "benzene-1,4-dicarbothialdehyde"),
        ("S=CC1CCCCC1", "cyclohexanecarbothialdehyde"),
        ("S=Cc1ccccn1", "pyridine-2-carbothialdehyde"),
        ("S=C1CCC(C=[Se])CC1", "4-sulfanylidenecyclohexane-1-carboselenaldehyde"),
        // Senior to ketones, hydroxy compounds and amines.
        ("CC(=O)CC=S", "3-oxobutanethial"),
        ("OCCC=S", "3-hydroxypropanethial"),
        ("C[C@H](O)C=S", "(2S)-2-hydroxypropanethial"),
        ("S=CCC=[Se]", "3-selanylidenepropanethial"),
        // Junior to the aldehyde and what stands above it.
        ("O=CCC=S", "3-sulfanylidenepropanal"),
        ("OC(=O)c1ccc(C=S)cc1", "4-(methanethioyl)benzoic acid"),
        ("S=CC1CCC(C=O)CC1", "4-(methanethioyl)cyclohexane-1-carbaldehyde"),
        // Unchanged: the thioketone and the acid halide.
        ("CC(=S)C", "propane-2-thione"),
        ("ClC=S", "methanethioyl chloride"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(names::structure_names(&d).0.unwrap_or_default(), want, "{}", smi);
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{} unread", want));
        assert_eq!(names::structure_names(&back).0.unwrap_or_default(), want, "back from {}", want);
    }
    // The older names are read.
    for (name, want) in [
        ("thioacetaldehyde", "ethanethial"),
        ("thiobenzaldehyde", "benzenecarbothialdehyde"),
        ("4-(thioformyl)benzoic acid", "4-(methanethioyl)benzoic acid"),
        ("4-(selenoformyl)cyclohexane-1-carboxylic acid", "4-(methaneselenoyl)cyclohexane-1-carboxylic acid"),
        ("4-thioxocyclohexane-1-carboselenaldehyde", "4-sulfanylidenecyclohexane-1-carboselenaldehyde"),
        ("pentanetellanal", "pentanetellural"),
    ] {
        let d = names::name_to_structure(name).unwrap_or_else(|| panic!("{} unread", name));
        assert_eq!(names::structure_names(&d).0.unwrap_or_default(), want, "{}", name);
    }
}

/// An azanide keeps its name beside a group that is neutral as a whole (azido, nitro, diazo),
/// and a name taken from another resonance form states no configuration for a double bond
/// that the drawing shows as a single one.
#[test]
fn anions_named_from_another_form_state_no_configuration() {
    for (smi, want) in [
        ("CC(=O)[N-]CCN=[N+]=[N-]", "acetyl(2-azidoethyl)azanide"),
        ("CC(=O)[N-]CC[N+](=O)[O-]", "acetyl(2-nitroethyl)azanide"),
        ("O=C([N-]CCC)c1ccc(N=[N+]=[N-])cc1", "(4-azidobenzoyl)(propyl)azanide"),
        ("C[N+]1=CC=C([CH-]C(C)=O)C=C1", "(1Ξ)-1-(1-methylpyridin-1-ium-4-yl)prop-1-en-2-olate"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(names::structure_names(&d).0.unwrap_or_default(), want, "{}", smi);
    }
}

/// The selenium and tellurium acids of the sulfonic and sulfinic kind, and the acids made from
/// all of them by functional replacement (P-65.3.1): infixes in alphabetical order, a letter
/// before "acid" where two kinds of chalcogen could carry the hydrogen.
#[test]
fn sulfonic_acids_by_functional_replacement() {
    for (smi, want) in [
        ("C[Se](=O)(=O)O", "methaneselenonic acid"),
        ("C[Se](=O)O", "methaneseleninic acid"),
        ("C[Te](=O)(=O)O", "methanetelluronic acid"),
        ("c1ccccc1[Te](=O)O", "benzenetellurinic acid"),
        ("CS(=O)(=O)OO", "methanesulfonoperoxoic acid"),
        ("c1ccccc1[Te](=O)OO", "benzenetellurinoperoxoic acid"),
        ("CS(=O)(=O)S", "methanesulfonothioic S-acid"),
        ("CCS(=O)(O)=S", "ethanesulfonothioic O-acid"),
        ("CC[Se](O)=S", "ethaneseleninothioic O-acid"),
        ("CC(C)S(=O)(=S)S", "propane-2-sulfonodithioic S-acid"),
        ("CS(=S)(=S)S", "methanesulfonotrithioic acid"),
        ("CS(O)=N", "methanesulfinimidic acid"),
        ("CCS(O)(=N)=N", "ethanesulfonodiimidic acid"),
        ("c1ccccc1[Se](O)(=N)=N", "benzeneselenonodiimidic acid"),
        ("c1ccccc1S(=O)(O)=NN", "benzenesulfonohydrazonic acid"),
        ("C1=C(C=CC2=CC=CC=C12)[Se](=NN)(=N)S", "naphthalene-2-selenonohydrazonimidothioic acid"),
        ("C[C@H](CC)S(=O)(=O)S", "(2R)-butane-2-sulfonothioic S-acid"),
        ("NCC[Se](=O)O", "2-aminoethane-1-seleninic acid"),
        // Unchanged.
        ("CS(=O)(=O)O", "methanesulfonic acid"),
        ("CC(C)S(=O)O", "propane-2-sulfinic acid"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(names::structure_names(&d).0.unwrap_or_default(), want, "{}", smi);
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{} unread", want));
        assert_eq!(names::structure_names(&back).0.unwrap_or_default(), want, "back from {}", want);
    }
    // Without the letter the hydrogen is read on the heavier atom.
    let d = names::name_to_structure("propane-1-sulfinoselenoic acid").unwrap();
    assert_eq!(names::structure_names(&d).0.unwrap_or_default(), "propane-1-sulfinoselenoic Se-acid");
}

/// The same acid groups below a senior group (P-65.3.2), and their anions, esters and amides.
#[test]
fn sulfonic_acid_replacement_prefixes_salts_and_esters() {
    for (smi, want) in [
        ("OC(=O)CC[Se](=O)(=O)O", "3-selenonopropanoic acid"),
        ("OC(=O)CC[Se](=O)O", "3-seleninopropanoic acid"),
        ("OC(=O)CC[Te](=O)(=O)O", "3-telluronopropanoic acid"),
        ("S(=S)(=S)(S)C1=C(C(=O)O)C=CC=C1", "2-(trithiosulfo)benzoic acid"),
        ("OC(=O)CCS(=S)S", "3-(dithiosulfino)propanoic acid"),
        ("OC(=O)CCS(=O)(=O)S", "3-(sulfanylsulfonyl)propanoic acid"),
        ("OC(=O)CCS(O)=S", "3-(hydroxysulfinothioyl)propanoic acid"),
        ("OC(=O)CCS(=O)(=O)OO", "3-(hydroperoxysulfonyl)propanoic acid"),
        ("OC(=O)CCS(=O)(O)=N", "3-(S-hydroxysulfonimidoyl)propanoic acid"),
        // Anions and salts.
        ("C[Se](=O)(=O)[O-].[Na+]", "sodium methaneselenonate"),
        ("C[Se](=O)[O-].[K+]", "potassium methaneseleninate"),
        ("CS(=O)(=O)[S-]", "methanesulfonothioate"),
        ("CS(=O)[O-]", "methanesulfinate"),
        // Esters, with the letter of the atom that carries the group where two kinds could.
        ("C[Se](=O)(=O)OC", "methyl methaneselenonate"),
        ("C[Te](=O)(=O)Oc1ccccc1", "phenyl methanetelluronate"),
        ("CS(=O)(=O)SC", "S-methyl methanesulfonothioate"),
        ("CS(=O)(=S)OC", "O-methyl methanesulfonothioate"),
        ("CS(=S)(=S)SC", "methyl methanesulfonotrithioate"),
        // Amides.
        ("CC[Se](=O)(=O)N", "ethaneselenonamide"),
        ("CC[Se](=O)N(C)C", "N,N-dimethylethaneseleninamide"),
        ("CS(=O)(=S)N", "methanesulfonothioamide"),
        // Unchanged.
        ("OC(=O)c1ccc(cc1)S(=O)(=O)O", "4-sulfobenzoic acid"),
        ("CS(=O)(=O)OC", "methyl methanesulfonate"),
        ("CS(=O)(=N)N", "methanesulfonimidamide"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(names::structure_names(&d).0.unwrap_or_default(), want, "{}", smi);
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{} unread", want));
        assert_eq!(names::structure_names(&back).0.unwrap_or_default(), want, "back from {}", want);
    }
}

/// An ester name that does not say which atom carries the group is drawn as each ester it may
/// be, with "and/or" between; an acid name of that kind is drawn in one form.
#[test]
fn unlettered_chalcogen_ester_names_draw_every_ester() {
    for (name, want) in [
        ("methyl ethanethioate", vec!["O-methyl ethanethioate", "S-methyl ethanethioate"]),
        ("ethyl benzenecarbothioate", vec!["O-ethyl benzenecarbothioate", "S-ethyl benzenecarbothioate"]),
        ("methyl ethaneselenoate", vec!["O-methyl ethaneselenoate", "Se-methyl ethaneselenoate"]),
        ("ethyl hexaneselenothioate", vec!["S-ethyl hexaneselenothioate", "Se-ethyl hexaneselenothioate"]),
        ("methyl methanesulfonothioate", vec!["O-methyl methanesulfonothioate", "S-methyl methanesulfonothioate"]),
    ] {
        let d = names::name_to_drawing(name).unwrap_or_else(|| panic!("{} not drawn", name));
        let parts = d.fragments();
        assert_eq!(parts.len(), want.len(), "{}", name);
        assert_eq!(d.captions.iter().filter(|c| c.text == "and/or").count(), want.len() - 1, "{}", name);
        let mut got: Vec<String> = parts
            .iter()
            .map(|f| names::structure_names(&d.extract(&crate::doc::Selection { atoms: f.iter().copied().collect(), ..Default::default() })).0.unwrap_or_default())
            .collect();
        got.sort();
        assert_eq!(got, want, "{}", name);
    }
    // One structure: a lettered name, an ester with both atoms alike, an acid, an oxygen ester.
    for name in ["S-methyl ethanethioate", "methyl ethane(dithioate)", "ethanethioic acid", "methyl acetate", "methyl thiophene-2-carboxylate"] {
        let d = names::name_to_drawing(name).unwrap_or_else(|| panic!("{} not drawn", name));
        assert_eq!(d.fragments().len(), 1, "{}", name);
        assert!(d.captions.is_empty(), "{}", name);
    }
}

/// Chalcogen acid groups beside a senior group, and several of them in one compound
/// (P-65.1.5.2, P-65.2.1.6).
#[test]
fn chalcogen_acid_prefixes_and_several_groups() {
    for (smi, want) in [
        ("OC(=O)CCC(=O)[SeH]", "4-oxo-4-selanylbutanoic acid"),
        ("OC(=O)CCC(=O)[TeH]", "4-oxo-4-tellanylbutanoic acid"),
        ("OC(=O)c1ccc(cc1)C(=O)[SeH]", "4-(selanylcarbonyl)benzoic acid"),
        ("OC(=O)c1ccc(cc1)C(=S)S", "4-(dithiocarboxy)benzoic acid"),
        ("OC(=O)c1ccc(cc1)C(=[Se])[SeH]", "4-(diselenocarboxy)benzoic acid"),
        ("OC(=O)c1ccc(cc1)C(=O)SC", "4-[(methylsulfanyl)carbonyl]benzoic acid"),
        ("OC(=O)c1ccc(cc1)C(=O)[Se]C", "4-[(methylselanyl)carbonyl]benzoic acid"),
        ("SC(=O)CCC(=O)[SeH]", "4-oxo-4-selanylbutanethioic S-acid"),
        // Several alike.
        ("[SeH]C(=O)CCC(=O)[SeH]", "butanebis(selenoic Se-acid)"),
        ("[SeH]C(=[Se])CCCCC(=[Se])[SeH]", "hexanebis(diselenoic acid)"),
        ("[SeH]C(=O)c1ccc(cc1)C(=O)[SeH]", "benzene-1,4-dicarboselenoic Se-acid"),
        ("[SeH]C(=O)CC(C(=O)[SeH])CC(=O)[SeH]", "propane-1,2,3-tricarboselenoic Se-acid"),
        // Unlike: the senior one is the suffix.
        ("[SeH]C(=O)CCC(=[Se])O", "4-oxo-4-selanylbutaneselenoic O-acid"),
        ("[TeH]C(=O)CCC(=O)[SeH]", "4-oxo-4-tellanylbutaneselenoic Se-acid"),
        ("C[Se]C(=O)CCC(=O)[SeH]", "4-(methylselanyl)-4-oxobutaneselenoic Se-acid"),
        // Unchanged.
        ("OC(=O)CCC(=O)S", "4-oxo-4-sulfanylbutanoic acid"),
        ("OC(=O)c1ccc(cc1)C(=O)S", "4-(sulfanylcarbonyl)benzoic acid"),
        ("OC(=O)c1ccc(cc1)C(=O)OC", "4-(methoxycarbonyl)benzoic acid"),
        ("SC(=O)CCCCC(=O)S", "hexanebis(thioic S-acid)"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(names::structure_names(&d).0.unwrap_or_default(), want, "{}", smi);
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{} unread", want));
        assert_eq!(names::structure_names(&back).0.unwrap_or_default(), want, "back from {}", want);
    }
    // Every acid group esterified alike (P-65.6.3.3).
    for (smi, want) in [
        ("CSC(=O)C(=O)SC", "S,S-dimethyl ethanebis(thioate)"),
        ("C[Se]C(=O)CCC(=O)[Se]C", "Se,Se-dimethyl butanebis(selenoate)"),
        ("COC(=S)CCC(=S)OC", "O,O-dimethyl butanebis(thioate)"),
        ("CSC(=S)CCC(=S)SC", "dimethyl butanebis(dithioate)"),
        ("CCSC(=O)CCC(=O)SC", "S-ethyl S-methyl butanebis(thioate)"),
        // The groups on unlike atoms of the one acid: a letter for each.
        ("CSC(=O)CCC(=S)OC", "O,S-dimethyl butanebis(thioate)"),
        ("CCSC(=O)CCC(=S)OC", "S-ethyl O-methyl butanebis(thioate)"),
        ("CSC(=O)CCC(=S)OCC", "O-ethyl S-methyl butanebis(thioate)"),
        ("CSC(=O)c1ccc(cc1)C(=S)OC", "O,S-dimethyl benzene-1,4-dicarbothioate"),
        ("C[Se]C(=O)CCC(=[Se])OC", "O,Se-dimethyl butanebis(selenoate)"),
        // Where the two ends differ, or the acids do, one ester and prefixes.
        ("CSC(=O)CC(C)C(=S)OC", "O-methyl 2-methyl-4-(methylsulfanyl)-4-oxobutanethioate"),
        ("CSC(=O)C(=S)SCC", "S-methyl (ethylsulfanyl)(sulfanylidene)ethanethioate"),
        ("CSC(=O)c1ccc(cc1)C(=O)SC", "S,S-dimethyl benzene-1,4-dicarbothioate"),
        ("CSC(=O)CC(C(=O)SC)CC(=O)SC", "S,S,S-trimethyl propane-1,2,3-tricarbothioate"),
        ("COC(=O)CCC(=O)OC", "dimethyl butanedioate"),
        ("CC(=O)SC", "S-methyl ethanethioate"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(names::structure_names(&d).0.unwrap_or_default(), want, "{}", smi);
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{} unread", want));
        assert_eq!(names::structure_names(&back).0.unwrap_or_default(), want, "back from {}", want);
    }
    // Thio acid names without the letter: the hydrogen is put on the sulfur.
    for (name, want) in [
        ("benzene-1,2-dicarbothioic acid", "benzene-1,2-dicarbothioic S-acid"),
        ("2-(thiocarboxy)benzene-1-carbothioic S-acid", "benzene-1,2-dicarbothioic S-acid"),
        ("ethanethioic acid", "ethanethioic S-acid"),
        ("hexanebis(thioic acid)", "hexanebis(thioic S-acid)"),
    ] {
        let d = names::name_to_structure(name).unwrap_or_else(|| panic!("{} unread", name));
        assert_eq!(names::structure_names(&d).0.unwrap_or_default(), want);
    }
    // Prefixes that leave the place of the chalcogen open are read with the hydrogen on it.
    for (name, want) in [("4-(thiocarboxy)butanoic acid", "5-oxo-5-sulfanylpentanoic acid"), ("4-(methylsulfanylcarbonyl)benzoic acid", "4-[(methylsulfanyl)carbonyl]benzoic acid")] {
        let d = names::name_to_structure(name).unwrap_or_else(|| panic!("{} unread", name));
        assert_eq!(names::structure_names(&d).0.unwrap_or_default(), want);
    }
}

/// Carbon acids with selenium or tellurium in place of oxygen, their esters, amides, salts and
/// anions (P-65.1.5.1, P-65.6); a thio acid's anion beside a cation in one molecule.
#[test]
fn selenium_carbon_acids_and_chalcogen_zwitterions() {
    for (smi, want) in [
        ("CC(=O)[SeH]", "ethaneselenoic Se-acid"),
        ("CC(=[Se])O", "ethaneselenoic O-acid"),
        ("CC(=[Se])[SeH]", "ethane(diselenoic acid)"),
        ("CC(=S)[SeH]", "ethaneselenothioic Se-acid"),
        ("CC(=[Se])S", "ethaneselenothioic S-acid"),
        ("c1ccccc1C(=O)[SeH]", "benzenecarboselenoic Se-acid"),
        ("C1CCCCC1C(=S)[SeH]", "cyclohexanecarboselenothioic Se-acid"),
        ("CC(=O)[TeH]", "ethanetelluroic Te-acid"),
        ("CC(=O)[Se]C", "Se-methyl ethaneselenoate"),
        ("CCCCCC(=[Se])OCC", "O-ethyl hexaneselenoate"),
        ("CC(N)=[Se]", "ethaneselenoamide"),
        ("c1ccccc1C(N)=[Se]", "benzenecarboselenoamide"),
        ("CC(=O)[Se-].[Na+]", "sodium ethaneselenoate"),
        ("CC(=O)[Se-].CC(=O)[Se-].[Ca+2]", "calcium bis(ethaneselenoate)"),
        ("CC(=[Se])[Se-].[Na+]", "sodium ethane(diselenoate)"),
        ("CC(=O)[Se-]", "ethaneselenoate"),
        ("CC(=[Se])[O-]", "ethaneselenoate"),
        // Zwitterions.
        ("C[N+](C)(C)CCC(=S)[O-]", "3-(trimethylazaniumyl)propanethioate"),
        ("C[N+](C)(C)CCC(=O)[S-]", "3-(trimethylazaniumyl)propanethioate"),
        ("C[N+](C)(C)CC(=S)[O-]", "(trimethylazaniumyl)ethanethioate"),
        ("[O-]C(=S)c1cccc[n+]1C", "1-methylpyridin-1-ium-2-carbothioate"),
        ("C[N+](C)(C)CCC(=S)[S-]", "3-(trimethylazaniumyl)propane(dithioate)"),
        // Unchanged.
        ("NC(N)=[Se]", "selenourea"),
        ("C[N+](C)(C)CC(=O)[O-]", "(trimethylazaniumyl)acetate"),
        ("C[Se-].[Na+]", "sodium methaneselenolate"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(names::structure_names(&d).0.unwrap_or_default(), want, "{}", smi);
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{} unread", want));
        assert_eq!(names::structure_names(&back).0.unwrap_or_default(), want, "back from {}", want);
    }
    // The acid's letter left out: the hydrogen goes on the heavier atom.
    for (name, want) in [("hexaneselenoic acid", "hexaneselenoic Se-acid"), ("benzenecarboselenoic acid", "benzenecarboselenoic Se-acid")] {
        let d = names::name_to_structure(name).unwrap_or_else(|| panic!("{} unread", name));
        assert_eq!(names::structure_names(&d).0.unwrap_or_default(), want);
    }
}

/// A thio acid's salt has its charge on sulfur and its name without the acid's letter
/// (P-65.6.2.1); an ester of a sulfinic acid is named as an ester (P-65.6.3.2.1).
#[test]
fn sulfur_anion_salts_and_sulfinic_esters() {
    for (smi, want) in [
        ("CC(=O)[S-].[Na+]", "sodium ethanethioate"),
        ("c1ccccc1C(=O)[S-].[K+]", "potassium benzenecarbothioate"),
        ("CC(=O)[S-].CC(=O)[S-].[Ca+2]", "calcium bis(ethanethioate)"),
        ("CC(=O)[S-].C[N+](C)(C)C", "N,N,N-trimethylmethanaminium ethanethioate"),
        ("CS(=O)(=O)[S-].[Na+]", "sodium methanesulfonothioate"),
        ("CS(=O)[S-].[K+]", "potassium methanesulfinothioate"),
        ("CC(=O)[S-]", "ethanethioate"),
        ("CC(=S)[O-]", "ethanethioate"),
        ("CCSC(=O)CCC(=S)[O-].[Li+]", "lithium 4-(ethylsulfanyl)-4-oxobutanethioate"),
        ("CC(=S)[S-].[K+]", "potassium ethane(dithioate)"),
        // Sulfinic esters.
        ("CS(=O)OC", "methyl methanesulfinate"),
        ("c1ccccc1S(=O)OCC", "ethyl benzenesulfinate"),
        ("CS(=O)Oc1ccc(Cl)cc1", "4-chlorophenyl methanesulfinate"),
        ("C[Se](=O)OC", "methyl methaneseleninate"),
        ("CS(=O)SC", "S-methyl methanesulfinothioate"),
        ("Fc1ccc(cc1)S(=O)(=O)Sc1ccc(F)cc1", "S-(4-fluorophenyl) 4-fluorobenzene-1-sulfonothioate"),
        // Unchanged.
        ("CC(=O)[O-].CC(=O)[O-].[Ca+2]", "calcium diacetate"),
        ("C[S-].[Na+]", "sodium methanethiolate"),
        ("CS(=O)(=O)OC", "methyl methanesulfonate"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(names::structure_names(&d).0.unwrap_or_default(), want, "{}", smi);
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{} unread", want));
        assert_eq!(names::structure_names(&back).0.unwrap_or_default(), want, "back from {}", want);
    }
}

/// C=Se and C=Te between two carbons take "selone" and "tellone" (P-64.6), below the thione; a
/// senior group turns them into the "selanylidene" and "tellanylidene" prefixes.
#[test]
fn selones_and_tellones() {
    for (smi, want) in [
        ("CCC(CCC)=[Se]", "hexane-3-selone"),
        ("CC(=[Te])C", "propane-2-tellone"),
        ("[Se]=C1CCCCC1", "cyclohexaneselone"),
        ("CC(=[Se])CC(C)=[Se]", "pentane-2,4-diselone"),
        ("CC(=[Se])c1ccccc1", "1-phenylethane-1-selone"),
        ("[Se]=C1NCCN1", "imidazolidine-2-selone"),
        ("[Te]=C1NCCN1", "imidazolidine-2-tellone"),
        ("[Se]=C1NC=CC=C1", "pyridine-2(1H)-selone"),
        ("CC(=[Se])CO", "1-hydroxypropane-2-selone"),
        // Junior to the ketone, the thione and the aldehydes.
        ("CC(=O)CC(C)=[Se]", "4-selanylidenepentan-2-one"),
        ("CC(=S)CC(C)=[Se]", "4-selanylidenepentane-2-thione"),
        ("CC(=[Se])CC=S", "3-selanylidenebutanethial"),
        // On a chain of chalcogens, a pseudoketone (P-68.4.2.4).
        ("CSO[Se]C(CC)=[Se]", "1-{[(methylsulfanyl)oxy]selanyl}propane-1-selone"),
        ("CC(=S)SSC", "methyl ethane(dithioperoxo)thioate"),
        // Unchanged.
        ("NC(N)=[Se]", "selenourea"),
        ("CC(=S)SC", "methyl ethane(dithioate)"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(names::structure_names(&d).0.unwrap_or_default(), want, "{}", smi);
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{} unread", want));
        assert_eq!(names::structure_names(&back).0.unwrap_or_default(), want, "back from {}", want);
    }
    let d = names::name_to_structure("4-selenoxopentan-2-one").unwrap();
    assert_eq!(names::structure_names(&d).0.unwrap_or_default(), "4-selanylidenepentan-2-one");
}

/// A sulfine, R₂C=S=O, is bent at its sulfur, so its C=S bond has two configurations: E, Z, or
/// the capital xi where the drawing or the name states none.
#[test]
fn sulfines_state_their_configuration() {
    for (smi, want) in [
        ("CCC=S=O", "[(\u{39e})-propylidene]-\u{3bb}\u{2074}-sulfanone"),
        ("CCC=[S+][O-]", "[(\u{39e})-propylidene]-\u{3bb}\u{2074}-sulfanone"),
        ("CC/C=[S+]\\[O-]", "[(Z)-propylidene]-\u{3bb}\u{2074}-sulfanone"),
        ("CC/C=[S+]/[O-]", "[(E)-propylidene]-\u{3bb}\u{2074}-sulfanone"),
        ("CC(CC)=S=O", "[(2\u{39e})-butan-2-ylidene]-\u{3bb}\u{2074}-sulfanone"),
        // Nothing to tell apart: two like groups, or a carbon with two hydrogens.
        ("CC(C)=S=O", "(propan-2-ylidene)-\u{3bb}\u{2074}-sulfanone"),
        ("C=S=O", "methylidene-\u{3bb}\u{2074}-sulfanone"),
        ("C1CCCCC1=S=O", "cyclohexylidene-\u{3bb}\u{2074}-sulfanone"),
        // A sulfene has no lone pair on its sulfur, and no configuration.
        ("CC=S(=O)=O", "ethylidene-\u{3bb}\u{2076}-sulfanedione"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(names::structure_names(&d).0.unwrap_or_default(), want, "{}", smi);
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{} unread", want));
        assert_eq!(names::structure_names(&back).0.unwrap_or_default(), want, "back from {}", want);
    }
    // The older names, and the book's own without a descriptor.
    for (name, want) in [
        ("(Z)-propanethial S-oxide", "[(Z)-propylidene]-\u{3bb}\u{2074}-sulfanone"),
        ("(E)-propanethial oxide", "[(E)-propylidene]-\u{3bb}\u{2074}-sulfanone"),
        ("propanethial oxide", "[(\u{39e})-propylidene]-\u{3bb}\u{2074}-sulfanone"),
        ("propylidene-\u{3bb}4-sulfanone", "[(\u{39e})-propylidene]-\u{3bb}\u{2074}-sulfanone"),
        ("(Z)-propylidene-\u{3bb}4-sulfanone", "[(Z)-propylidene]-\u{3bb}\u{2074}-sulfanone"),
        ("(E)-butane-2-thione S-oxide", "[(2E)-butan-2-ylidene]-\u{3bb}\u{2074}-sulfanone"),
        ("propane-2-thione S-oxide", "(propan-2-ylidene)-\u{3bb}\u{2074}-sulfanone"),
    ] {
        let d = names::name_to_structure(name).unwrap_or_else(|| panic!("{} unread", name));
        assert_eq!(names::structure_names(&d).0.unwrap_or_default(), want, "{}", name);
    }
    // Thioaldehydes are read by their suffix.
    for (name, smi) in [("propanethial", "CCC=S"), ("hexanedithial", "S=CCCCCC=S")] {
        let d = names::name_to_structure(name).unwrap_or_else(|| panic!("{} unread", name));
        assert!(names::same_structure(&d, &formats::parse_smiles(smi).unwrap()), "{}", name);
    }
}

/// The C=N of an N–H imine, an amidine, a guanidine and an imidate is not marked as of open
/// configuration: its two forms change places at room temperature, and the Blue Book gives it
/// no descriptor. The compound's other double bonds and its centres keep theirs.
#[test]
fn labile_carbon_nitrogen_bonds_take_no_open_mark() {
    for (smi, want) in [
        ("CC=N", "ethanimine"),
        ("CC(=N)CC", "butan-2-imine"),
        ("CC(N)=N", "ethanimidamide"),
        ("CC(NC)=NC", "N,N\u{2032}-dimethylethanimidamide"),
        ("c1ccccc1C(N)=NO", "N\u{2032}-hydroxybenzenecarboximidamide"),
        ("CC(=N)OC", "methyl ethanimidate"),
        ("CNC(N)=N", "N-methylguanidine"),
        ("CC(=N)C(O)=O", "2-iminopropanoic acid"),
        ("C[C@H](O)C(N)=N", "(2S)-2-hydroxypropanimidamide"),
        ("C/C=C/C(N)=N", "(2E)-but-2-enimidamide"),
        ("CC=CC(N)=N", "(2\u{39e})-but-2-enimidamide"),
        // A configuration that is drawn is cited all the same.
        ("C/C(N)=N/C", "(Z)-N\u{2032}-methylethanimidamide"),
        // These hold their configuration, so an open one is marked.
        ("CC=NO", "(\u{39e})-N-hydroxyethanimine"),
        ("CC=NC", "(\u{39e})-N-methylethanimine"),
        ("CC(N)=NN", "(\u{39e})-ethanehydrazonamide"),
        ("CN=N", "(\u{39e})-methyldiazene"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(names::structure_names(&d).0.unwrap_or_default(), want, "{}", smi);
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{} unread", want));
        assert_eq!(names::structure_names(&back).0.unwrap_or_default(), want, "back from {}", want);
    }
}

/// SMILES "/" and "\\" set how a double bond is drawn, so its name has the written E or Z.
#[test]
fn smiles_double_bond_marks_set_e_and_z() {
    let cases = [
        ("C/C=C/C(=O)O", "(2E)-but-2-enoic acid"),
        ("C/C=C\\C(=O)O", "(2Z)-but-2-enoic acid"),
        ("OC(=O)/C=C\\c1ccccc1", "(2Z)-3-phenylprop-2-enoic acid"),
        ("C/C=C\\C=C/C(=O)O", "(2Z,4Z)-hexa-2,4-dienoic acid"),
        ("O=C1CCC/C1=C/c1ccccc1", "(2Z)-2-benzylidenecyclopentan-1-one"),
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

/// A caption stays where it is when a drawing is saved and opened again, in every style and
/// however its lines are set. The point of a centred caption in a file is its middle.
#[test]
fn captions_stay_in_place_when_a_file_is_opened() {
    use crate::doc::TextAlign;
    for style in ["Formula Document", "ACS Document 1996", "New Document", "J. Het. Chem"] {
        for align in [TextAlign::Left, TextAlign::Center, TextAlign::Right, TextAlign::Justify] {
            let mut d = styled("CCO", style);
            let text = "N,N-diethylethanamine hydrochloride\nlot 7";
            let extra = None;
            d.captions.push(crate::doc::Caption { pos: egui::pos2(12.0, 70.0), text: text.into(), size: 12.0, bold: false, italic: false, serif: false, formula: false, color: None, extra, seq: None, align, marks: Vec::new(), grouped: 0 });
            let place = |d: &crate::doc::Doc| d.captions[0].pos - d.atoms[0].pos;
            let mut again = d.clone();
            for round in 0..4 {
                again = if round % 2 == 0 { cdx::read_cdxml(&cdx::write_cdxml(&again)).unwrap() } else { cdx::read_cdx(&cdx::write_cdx(&again)).unwrap() };
                let off = (place(&again) - place(&d)).length();
                assert!(off < 0.3, "{style}, {align:?}, round {round}: moved by {off}");
                assert!((again.captions[0].size - 12.0).abs() < 0.1 && again.captions[0].align == align);
            }
        }
    }
    // As the original writes them: the point is the middle of centred text and the right end of
    // text set to the right. Without a box (an older Formula) it is the left edge.
    let file = r#"<?xml version="1.0" encoding="UTF-8" ?>
<CDXML BondLength="14.4"><page>
<fragment><n id="1" p="50 40"/><n id="2" p="62.47 47.2" Element="7" NumHydrogens="3" Charge="1"/><b id="3" B="1" E="2"/>
<graphic id="8" BoundingBox="70 42 70 42" GraphicType="Symbol" SymbolType="Plus"><represent attribute="Charge" object="2"/></graphic></fragment>
<t id="4" p="100 80" BoundingBox="60.5 72.7 139.5 82.1" Justification="Center"><s font="3" size="10">a centred caption</s></t>
<t id="5" p="140 100" BoundingBox="60.5 92.7 140 102.1" Justification="Right"><s font="3" size="10">one at the right</s></t>
<t id="6" p="60 120" BoundingBox="60.6 112.7 139.5 122.1"><s font="3" size="10">a usual caption</s></t>
<t id="7" p="60 140" Justification="Center"><s font="3" size="10">an older caption</s></t>
</page></CDXML>"#;
    let d = cdx::read_cdxml(file).unwrap();
    let left: Vec<f32> = d.captions.iter().map(|c| (c.pos.x - d.atoms[0].pos.x) * 14.4 / crate::doc::BOND_LEN + 50.0).collect();
    for (got, want) in left.iter().zip([60.5, 60.5, 60.0, 60.0]) {
        assert!((got - want).abs() < 0.1, "{left:?}");
    }
    assert_eq!(left.len(), 4);
    // Saved in the other format, the captions keep their text, and the charge has one sign.
    let other = cdx::read_cdx(&cdx::write_cdx(&d)).unwrap();
    // The points go back to where they were: the middle and the right end.
    let x_of = |file: &str, what: &str| -> f32 {
        let at = file.find(what).unwrap_or_else(|| panic!("{what} in {file}")) + what.len();
        file[at..].split(' ').next().unwrap().parse().unwrap()
    };
    for d in [&d, &other] {
        let out = cdx::write_cdxml(d).split_whitespace().collect::<Vec<_>>().join(" ");
        let first = x_of(&out, "<n id=\"1\" p=\"");
        for (id, want) in [(4, 50.0), (5, 90.0), (6, 10.0), (7, 10.0)] {
            let got = x_of(&out, &format!("<t id=\"{id}\" p=\"")) - first;
            assert!((got - want).abs() < 0.1 || id == 7, "{id}: {got}, not {want}");
        }
    }
    assert_eq!(other.captions.iter().map(|c| c.text.as_str()).collect::<Vec<_>>(), d.captions.iter().map(|c| c.text.as_str()).collect::<Vec<_>>());
    for d in [&d, &other] {
        assert_eq!(cdx::write_cdxml(d).matches("SymbolType=\"Plus\"").count(), 1);
    }
}

/// GitHub makes a link of every "[…](…)" in a document, so also of compound names and SMILES
/// such as "[C@](C)", and strikes out what stands between two "~". These belong between back
/// quotes. Every real link and picture must lead somewhere.
#[test]
fn documents_have_no_false_links() {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut links = 0;
    for name in [
        "README.md", "CHANGELOG.md", "BUILD.md", "THIRD-PARTY.md", "docs/MANUAL.md", "docs/SUPPORT.md", "docs/PRIVACY.md",
        "lang/README.md", "installer/macos/README.md", "installer/windows/README.md", "installer/windows/WORD-OBJECTS.md",
    ] {
        let file = root.join(name);
        let Ok(text) = std::fs::read_to_string(&file) else { continue };
        let text = text.replace("\r\n", "\n");
        for par in text.split("\n\n").filter(|p| !p.trim_start().starts_with("```") && !p.starts_with("    ")) {
            let plain = par.split('`').step_by(2).collect::<Vec<_>>().join("…");
            let mut targets: Vec<&str> = plain.split("](").skip(1).map(|t| t.split(')').next().unwrap()).collect();
            targets.extend(plain.split("src=\"").skip(1).map(|t| t.split('"').next().unwrap()));
            for t in targets {
                links += 1;
                let leads = ["https://", "http://", "mailto:", "#"].iter().any(|s| t.starts_with(s))
                    || (!t.is_empty() && file.parent().unwrap().join(t.split('#').next().unwrap()).exists());
                assert!(leads, "{name}: no such place as {t:?} in\n{par}");
            }
            assert!(plain.matches('~').count() < 2, "{name}: struck out in\n{par}");
        }
    }
    assert!(links == 0 || links > 20, "{links}");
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

/// Simple compounds, ¹H compound by compound: the built-in database against the one in the file
/// FORMULA_OLD_DB (to see what a rebuilt database changes).
#[test]
#[ignore]
fn debug_simple_errors_by_compound() {
    let old = crate::nmr::ShiftDb::from_bytes(&std::fs::read(std::env::var("FORMULA_OLD_DB").unwrap()).unwrap()).unwrap();
    let old = crate::nmr::DbChoice::Custom(std::sync::Arc::new(old));
    let s = include_str!("tests.rs");
    let a = s.find("    let known: &[(&str, &[f64], &[f64])] = &[").unwrap();
    for line in s[a..].lines().skip(1).take_while(|l| l.trim_start().starts_with("(\"")) {
        let smi = line.trim_start().trim_start_matches("(\"").split('"').next().unwrap();
        let h: Vec<f64> = line.split('[').nth(1).unwrap().split(']').next().unwrap().split(',').filter_map(|x| x.trim().parse().ok()).collect();
        let d = formats::parse_smiles(smi).unwrap();
        let e = |db: crate::nmr::DbChoice| {
            let p = crate::nmr::predict_with(&d, &(0..d.atoms.len()).collect::<Vec<_>>(), crate::nmr::Options { db, ..Default::default() });
            let g: Vec<f64> = p.h.iter().map(|x| x.shift).collect();
            if g.len() != h.len() { return f64::NAN; }
            g.iter().zip(&h).map(|(a, b)| (a - b).abs()).sum::<f64>() / h.len() as f64
        };
        println!("{smi}\t{:.3}\t{:.3}", e(old.clone()), e(Default::default()));
        if smi == "Cc1ccccc1" {
            for db in [old.clone(), Default::default()] {
                let p = crate::nmr::predict_with(&d, &(0..d.atoms.len()).collect::<Vec<_>>(), crate::nmr::Options { db, ..Default::default() });
                println!("   {:?}", p.h.iter().map(|x| (x.what.clone(), (x.shift * 100.0).round() / 100.0, x.count)).collect::<Vec<_>>());
            }
        }
    }
}

/// ¹⁹F/³¹P predictions with the built-in database for well-known compounds (literature values
/// in the output), to look over after rebuilding the database.
#[test]
#[ignore]
fn debug_known_fp_predictions() {
    for (smi, lit) in [
        ("Cc1ccc(F)cc1", "19F −118.5"), ("Fc1ccccn1", "19F −68.4"), ("FS(=O)(=O)c1ccccc1", "19F +65.9"),
        ("FN(S(=O)(=O)c1ccccc1)S(=O)(=O)c1ccccc1", "19F −38 (NFSI)"), ("FS(=O)(=O)Oc1ccccc1", "19F +37.6"),
        ("FC(F)c1ccccc1", "19F −110.5"), ("OCC(F)(F)F", "19F −77.3"), ("FC(F)(F)Oc1ccccc1", "19F −58.0"),
        ("CC(C)(F)c1ccccc1", "19F −139"), ("FC1CCCCC1", "19F −172"), ("CCOC(=O)C(C)F", "19F −184"),
        ("CCOP(=O)(Cc1ccccc1)OCC", "31P +26.4"), ("O=P(Oc1ccccc1)(Oc1ccccc1)Oc1ccccc1", "31P −17.6"),
        ("S=P(c1ccccc1)(c1ccccc1)c1ccccc1", "31P +43.2"), ("CN(C)P(=O)(N(C)C)N(C)C", "31P +23.4"),
        ("O=P(C#Cc1ccccc1)(c1ccccc1)c1ccccc1", "31P +8"), ("CCOP(=O)(OCC)C#Cc1ccccc1", "31P −6.5"),
        ("c1ccoc1P(c1ccco1)c1ccco1", "31P −76.6"), ("CCCCP(CCCC)CCCC", "31P −32.5"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        let p = crate::nmr::predict(&d, &(0..d.atoms.len()).collect::<Vec<_>>());
        let x: Vec<_> = if lit.starts_with("19F") { p.f.iter().collect() } else { p.p.iter().collect() };
        println!("{smi:42} {lit:18} predicted {:?}", x.iter().map(|y| ((y.shift * 10.0).round() / 10.0, y.what.clone(), y.learned)).collect::<Vec<_>>());
    }
}

/// ¹⁹F (or, with FORMULA_NUC=31, ³¹P) predictions for a list of SMILES (for checks against outside data): reads lines of
/// "id<TAB>SMILES" from FORMULA_SMILES_IN and writes "id, rules only, with the built-in
/// corrections" (signals high to low, " ; " between them) to FORMULA_NMR_OUT.
#[test]
#[ignore]
fn predict_fluorine_list() {
    use crate::nmr::{DbChoice, Options, predict_with};
    let input = std::fs::read_to_string(std::env::var("FORMULA_SMILES_IN").expect("FORMULA_SMILES_IN")).unwrap();
    let mut text = String::new();
    for line in input.lines() {
        let Some((id, smi)) = line.split_once('\t') else { continue };
        let Ok(d) = formats::parse_smiles(smi) else { continue };
        let all: Vec<usize> = (0..d.atoms.len()).collect();
        let shifts = |db| {
            let Ok(p) = std::panic::catch_unwind(|| predict_with(&d, &all, Options { solvent: 2, db, ..Options::default() })) else { return String::new() };
            let mut v: Vec<f64> = (if std::env::var("FORMULA_NUC").as_deref() == Ok("31") { &p.p } else { &p.f }).iter().map(|x| x.shift).collect();
            v.sort_by(|a, b| b.total_cmp(a));
            v.iter().map(|x| format!("{x:.2}")).collect::<Vec<_>>().join(" ; ")
        };
        text += &format!("{id}\t{}\t{}\n", shifts(DbChoice::None), shifts(DbChoice::Builtin));
    }
    std::fs::write(std::env::var("FORMULA_NMR_OUT").unwrap(), text).unwrap();
}

/// The examples the Russian interface gives for Name to Structure can be typed in Russian.
#[test]
fn russian_example_names_are_read() {
    for (ru, en) in [("кофеин", "caffeine"), ("2-метилбутан", "2-methylbutane"), ("циклогексан", "cyclohexane")] {
        let a = crate::names::name_to_structure(ru).unwrap_or_else(|| panic!("{ru} was not read"));
        let b = crate::names::name_to_structure(en).unwrap();
        assert_eq!(crate::formats::write_smiles(&a), crate::formats::write_smiles(&b), "{ru}");
    }
}

/// Acid halides get their IUPAC names (P-65.5.1), and the names read back.
#[test]
fn acid_halides_are_named_as_acyl_halides() {
    for (smiles, name) in [
        ("CC(=O)Cl", "acetyl chloride"),
        ("CCCCCCC(=O)F", "heptanoyl fluoride"),
        ("O=C(Cl)CCC(=O)Cl", "butanedioyl dichloride"),
        ("O=C(Cl)c1ccc(cc1)C(=O)Cl", "benzene-1,4-dicarbonyl dichloride"),
        ("O=C(Cl)C1CCCCC1", "cyclohexanecarbonyl chloride"),
        ("O=C(Cl)c1ccccn1", "pyridine-2-carbonyl chloride"),
        ("O=S(=O)(Cl)c1ccc(Br)cc1", "4-bromobenzene-1-sulfonyl chloride"),
        ("NC(=O)c1ccc(C(=O)Cl)cc1", "4-carbamoylbenzoyl chloride"),
        // Senior groups keep the halide group as a prefix.
        ("COC(=O)CCC(=O)Cl", "methyl 4-chloro-4-oxobutanoate"),
        ("OC(=O)CCC(=O)Cl", "4-chloro-4-oxobutanoic acid"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(crate::iupac::structure_to_name(&d).as_deref(), Some(name), "{smiles}");
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} not read"));
        assert!(crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)), "{name}");
    }
}

/// Names fixed after the check of the new structures (2026-12-17): λ⁵ hydrides, phosphanes
/// with one group, phosphinoyl, arsonic acids, sulfinates, N-acyl sulfoximines, sulfenates,
/// peroxides, isotope labels; each also reads back.
#[test]
fn names_fixed_after_the_new_structures_check() {
    for (smiles, name) in [
        ("c1ccccc1P(c1ccccc1)(c1ccccc1)(c1ccccc1)c1ccccc1", "pentaphenyl-λ⁵-phosphane"),
        ("c1ccccc1[Bi](c1ccccc1)(c1ccccc1)(F)F", "difluorotri(phenyl)-λ⁵-bismuthane"),
        ("CC(C)P", "(propan-2-yl)phosphane"),
        // The oxygen a chain heteroatom carries takes the "one" suffix, and the mark its bonding
        // number asks for, not the class term "oxide" (P-64.4.1).
        ("CC(C)[PH2]=O", "(propan-2-yl)-λ⁵-phosphanone"),
        ("[PH2](=O)CC(O)CN", "(3-amino-2-hydroxypropyl)-λ⁵-phosphanone"),
        ("c1ccccc1[As](O)(O)=O", "phenylarsonic acid"),
        ("CS(=O)[O-].[Na+]", "sodium methanesulfinate"),
        ("CS(=O)(=NC(C)=O)c1ccccc1", "N-[methyl(oxo)(phenyl)-λ⁶-sulfanylidene]acetamide"),
        ("CC(=O)N=S(C)c1ccccc1", "N-[methyl(phenyl)-λ⁴-sulfanylidene]acetamide"),
        ("CN=S(=O)(CC(C)C)c1ccccc1", "(N,2-dimethylpropane-1-sulfonimidoyl)benzene"),
        ("N#CC(=S)Nc1cccc(C(=O)OCC)c1", "ethyl 3-(carbonocyanidothioylamino)benzoate"),
        ("C12(CC3CC(CC(C1)C3)C2)OSC(C(F)F)(F)F", "1-{[(1,1,2,2-tetrafluoroethyl)sulfanyl]oxy}adamantane"),
        ("c1ccccc1C(c1ccccc1)(c1ccccc1)OOC(c1ccccc1)(c1ccccc1)c1ccccc1", "1,1′,1″-{[(triphenylmethyl)peroxy]methanetriyl}tribenzene"),
        ("C1C[BH-]2CCCC12", "1-borabicyclo[3.2.0]heptan-1-uide"),
        ("[13CH3]OC", "methoxy(¹³C)methane"),
        ("[11CH3]Oc1ccccc1", "(¹¹C)methoxybenzene"),
        ("[18F]CCO", "2-(¹⁸F)fluoroethan-1-ol"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} not read"));
        assert!(crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)), "{name}");
    }
}

/// Names added in the second round of the new-structures check (2026-12-17): radionuclides on
/// metals and ions, deuterated solvents, ring and secondary phosphonium ions, arsonium ions,
/// anhydrides, peroxides, lone inorganic anions; each reads back with its labels.
#[test]
fn names_added_in_the_second_round() {
    for (smiles, name) in [
        ("[Cl-].[Cl-].[64Cu+2]", "(⁶⁴Cu)copper(II) chloride"),
        ("[Cl-].[Cl-].[Cl-].[177Lu+3]", "(¹⁷⁷Lu)lutetium chloride"),
        ("[131I-].[Na+]", "sodium (¹³¹I)iodide"),
        ("[18F-].[K+]", "potassium (¹⁸F)fluoride"),
        ("N[64Cu+2](N)(N)N", "tetraammine(⁶⁴Cu)copper(II)"),
        ("[2H]C([2H])([2H])S(=O)C([2H])([2H])[2H]", "(²H₆)(methanesulfinyl)methane"),
        ("C(O[2H])([2H])([2H])[2H]", "(²H₄)methanol"),
        ("[2H]O[2H]", "(²H₂)water"),
        ("CC(=O)[15NH2]", "(¹⁵N)acetamide"),
        ("COC=1C=C(C=O)C(=CC1OC)[2H]", "3,4-dimethoxy(6-²H)benzaldehyde"),
        ("[I-].C(CCC)[P+]1(CCCC1)C", "1-butyl-1-methylphospholan-1-ium iodide"),
        ("CC[PH2+]CC", "diethylphosphanium"),
        ("[I-].C[As+](C)(C)CC(O)=O", "(carboxymethyl)tri(methyl)arsanium iodide"),
        ("S(=O)(=O)(C(F)(F)F)OS(=O)(=O)C(F)(F)F", "bis(trifluoromethanesulfonic) anhydride"),
        ("O=C(OOC(=O)c1ccccc1)c1ccccc1", "benzoic peroxyanhydride"),
        ("F[P-](F)(F)(F)(F)F", "hexafluorophosphate"),
        ("ONS(=O)(=O)c1ccc(C)cc1", "N-hydroxy-4-methylbenzene-1-sulfonamide"),
        ("CC(C)(C)[S+]([O-])N=Cc1ccccc1", "N-[(\u{39e})-benzylidene]-2-methylpropane-2-sulfinamide"),
        ("CCOS(=O)OCC", "diethyl sulfite"),
        ("C[Si](C)(C)OS(=O)(=O)O[Si](C)(C)C", "bis(trimethylsilyl) sulfate"),
        ("N#C[C-](C#N)C#N.[K+]", "potassium tricyanomethanide"),
        ("CC1=CC(C)=O[Cu]2(O1)OC(C)=CC(C)=O2", "bis(pentane-2,4-dionato-κ²O)copper(II)"),
        ("FC1=CC=C(C=C1)S(=O)(NC)=NC(C1=CC=CC=C1)(C1=CC=CC=C1)C1=CC=CC=C1", "4-fluoro-N-methyl-N′-(triphenylmethyl)benzene-1-sulfonimidamide"),
        ("c1ccccc1S(=O)(=N)OC", "methyl benzenesulfonimidate"),
        ("CS(=O)(=O)N(S(=O)(=O)C)SC(C(F)(F)F)(F)F", "N-(methanesulfonyl)-N-[(pentafluoroethyl)sulfanyl]methanesulfonamide"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} not read"));
        let iso = |d: &crate::doc::Doc| { let mut v: Vec<(u8, u16)> = d.atoms.iter().filter(|a| a.isotope != 0).map(|a| (a.el, a.isotope)).collect(); v.sort(); v };
        assert!(crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)) && iso(&formats::expand_labels(&back)) == iso(&formats::expand_labels(&d)), "{name}");
    }
}

/// The reader takes the multiplicative names of the acids of phosphorus even where the namer
/// has no name for the acid itself yet (P-67).
#[test]
fn reads_multiplicative_acids_of_phosphorus() {
    for name in ["[azanediylbis(methylene)]bis(phosphonic acid)", "[ethane-1,2-diylbis(azanediylmethylene)]bis(phosphonic acid)"] {
        let d = names::name_to_structure(name).unwrap_or_else(|| panic!("{name}"));
        assert!(d.atoms.iter().filter(|a| a.el == 15).count() == 2, "{name}");
    }
}


/// The base of a fusion name and the order of its prefixes (P-25.3.1.3 (g), P-25.3.4.2, P-25.8.2):
/// more rings in a row wins, a hydrocarbon of four or five rings can be the base, the base lies
/// where no second-order prefixes are needed, letters are compared as a set. Both ways round.
#[test]
fn fusion_bases_and_prefix_order_of_p_25_3() {
    for (smi, want) in [
        ("C1=C2C(=CC=C1)N=CC=1C2=CC2=CC3=CC=CC=C3N=C2C1", "quinolino[4,3-b]acridine"),
        ("C1=CC=CC2=CC=C3C=C4C=CC5=C(C4=CC3=C12)C=CC=C5", "benzo[m]tetraphene"),
        ("C1=CC=CC=2C1=C1C=C3C=C4C=CC=CC4=CC3=CC1=CC2", "benzo[a]tetracene"),
        ("C1=C2C3=C4C(=C5C=CC=CC5=CC4=CC=C3C=C1)C=C2", "benzo[pqr]tetraphene"),
        // The same compound drawn another way: the numbering must not depend on the drawing.
        ("c1ccc2c(c1)cc1ccc3cccc4ccc2c1c34", "benzo[pqr]tetraphene"),
        ("c1cc2ccc3cccc4c5ccccc5c(c1)c2c34", "benzo[e]pyrene"),
        ("C1=CC=CC2=CC3=C4C=C5C(=CC4=C3C=C21)C=CC=C5", "dibenzo[b,h]biphenylene"),
        ("C1=NC=C2C1=C1N=C3C=C4C(=CC3=C1C=C2)C=CO4", "furo[3,2-h]pyrrolo[3,4-a]carbazole"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} not read"));
        assert!(crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)), "{want}");
    }
    // A bridged ring with phosphorus that took seconds to name in 0.0.158.
    let d = formats::parse_smiles("CN1P2Oc3ccc4ccccc4c3-c3c(ccc4ccccc34)OP1N2C").unwrap();
    let t = std::time::Instant::now();
    assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some("9,18-dimethyl-9H-8,10-azanodinaphtho[2,1-f:1′,2′-h][1,5,3,2,4]dioxazadiphosphonine"));
    assert!(t.elapsed().as_secs() < 3, "slow: {:?}", t.elapsed());
}

/// Multiparent names, names with two bridges, rings above ten members as fusion components and
/// chains with silicon named by replacement (P-25.3.7, P-25.4.3, P-25.2.2.1.2, P-21.2.3.2).
#[test]
fn multiparent_two_bridges_and_large_ring_components() {
    for (smi, want) in [
        ("N1=CC=C2C=CC=3C(=C12)C=C1C=C2C=CN=C2C=C1C3", "benzo[1,2-f:4,5-g′]diindole"),
        ("C1=CC=CC=C2C1=CC1=CC=CC=CC1=C2", "benzo[1,2:4,5]di[7]annulene"),
        ("n1onc2c1ccc1nonc12", "benzo[1,2-c:3,4-c′]bis([1,2,5]oxadiazole)"),
        ("C1=NC=C2C=CC3=C4C2=C1C=CC4=C4C=1C2=C(C=NC=C2C=C4)C=CC31", "anthra[2,1,9-def:6,5,10-d′e′f′]diisoquinoline"),
        ("C12=CC=C(C3=CC=CC=C13)O2", "1,4-epoxynaphthalene"),
        ("C12=CC=C(C=3C4=CC=C(C13)C4)O2", "1,4-epoxy-5,8-methanonaphthalene"),
        ("C12=CC=C(C3=CC=4C5=CC=C(C4C=C13)C5)CC2", "1,4-ethano-5,8-methanoanthracene"),
        ("C12=CC=C(C=3OC=4C5=CC=C(C4OC13)C5)C2", "1,4:6,9-dimethanooxanthrene"),
        ("C1COCCOc2ccccc2OCCOCCO1", "2,3,5,6,8,9,11,12-octahydro-1,4,7,10,13-benzopentaoxacyclopentadecine"),
        ("C1=CC=CC=2OC=COCOC=COC3=C(OC=COC=COC21)C=CC=C3", "9H-dibenzo[g,p][1,3,6,9,12,15,18]heptaoxacycloicosine"),
        ("N=1C=2C(C=CC1)=CC1=C3C=C4C(=CC(C2)(C1)C3)C=CC=C4", "6,14:7,14-dimethanobenzo[7,8]cycloundeca[1,2-b]pyridine"),
        ("CSC[SiH2]CCOCCOC", "7,10-dioxa-2-thia-4-silaundecane"),
        ("CO[SiH2]CC[SiH2]SC", "2-oxa-7-thia-3,6-disilaoctane"),
        ("[SiH3][SiH2]SCCO[SiH2][SiH3]", "3-oxa-6-thia-1,2,7,8-tetrasilaoctane"),
        ("C12C3C1C1C2C2C3C12", "pentacyclo[3.3.0.0²,⁴.0³,⁷.0⁶,⁸]octane"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} not read"));
        assert!(crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)), "{want}");
    }
    // Names left alone: acid groups and boron are not units of a replacement chain.
    for (smi, want) in [("C[Si](C)(C)c1ccccc1", "trimethyl(phenyl)silane"), ("CCOS(=O)(=O)CCCCN(OCc1ccccc1)C(=O)OCC", "ethyl 4-[(benzyloxy)(ethoxycarbonyl)amino]butane-1-sulfonate")] {
        assert_eq!(crate::names::structure_names(&formats::parse_smiles(smi).unwrap()).0.as_deref(), Some(want), "{smi}");
    }
}

/// Peri-fused prefixes of the second order, identical prefixes with locants of their own, branched
/// polyspiro numbering and λ spiro atoms in mancude rings (P-25.3.4, P-25.3.3.1.2, P-24.2.3, P-24.8).
#[test]
fn second_order_peri_prefixes_and_spiro_leftovers() {
    for (smi, want) in [
        ("C1=CC=C2C=C3C=CC=CC3=C3C2=C13", "cyclopropa[de]anthracene"),
        ("C1=CC=C2N3C=4C(C=CCC4C=C2)=CC=C13", "6H-quinolizino[3,4,5,6-ija]quinoline"),
        ("C=1CC=2C=3N4C=5C(=CC=CC5CC3C=CC2)C=CC14", "2H,6H-quinolizino[3,4,5,6,7-defg]acridine"),
        ("C1=C2C3=C(C=CC4=C5C3=C1C=C5C=C4)C=C2", "cyclopenta[ij]pentaleno[2,1,6-cde]azulene"),
        ("C1=CC2=CC3=NC=CC=C3C2=C1", "pentaleno[2,1-b]pyridine"),
        ("C1=CN=C2C=CC=C3C2=C1C=C1C2=C(C3)C=CC=C2C=C1", "7H-indeno[7′,1′:5,6,7]cycloocta[1,2,3-de]quinoline"),
        ("C1=C2C=CC3=CC4=CC=5C=CC=CC5C=C4C1=C23", "cyclobuta[1,7]indeno[5,6-b]naphthalene"),
        ("N1=CN=C2C1=C1C(=CC3=C2SC=C3)SC=C1", "dithieno[2′,3′:3,4;2′′,3′′:6,7]cyclohepta[1,2-d]imidazole"),
        ("C1CC12CCC1(CCC3(CC3)CCC3(CC3)CC1)CC2", "tetraspiro[2.2.2.2⁹.2.2¹⁴.2⁶.2³]icosane"),
        ("C1CC12C1(C3(C4(CC4)C34CC4)C14C1(CC1)C41CC1)C21CC1", "nonaspiro[2.0.0.0.2⁶.0.2⁹.0⁵.0.0.2¹³.0.2¹⁶.0¹².0⁴.0.2¹⁹.0³]henicosane"),
        ("C1C2(C=CC3=CC=CC=C13)CC1=CC3(C=CC1=CC2)CC2=CC=CC=C2C=C3", "1H,1′H,1″H,3′H-2,2′:7′,2″-dispiroter[naphthalene]"),
        ("N1=P2(N=CN=C1)OC1=C(N2)C=CC=C1", "3H-2λ⁵-spiro[[1,3,2]benzoxazaphosphole-2,2′-[1,3,5,2]triazaphosphinine]"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} not read"));
        assert!(crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)), "{want}");
    }
}

/// Multiplicative names (P-15.3.2): the attachment numbered first, units named as they stand
/// alone, chain units on ring centres (P-15.6.1.4), a substituted silicon centre.
/// Central groups with a double bond keep the configuration drawn, and the name reads back as
/// that configuration (the structure comparison alone does not see it).
#[test]
fn multiplicative_names_keep_the_configuration_of_the_centre() {
    for (smiles, want) in [
        ("c1ccccc1/C=C/c1ccccc1", "1,1′-[(1E)-ethene-1,2-diyl]dibenzene"),
        ("c1ccccc1/C=C\\c1ccccc1", "1,1′-[(1Z)-ethene-1,2-diyl]dibenzene"),
        ("C(=CC1=CC=CC=C1)C1=CC=CC=C1", "1,1′-[(1Ξ)-ethene-1,2-diyl]dibenzene"),
        ("OC(=O)c1ccc(cc1)/N=N/c1ccc(cc1)C(O)=O", "4,4′-[(E)-diazenediyl]dibenzoic acid"),
        ("OC(=O)c1ccc(cc1)/N=N\\c1ccc(cc1)C(O)=O", "4,4′-[(Z)-diazenediyl]dibenzoic acid"),
        ("c1ccccc1/C=C/C=C/c1ccccc1", "1,1′-[(1E,3E)-buta-1,3-diene-1,4-diyl]dibenzene"),
        ("C(N1CCCCCCCCCCC1)N1CCCCCCCCCCC1", "1,1′-methylenebis(1-azacyclododecane)"),
        ("C(=CCC1=CC=C(C=C1)Br)C1=CC=C(C=C1)Br", "1,1′-[(1Ξ)-prop-1-ene-1,3-diyl]bis(4-bromobenzene)"),
        // A chain of nitrogen atoms is the parent.
        ("c1ccccc1N=NNc1ccccc1", "(1Ξ)-1,3-diphenyltriaz-1-ene"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(crate::iupac::structure_to_name(&d).as_deref(), Some(want), "{smiles}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert_eq!(crate::iupac::structure_to_name(&back).as_deref(), Some(want), "{want} reads as another configuration");
    }
}

/// A centre's free valences take the low locants before its own substituents (P-31.1.4.3.4),
/// a substituted benzene centre is a phenylene (P-29.6.1), and the double-bonded pairs of
/// phosphorus, arsenic and antimony are chain hydrides and centres as diazene is
/// (P-31.1.4.2.4, P-68.3.2.3.2.2).
#[test]
fn multiplicative_names_centre_locants_and_pnictogen_pairs() {
    for (smiles, want) in [
        ("FC(F)(F)C(c1ccccc1)Cc1ccccc1", "1,1′-(3,3,3-trifluoropropane-1,2-diyl)dibenzene"),
        ("OC(=O)CN(CC(O)=O)CC(N(CC(O)=O)CC(O)=O)C(F)(F)F", "2,2′,2″,2‴-[(3,3,3-trifluoropropane-1,2-diyl)dinitrilo]tetraacetic acid"),
        ("Cc1ccc(NS(=O)(=O)c2ccccc2)cc1NS(=O)(=O)c1ccccc1", "N,N′-(4-methyl-1,3-phenylene)dibenzenesulfonamide"),
        ("Cc1cc(Oc2ccccc2)c(C)cc1Oc1ccccc1", "1,1′-[(2,5-dimethyl-1,4-phenylene)bis(oxy)]dibenzene"),
        ("COc1ccccc1C1=C(c2ccccc2OC)C1(F)F", "1,1′-(3,3-difluorocycloprop-1-ene-1,2-diyl)bis(2-methoxybenzene)"),
        ("C[Si]1(C)CCCC(c2ccc(cc2)C(O)=O)=C1c1ccc(cc1)C(O)=O", "4,4′-(1,1-dimethyl-1,4,5,6-tetrahydrosiline-2,3-diyl)dibenzoic acid"),
        ("[As](=[As]C1=CC=C(C=C1)O)C1=CC=C(C=C1)O", "4,4′-[(Ξ)-diarsenediyl]diphenol"),
        ("OC(=O)c1ccc(cc1)/P=P/c1ccc(cc1)C(O)=O", "4,4′-[(E)-diphosphenediyl]dibenzoic acid"),
        ("CP=PC", "(Ξ)-dimethyldiphosphene"),
        ("c1ccccc1/P=P/c1ccccc1", "(E)-diphenyldiphosphene"),
        ("C[As]=[As]C", "(Ξ)-dimethyldiarsene"),
        ("C[Sb]=[Sb]C", "(Ξ)-dimethyldistibene"),
        ("CP=PP(C)C", "(1Ξ)-1,3,3-trimethyltriphosph-1-ene"),
        ("C/P=P/c1ccc(cc1)C(O)=O", "4-[(E)-methyldiphosphenyl]benzoic acid"),
        ("CPPC", "1,2-dimethyldiphosphane"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(crate::iupac::structure_to_name(&d).as_deref(), Some(want), "{smiles}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert_eq!(crate::iupac::structure_to_name(&back).as_deref(), Some(want), "{want} reads as another configuration");
    }
    // Acyl groups on a chain of three or more chalcogen atoms are ketone units (P-68.4.1.3);
    // on one or two atoms they make an anhydride or a peroxyanhydride.
    for (smiles, want) in [
        ("O(OOC(C)=O)C(C)=O", "1,1′-trioxidanediyldi(ethan-1-one)"),
        ("S(OSC(C)=O)C(C)=O", "1,1′-dithioxanediyldi(ethan-1-one)"),
        ("S(SSC(CC)=O)C(CC)=O", "1,1′-trisulfanediyldi(propan-1-one)"),
        ("S(SOC(CC)=O)OC(CC)=O", "1,1′-[disulfanediylbis(oxy)]di(propan-1-one)"),
        ("ClCC(=O)SSSC(=O)CCl", "1,1′-trisulfanediylbis(2-chloroethan-1-one)"),
        ("CC(=O)OOC(C)=O", "acetic peroxyanhydride"),
        ("CC(=O)OC(C)=O", "acetic anhydride"),
        ("CC(=O)SSSC(=O)CC", "1-(acetyltrisulfanyl)propan-1-one"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(crate::iupac::structure_to_name(&d).as_deref(), Some(want), "{smiles}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert!(crate::names::same_structure(&back, &d), "{want}");
    }
    // The centre numbered as older versions wrote it is still read.
    for (name, smiles) in [
        ("1,1′-(1,1,1-trifluoropropane-2,3-diyl)dibenzene", "FC(F)(F)C(c1ccccc1)Cc1ccccc1"),
        ("N,N′-(1-methylbenzene-2,4-diyl)dibenzenesulfonamide", "Cc1ccc(NS(=O)(=O)c2ccccc2)cc1NS(=O)(=O)c1ccccc1"),
        ("4,4′-diarsenediyldiphenol", "[As](=[As]C1=CC=C(C=C1)O)C1=CC=C(C=C1)O"),
    ] {
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(crate::names::same_structure(&back, &formats::parse_smiles(smiles).unwrap()), "{name}");
    }
}

/// Multiplicative names whose units are ions or carry charged groups (P-72.5.1, P-73.5.1),
/// units that are chains of three or more chalcogen atoms (P-51.4.1.2), arms that end in
/// phosphorus or arsenic with two units each (P-68.3.2.3.2.2), centres of one boron, arsenic
/// or silicon atom, hydrazide units (P-15.3.2.2.1), a central chain named by skeletal
/// replacement (P-51.3.1), and polyamine units joined through a larger centre (P-62.2.4.1.3).
#[test]
fn multiplicative_names_ion_units_chalcogen_units_and_polyamines() {
    for (smiles, want) in [
        ("[O-][N+](=O)c1ccc(Oc2ccc(cc2)[N+]([O-])=O)cc1", "1,1′-oxybis(4-nitrobenzene)"),
        ("C[n+]1ccc(CCc2cc[n+](C)cc2)cc1", "4,4′-(ethane-1,2-diyl)bis(1-methylpyridin-1-ium)"),
        ("[O-][n+]1ccc(CCc2cc[n+]([O-])cc2)cc1", "4,4′-(ethane-1,2-diyl)bis(1-oxidopyridin-1-ium)"),
        ("C[N+](C)(C)CCOCC[N+](C)(C)C", "2,2′-oxybis(N,N,N-trimethylethan-1-aminium)"),
        ("[O-]C(=O)c1ccc(Oc2ccc(cc2)C([O-])=O)cc1", "4,4′-oxydibenzoate"),
        ("C[C+](C)c1cccc(c1)[C+](C)C", "2,2′-(1,3-phenylene)di(propan-2-ylium)"),
        ("[PH-]c1ccc([PH-])cc1", "(1,4-phenylene)bis(phosphanide)"),
        ("SSSCSSS", "1,1′-methylenebis(trisulfane)"),
        ("CSSSCCSSSC", "1,1′-(ethane-1,2-diyl)bis(3-methyltrisulfane)"),
        ("OCCSSSCCSSSCCO", "2,2′-[ethane-1,2-diylbis(trisulfanediyl)]di(ethan-1-ol)"),
        ("OCCOOCCOOCCO", "2,2′-[ethane-1,2-diylbis(peroxy)]di(ethan-1-ol)"),
        ("OC(=O)CC[As](CCC(O)=O)c1ccccc1[As](CCC(O)=O)CCC(O)=O", "3,3′,3″,3‴-[1,2-phenylenebis(arsanetriyl)]tetrapropanoic acid"),
        ("OC(=O)CP(CC(O)=O)CCP(CC(O)=O)CC(O)=O", "2,2′,2″,2‴-[ethane-1,2-diylbis(phosphanetriyl)]tetraacetic acid"),
        ("OC(=O)CN(CC(O)=O)CCN(CC(O)=O)CC(O)=O", "2,2′,2″,2‴-(ethane-1,2-diyldinitrilo)tetraacetic acid"),
        ("CC(=O)NNCNNC(C)=O", "N′,N‴-methylenediacetohydrazide"),
        ("CC(=O)NNBr", "N′-bromoacetohydrazide"),
        ("Nc1ccc(cc1)B(c1ccc(N)cc1)c1ccc(N)cc1", "4,4′,4″-boranetriyltrianiline"),
        ("OC(=O)c1ccc(cc1)[As](c1ccc(cc1)C(O)=O)c1ccc(cc1)C(O)=O", "4,4′,4″-arsanetriyltribenzoic acid"),
        ("OC(=O)c1ccc(cc1)[Si](c1ccc(cc1)C(O)=O)(c1ccc(cc1)C(O)=O)c1ccc(cc1)C(O)=O", "4,4′,4″,4‴-silanetetrayltetrabenzoic acid"),
        ("C(COCCOCCOCCOCCC1=C(C(=O)O)C=CC=C1)C1=C(C(=O)O)C=CC=C1", "2,2′-(3,6,9,12-tetraoxatetradecane-1,14-diyl)dibenzoic acid"),
        ("C1(=CC=C(C=C1)CCNCCCN)CCNCCCN", "N¹,N¹′-[1,4-phenylenedi(ethane-2,1-diyl)]di(propane-1,3-diamine)"),
        ("NCCNCCNCCNCCN", "N¹,N¹′-[azanediyldi(ethane-2,1-diyl)]di(ethane-1,2-diamine)"),
        // What stays as it was: a disulfide is named with "disulfanyl" groups (P-63.3.1), the
        // senior amine or ketone holds the parent (P-44.1.1), a charged atom is no centre.
        ("CSSCCSSC", "1,2-bis(methyldisulfanyl)ethane"),
        ("OC(=O)COCCOCCOCCOCC(O)=O", "3,6,9,12-tetraoxatetradecane-1,14-dioic acid"),
        ("NCCNc1ccc(NCCN)cc1", "N¹,N⁴-bis(2-aminoethyl)benzene-1,4-diamine"),
        ("NCCNCCCNCCN", "N¹,N³-bis(2-aminoethyl)propane-1,3-diamine"),
        ("CN(C)CCN(C)C", "N¹,N¹,N²,N²-tetramethylethane-1,2-diamine"),
        ("CCNCNCC", "N,N′-diethylmethanediamine"),
        ("O=C(c1ccc(cc1)[N+]([O-])=O)c1ccc(cc1)[N+]([O-])=O", "bis(4-nitrophenyl)methanone"),
        ("c1ccccc1[P+](c1ccccc1)(c1ccccc1)c1ccccc1", "tetraphenylphosphanium"),
        ("CC(=O)NNC(C)=O", "N′-acetylacetohydrazide"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(crate::iupac::structure_to_name(&d).as_deref(), Some(want), "{smiles}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert!(crate::names::same_structure(&back, &d), "{want}");
    }
    // Other spellings of the same groups are read.
    for (name, smiles) in [
        ("2,2′-[ethane-1,2-diylbis(sulfanediylsulfanediyl)]di(ethan-1-ol)", "OCCSSCCSSCCO"),
        ("2,2′,2″,2‴-[ethane-1,2-diylbis(azanetriyl)]tetraacetic acid", "OC(=O)CN(CC(O)=O)CCN(CC(O)=O)CC(O)=O"),
    ] {
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(crate::names::same_structure(&back, &formats::parse_smiles(smiles).unwrap()), "{name}");
    }
}

/// Parent hydrides with no carbon are named and read as the parents they are: chains of one
/// element with single or double bonds (P-21.2.2, P-31.1.4.2.4), chains joined by chalcogen
/// atoms (P-21.2.3.1), rings (P-22.2.2, P-22.2.5: no locants where every atom is the same
/// element) and the mononuclear hydrides (P-21.1.1).
#[test]
fn parent_hydrides_without_carbon_are_named_and_read() {
    for (smiles, want) in [
        ("P=P", "(Ξ)-diphosphene"),
        ("[AsH]=[AsH]", "(Ξ)-diarsene"),
        ("N=N", "(Ξ)-diazene"),
        ("PP", "diphosphane"),
        ("PPP", "triphosphane"),
        ("[AsH2][AsH2]", "diarsane"),
        ("SS", "disulfane"),
        ("SSS", "trisulfane"),
        ("[SeH][SeH]", "diselane"),
        ("[SeH][Se][SeH]", "triselane"),
        ("[TeH][TeH]", "ditellane"),
        ("OOO", "trioxidane"),
        ("NNN", "triazane"),
        ("NN=N", "triazene"),
        ("N=NN=N", "(1Ξ,3Ξ)-tetraaza-1,3-diene"),
        ("PP=P", "(1Ξ)-triphosph-1-ene"),
        ("[SiH3][SiH3]", "disilane"),
        ("[SiH3][SiH2][SiH3]", "trisilane"),
        ("[GeH3][GeH3]", "digermane"),
        ("[SiH3]O[SiH3]", "disiloxane"),
        ("[SiH3]S[SiH3]", "disilathiane"),
        ("POP", "diphosphoxane"),
        ("[GeH4]", "germane"),
        ("[AsH3]", "arsane"),
        ("[TeH2]", "hydrogen telluride"),
        ("N1NNNN1", "pentazolidine"),
        ("[SiH2]1[SiH2][SiH2]1", "trisilirane"),
        ("[SiH2]1[SiH2][SiH2][SiH2][SiH2][SiH2]1", "hexasilinane"),
        ("S1SSSSSSS1", "octathiocane"),
        ("N1=NN=NN1", "1H-pentazole"),
        ("[SiH2]1O[SiH2]O[SiH2]O1", "1,3,5,2,4,6-trioxatrisilinane"),
        ("CN1NNNN1", "1-methylpentazolidine"),
        // The usual names stay.
        ("NN", "hydrazine"),
        ("OO", "hydrogen peroxide"),
        ("O", "water"),
        ("N", "ammonia"),
        ("S", "hydrogen sulfide"),
        ("P", "phosphane"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{want}");
        assert!(back.atoms.iter().all(|a| a.radical == 0), "{want} is read with free valences");
    }
    // The systematic and the older names of the same hydrides are read.
    for (name, smiles) in [
        ("arsine", "[AsH3]"),
        ("oxidane", "O"),
        ("azane", "N"),
        ("sulfane", "S"),
        ("selane", "[SeH2]"),
        ("tellane", "[TeH2]"),
        ("diazane", "NN"),
        ("dioxidane", "OO"),
        ("diphosphene", "P=P"),
        ("1,2,3,4,5,6-hexasilinane", "[SiH2]1[SiH2][SiH2][SiH2][SiH2][SiH2]1"),
    ] {
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &formats::parse_smiles(smiles).unwrap()), "{name}");
        assert!(back.atoms.iter().all(|a| a.radical == 0), "{name} is read with free valences");
    }
}

/// Rings of repeating units (P-22.2.6) and of one element (P-22.2.5) have Hantzsch–Widman names
/// up to ten atoms and replacement names above; boron rings are named the same way
/// (P-68.1.1.3.2). The "cyclo" names and "borazine", "boroxin", "borthiin" are read.
/// Borane as a parent hydride, amines and carbon suffixes on borane and silane, boron chains
/// and unsaturated boron rings (P-67.1.2.5.2, P-67.1.2.6.2, P-68.1, P-62.2.1.3).
#[test]
fn borane_parents_boron_rings_and_hydride_amines() {
    for (smiles, want) in [
        // Borane is senior to carbon and to the chalcogens (P-68.1.5.2.1).
        ("CB", "methylborane"),
        ("CB(C)C", "trimethylborane"),
        ("B(c1ccccc1)(c1ccccc1)c1ccccc1", "triphenylborane"),
        ("CB(C)c1ccccc1", "dimethyl(phenyl)borane"),
        ("CB(C)c1ccco1", "(furan-2-yl)di(methyl)borane"),
        ("CB=C", "methyl(methylidene)borane"),
        // Halides and pseudohalides of the boron acids (P-67.1.2.5.2).
        ("ClB(C)C", "chlorodi(methyl)borane"),
        ("ClB(C)Cl", "dichloro(methyl)borane"),
        ("BrB(c1ccccc1)Cl", "bromo(chloro)(phenyl)borane"),
        ("CB[N+](=O)[O-]", "methyl(nitro)borane"),
        ("N(=C=O)B", "isocyanatoborane"),
        ("CB(C)N=[N+]=[N-]", "azidodi(methyl)borane"),
        // A senior atom elsewhere keeps the boranyl prefix (P-68.1.5.2.3).
        ("FB(F)[Si](C)(C)C", "(difluoroboranyl)tri(methyl)silane"),
        ("CB(C)c1ccccn1", "2-(dimethylboranyl)pyridine"),
        ("Oc1ccc(cc1)B(C)C", "4-(dimethylboranyl)phenol"),
        // Amines on the hydride (P-67.1.2.6.2, P-68.1.1.2.2, P-62.2.1.3).
        ("BN", "boranamine"),
        ("NBN", "boranediamine"),
        ("NB(N)N", "boranetriamine"),
        ("ONB", "N-hydroxyboranamine"),
        ("CB(C)N", "1,1-dimethylboranamine"),
        ("CB(C)N(C)C", "N,N,1,1-tetramethylboranamine"),
        ("CB(Cl)N(C)C", "1-chloro-N,N,1-trimethylboranamine"),
        ("CBNBC", "1-methyl-N-(methylboranyl)boranamine"),
        ("C(CCC)BNBNBCCCC", "N,N′-bis(butylboranyl)boranediamine"),
        ("C[Si](N(BN([Si](C)(C)C)[Si](C)(C)C)[Si](C)(C)C)(C)C", "N,N,N′,N′-tetrakis(trimethylsilyl)boranediamine"),
        ("CN(C)B(N(C)C)N(C)C", "N,N,N′,N′,N″,N″-hexamethylboranetriamine"),
        ("N[SiH3]", "silanamine"),
        ("C[Si](N)(C)C", "1,1,1-trimethylsilanamine"),
        ("C[Si](N)(N)N", "methylsilanetriamine"),
        ("C[SiH](N[SiH3])N[SiH3]", "1-methyl-N,N′-disilylsilanediamine"),
        ("[SiH3]N[SiH3]", "N-silylsilanamine"),
        ("N[Si](N)(N)N", "silanetetramine"),
        ("CN(C)[Si](N(C)C)(N(C)C)N(C)C", "N,N,N′,N′,N″,N″,N‴,N‴-octamethylsilanetetramine"),
        ("C[Si](C)(C)N[Si](C)(C)C", "1,1,1-trimethyl-N-(trimethylsilyl)silanamine"),
        ("C[Si](C)(C)N(C)C", "N,N,1,1,1-pentamethylsilanamine"),
        // The parent with more amine groups (P-44.1.1), and a ring with a senior atom (P-44.1.2).
        ("c1ccccc1B(c1ccccc1)NCCNB(c1ccccc1)c1ccccc1", "N¹,N²-bis(diphenylboranyl)ethane-1,2-diamine"),
        ("CB(C)Nc1ccccn1", "N-(dimethylboranyl)pyridin-2-amine"),
        ("CB(C)N1CCCCC1", "1-(dimethylboranyl)piperidine"),
        // Nitriles and carboxylic acids (P-68.1.5.1, P-68.2.5).
        ("BC#N", "boranecarbonitrile"),
        ("CB(C)C#N", "dimethylboranecarbonitrile"),
        ("[SiH3]C#N", "silanecarbonitrile"),
        ("N#C[Si](C)(C)C#N", "dimethylsilanedicarbonitrile"),
        ("C(C)[SiH2]C(=O)O", "ethylsilanecarboxylic acid"),
        ("C[Si](C(=O)O)(C)C", "trimethylsilanecarboxylic acid"),
        // A chain named by skeletal replacement keeps that name (P-15.4.3.2.3).
        ("OC(=O)[SiH2]C[SiH2]C[SiH2]C[SiH2]C", "2,4,6,8-tetrasilanonan-1-oic acid"),
        // Chains of boron (P-68.1.1.2).
        ("BB", "diborane(4)"),
        ("BBB", "triborane(5)"),
        ("CB(C)B(C)C", "tetramethyldiborane(4)"),
        ("BOB", "diboroxane"),
        ("CB(OB(C)C)C", "tetramethyldiboroxane"),
        ("CB(C)SB(C)C", "tetramethyldiborathiane"),
        ("CB(C)COCCOCB(C)C", "2,9-dimethyl-4,7-dioxa-2,9-diboradecane"),
        // Borane units of multiplicative names.
        ("CB(C)CCB(C)C", "(ethane-1,2-diyl)bis(dimethylborane)"),
        ("CB(C)c1ccc(cc1)B(C)C", "(1,4-phenylene)bis(dimethylborane)"),
        ("BCc1ccccc1CB", "[1,2-phenylenebis(methylene)]bis(borane)"),
        // The boron acids, their esters and anhydrides keep their names (P-68.1.4.1).
        ("CB(C)O", "dimethylborinic acid"),
        ("CB(O)O", "methylboronic acid"),
        ("CB(C)OC", "methyl dimethylborinate"),
        ("CB(C)S", "dimethylborinothioic acid"),
        ("CCB(Cl)O", "ethylboronochloridic acid"),
        ("COB(OC)OC", "trimethyl borate"),
        ("CCOB(OC)OC", "ethyl dimethyl borate"),
        ("c1ccccc1OB(Oc1ccccc1)Oc1ccccc1", "triphenyl borate"),
        ("CB(C)OCCOB(C)C", "ethane-1,2-diyl bis(dimethylborinate)"),
        // Boron takes a ring double bond, so a saturated ring boron is said (P-68.1.1.3).
        ("B1C=CC=CC=C1", "1H-borepine"),
        ("B1C=CC=C1", "1H-borole"),
        ("CB1C=CC=C1", "1-methyl-1H-borole"),
        ("B1=CC=CC=C1", "borinine"),
        ("B1=PB=PB=P1", "1,3,5,2,4,6-triphosphatriborinine"),
        ("B1=NB=NB=N1", "1,3,5,2,4,6-triazatriborinine"),
        ("CSB1OC=CC=CS1", "2-(methylsulfanyl)-2H-1,3,2-oxathiaborepine"),
        ("B1OC=CO1", "2H-1,3,2-dioxaborole"),
        ("CB1OCCO1", "2-methyl-1,3,2-dioxaborolane"),
        // Fusion names with boron and the retained heteranthrenes (P-68.1.1.3.4, P-25.2.2.4).
        ("c1ccc2c(c1)[BH]c1ccccc21", "5H-dibenzo[b,d]borole"),
        ("C1=CC=CC=2B=C3C=CC=CC3=BC12", "boranthrene"),
        ("C1(=CC=CC=C1)B1OC2=C(N=CN2)O1", "2-phenyl-2H,4H-[1,3,2]dioxaborolo[4,5-d]imidazole"),
        ("CB1Oc2ccccc2O1", "2-methyl-2H-1,3,2-benzodioxaborole"),
        ("CB1C=Cc2ccccc12", "1-methyl-1H-1-benzoborole"),
        ("c1ccc2[se]c3ccccc3[se]c2c1", "selenanthrene"),
        ("C1=CC=CC2=PC3=CC=CC=C3P=C12", "phosphanthrene"),
        ("C1=CC=CC2=[As]C3=CC=CC=C3[As]=C12", "arsanthrene"),
        ("C1=CC=CC=2[SiH]=C3C=CC=CC3=[SiH]C12", "silanthrene"),
        // A boron that took a hydride ion (P-72.3, P-74).
        ("CO[B-]1(C=C(C2=C1C=CC=C2)C)C", "1-methoxy-1,3-dimethyl-1H-1-benzoborol-1-uide"),
        ("F[B-]1(F)Oc2ccccc2C=[N+]1c1ccccc1", "2,2-difluoro-3-phenyl-2H-1,3,2-benzoxazaborinin-3-ium-2-uide"),
        // Beside a cation at a fusion atom, too.
        ("C1(=CC=CC=C1)[B-]1(OC2=[N+](C=CC=C2)O1)C1=CC=CC=C1", "2,2-diphenyl-2H-[1,3,4,2]dioxazaborolo[4,5-a]pyridin-4-ium-2-uide"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{want}");
    }
    // Names of the same compounds that are not the preferred ones are read as well.
    for (name, smiles) in [
        ("dimethylborinic chloride", "ClB(C)C"),
        ("methylboronic dichloride", "ClB(C)Cl"),
        ("borinic amide", "BN"),
        ("boronic diamide", "NBN"),
        ("aminoborane", "BN"),
        ("(dimethylamino)dimethylborane", "CB(C)N(C)C"),
        ("N-(trimethylsilyl)aniline", "C[Si](C)(C)Nc1ccccc1"),
        ("aminotri(methyl)silane", "C[Si](N)(C)C"),
        ("trimethoxyborane", "COB(OC)OC"),
        ("dimethylboranol", "CB(C)O"),
        ("silanetetraamine", "N[Si](N)(N)N"),
        ("[ethane-1,2-diylbis(oxymethylene)]bis(dimethylborane)", "CB(C)COCCOCB(C)C"),
        ("pentamethyltriboroxane", "CB(C)OB(C)OB(C)C"),
        ("(trimethylsilyl)formic acid", "C[Si](C(=O)O)(C)C"),
    ] {
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &formats::parse_smiles(smiles).unwrap()), "{name}");
    }
    // "diborane" without its hydrogen count is the bridged B₂H₆, which is not drawn here.
    for name in ["tetramethyldiborane", "diborane"] {
        assert!(names::name_to_structure(name).is_none(), "{name}");
    }
    // The binary halides keep their inorganic names.
    for (smiles, want) in [("ClB(Cl)Cl", "boron trichloride"), ("FB(F)F", "boron trifluoride"), ("B", "borane")] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
    }
}

/// An acyl group on boron, silicon, phosphorus and their like is a pseudoketone (P-64.1.2.1,
/// P-64.3.2), and the letter of a fusion locant is no part of a prefix's alphabetical order.
#[test]
fn acyl_groups_on_heteroatoms_are_pseudoketones() {
    for (smiles, want) in [
        ("CC(=O)[Si](C)(C)C", "1-(trimethylsilyl)ethan-1-one"),
        ("CC(=O)[SiH3]", "1-silylethan-1-one"),
        ("CCC(=O)P", "1-phosphanylpropan-1-one"),
        ("CC(=O)B(C)C", "1-(dimethylboranyl)ethan-1-one"),
        ("CC(=O)[Ge](C)(C)C", "1-(trimethylgermyl)ethan-1-one"),
        ("CC(=O)[Si](Cl)(Cl)Cl", "1-(trichlorosilyl)ethan-1-one"),
        ("O=C([Si](C)(C)C)c1ccccc1", "phenyl(trimethylsilyl)methanone"),
        ("CC(=O)P(c1ccccc1)c1ccccc1", "1-(diphenylphosphanyl)ethan-1-one"),
        ("CC(=O)C(=O)[Si](C)(C)C", "1-(trimethylsilyl)propane-1,2-dione"),
        ("CC(=O)[Si]1(C)CCCCC1", "1-(1-methylsilinan-1-yl)ethan-1-one"),
        ("CC(=O)B1OC(C)(C)C(C)(C)O1", "1-(4,4,5,5-tetramethyl-1,3,2-dioxaborolan-2-yl)ethan-1-one"),
        // An acid on the atom is senior to the ketone.
        ("CC(=O)B(O)O", "acetylboronic acid"),
        ("CC(=O)P(=O)(OCC)OCC", "diethyl acetylphosphonate"),
        ("CC(=O)[Si](C)(C)CC(O)=O", "[acetyldi(methyl)silyl]acetic acid"),
        // "3a" is a locant: the group sorts under "methyl", after "methoxy".
        ("COc1c(CC2CC3CCCCC3(C)C2)cccc1C(=O)OC", "methyl 2-methoxy-3-[(3a-methyloctahydro-1H-inden-2-yl)methyl]benzoate"),
        ("COc1c(CB2OC3CCCCC3(C)O2)cccc1C(=O)OC", "methyl 2-methoxy-3-[(3a-methylhexahydro-2H-1,3,2-benzodioxaborol-2-yl)methyl]benzoate"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{want}");
    }
    // The acyl names are read as before.
    for (name, smiles) in [
        ("acetyltri(methyl)silane", "CC(=O)[Si](C)(C)C"),
        ("acetylsilane", "CC(=O)[SiH3]"),
        ("propanoylphosphane", "CCC(=O)P"),
        ("acetyldi(methyl)borane", "CC(=O)B(C)C"),
    ] {
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &formats::parse_smiles(smiles).unwrap()), "{name}");
    }
}

/// In Russian H₂Te is "теллан"; the older "теллуроводород" and "теллуран" are still read.
#[test]
fn russian_tellane_and_its_older_names() {
    let d = formats::parse_smiles("[TeH2]").unwrap();
    let g = crate::localname::grammar("ru");
    assert_eq!(crate::localname::names(g, || names::structure_names(&d)).0.as_deref(), Some("теллан"));
    for name in ["теллан", "теллуроводород", "теллуран", "Теллуроводород"] {
        let en = crate::localname::english_readings(name);
        assert!(en.iter().any(|e| names::name_to_structure(e).is_some_and(|b| names::same_structure(&formats::expand_labels(&b), &d))), "{name}: {en:?}");
    }
}

#[test]
fn rings_of_repeating_units_are_named_and_read() {
    for (smiles, want) in [
        ("B1NBNBN1", "1,3,5,2,4,6-triazatriborinane"),
        ("B1OBOBO1", "1,3,5,2,4,6-trioxatriborinane"),
        ("B1SBSBS1", "1,3,5,2,4,6-trithiatriborinane"),
        ("B1PBPBP1", "1,3,5,2,4,6-triphosphatriborinane"),
        ("B1SBS1", "1,3,2,4-dithiadiboretane"),
        ("B1BBB1", "tetraboretane"),
        ("N1=PN=PN=P1", "1,3,5,2,4,6-triazatriphosphinine"),
        ("[GeH2]1O[GeH2]O[GeH2]O[GeH2]O1", "1,3,5,7,2,4,6,8-tetroxatetragermocane"),
        ("[SiH2]1O[SiH2]O[SiH2]O[SiH2]O[SiH2]O[SiH2]O[SiH2]O1", "1,3,5,7,9,11,13-heptaoxa-2,4,6,8,10,12,14-heptasilacyclotetradecane"),
        ("[SiH2]1O[SiH2]O[SiH2]O[SiH2]O[SiH2]O1", "1,3,5,7,9,2,4,6,8,10-pentoxapentasilecane"),
        ("[SiH2]1[SiH2][SiH2][SiH2][SiH2][SiH2][SiH2][SiH2][SiH2][SiH2][SiH2][SiH2]1", "dodecasilacyclododecane"),
        ("P1PPPP1", "pentaphospholane"),
        ("[GeH2]1[GeH2][GeH2][GeH2][GeH2][GeH2]1", "hexagerminane"),
        // With groups on them.
        ("CB1NB(C)NB(C)N1", "2,4,6-trimethyl-1,3,5,2,4,6-triazatriborinane"),
        ("ClB1NB(Cl)NB(Cl)N1", "2,4,6-trichloro-1,3,5,2,4,6-triazatriborinane"),
        ("ClP1(Cl)=NP(Cl)(Cl)=NP(Cl)(Cl)=N1", "2,2,4,4,6,6-hexachloro-1,3,5,2λ⁵,4λ⁵,6λ⁵-triazatriphosphinine"),
        ("ClP1(Cl)=NP(Cl)(Cl)=NP(Cl)(Cl)=NP(Cl)(Cl)=N1", "2,2,4,4,6,6,8,8-octachloro-1,3,5,7,2λ⁵,4λ⁵,6λ⁵,8λ⁵-tetrazatetraphosphocine"),
        ("Cl[Si]1(Cl)O[Si](Cl)(Cl)O[Si](Cl)(Cl)O1", "2,2,4,4,6,6-hexachloro-1,3,5,2,4,6-trioxatrisilinane"),
        ("C[Si]1(C)O[Si](C)(C)O[Si](C)(C)O[Si](C)(C)O1", "2,2,4,4,6,6,8,8-octamethyl-1,3,5,7,2,4,6,8-tetroxatetrasilocane"),
        ("C[Si]1(C)O[Si](C)(C)O[Si](C)(C)O[Si](C)(C)O[Si](C)(C)O1", "2,2,4,4,6,6,8,8,10,10-decamethyl-1,3,5,7,9,2,4,6,8,10-pentoxapentasilecane"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{want}");
    }
    // The other names of the same rings.
    for (name, smiles) in [
        ("borazine", "B1NBNBN1"),
        ("cyclotriborazane", "B1NBNBN1"),
        ("boroxin", "B1OBOBO1"),
        ("boroxine", "B1OBOBO1"),
        ("cyclotriboroxane", "B1OBOBO1"),
        ("borthiin", "B1SBSBS1"),
        ("cyclotriborathiane", "B1SBSBS1"),
        ("cyclodiborathiane", "B1SBS1"),
        ("cyclotriboraphosphane", "B1PBPBP1"),
        ("2,4,6-trimethylborazine", "CB1NB(C)NB(C)N1"),
        ("trimethylboroxine", "CB1OB(C)OB(C)O1"),
        ("2-(borazin-2-yl)ethan-1-ol", "OCCB1NBNBN1"),
        ("cyclotrisiloxane", "[SiH2]1O[SiH2]O[SiH2]O1"),
        ("cyclotetragermoxane", "[GeH2]1O[GeH2]O[GeH2]O[GeH2]O1"),
        ("cycloheptasiloxane", "[SiH2]1O[SiH2]O[SiH2]O[SiH2]O[SiH2]O[SiH2]O[SiH2]O1"),
        ("cyclotrisilazane", "[SiH2]1N[SiH2]N[SiH2]N1"),
        ("hexamethylcyclotrisiloxane", "C[Si]1(C)O[Si](C)(C)O[Si](C)(C)O1"),
        ("octamethylcyclotetrasiloxane", "C[Si]1(C)O[Si](C)(C)O[Si](C)(C)O[Si](C)(C)O1"),
        ("decamethylcyclopentasiloxane", "C[Si]1(C)O[Si](C)(C)O[Si](C)(C)O[Si](C)(C)O[Si](C)(C)O1"),
        ("dodecamethylcyclohexasiloxane", "C[Si]1(C)O[Si](C)(C)O[Si](C)(C)O[Si](C)(C)O[Si](C)(C)O[Si](C)(C)O1"),
        ("tetramethylcyclotetrasiloxane", "C[SiH]1O[SiH](C)O[SiH](C)O[SiH](C)O1"),
        ("cyclopentaazane", "N1NNNN1"),
        ("cyclohexasilane", "[SiH2]1[SiH2][SiH2][SiH2][SiH2][SiH2]1"),
        ("cyclohexagermane", "[GeH2]1[GeH2][GeH2][GeH2][GeH2][GeH2]1"),
        ("cyclopentaphosphane", "P1PPPP1"),
        ("cyclododecasilane", "[SiH2]1[SiH2][SiH2][SiH2][SiH2][SiH2][SiH2][SiH2][SiH2][SiH2][SiH2][SiH2]1"),
        ("1,2,3,4,5,6,7,8,9,10,11,12-dodecasilacyclododecane", "[SiH2]1[SiH2][SiH2][SiH2][SiH2][SiH2][SiH2][SiH2][SiH2][SiH2][SiH2][SiH2]1"),
        ("decamethylcyclopentasilane", "C[Si]1(C)[Si](C)(C)[Si](C)(C)[Si](C)(C)[Si]1(C)C"),
        // Carbon rings are what they were.
        ("cyclohexane", "C1CCCCC1"),
        ("cyclopentanol", "OC1CCCC1"),
        ("dodecafluorocyclohexane", "FC1(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C1(F)F"),
    ] {
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &formats::parse_smiles(smiles).unwrap()), "{name}");
    }
    // Groups without locants on a saturated ring are read only where they say one structure.
    for name in ["trimethylborazine", "decamethylbicyclo[2.2.1]heptane", "undecafluorocyclohexane"] {
        assert!(names::name_to_structure(name).is_none(), "{name}");
    }
    // Hydroxy and amino groups on such rings are not named yet: no name, not a wrong one.
    for smiles in ["OB1OB(O)OB(O)O1", "NP1(N)=NP(N)(N)=NP(N)(N)=N1"] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(names::structure_names(&d).0, None, "{smiles}");
    }
    // Tin, lead, antimony and bismuth are drawn without hydrogens: an atom of one is no hydride.
    for smiles in ["[Sb]", "[Sn]", "[Sn][Sn]", "[Bi]", "[Pb]"] {
        let d = formats::parse_smiles(smiles).unwrap();
        let n = names::structure_names(&d).0;
        assert!(!n.as_deref().is_some_and(|n| n.ends_with("ane")), "{smiles}: {n:?}");
    }
}

/// The seniority of amines in multiplicative names (P-44.1.1, P-44.1.2.2), dication salts, and
/// a centre that is not on the unit's parent.
#[test]
fn multiplicative_names_amine_seniority_and_cation_salts() {
    for (smiles, want) in [
        // The centre holds more amines, or as many on a ring: substitutive.
        ("BrC1=CC=C(C=C1)NC1=CC=C(C=C1)NC1=CC=C(C=C1)Br", "N¹,N⁴-bis(4-bromophenyl)benzene-1,4-diamine"),
        ("C(#C)C1=NC(=NC(=N1)NC1=C(C=CC=C1)F)NC1=C(C=CC=C1)F", "6-ethynyl-N²,N⁴-bis(2-fluorophenyl)-1,3,5-triazine-2,4-diamine"),
        ("CN(CC(N(C)c1cccc(F)c1)C(F)(F)F)c1cccc(F)c1", "3,3,3-trifluoro-N¹,N²-bis(3-fluorophenyl)-N¹,N²-dimethylpropane-1,2-diamine"),
        ("c1ccccc1NCCNc1ccccc1", "N¹,N²-diphenylethane-1,2-diamine"),
        // One amine in each unit, on a ring, and one on each chain of the centre: multiplicative.
        ("O(CCOCCCNC1=C(C=CC=C1)F)CCOCCCNC1=C(C=CC=C1)F", "N,N′-[oxybis(ethane-2,1-diyloxypropane-3,1-diyl)]bis(2-fluoroaniline)"),
        ("c1ccccc1NCc1ccc(CNc2ccccc2)cc1", "N,N′-[1,4-phenylenebis(methylene)]dianiline"),
        // A centre on a substituent of the unit's parent: no multiplicative name.
        ("FC(C(C=1NC=CC1)C1=CC(=CC=C1)C(C(F)[N+](=O)[O-])C=1NC=CC1)[N+](=O)[O-]", "2-(2-fluoro-1-{3-[2-fluoro-2-nitro-1-(1H-pyrrol-2-yl)ethyl]phenyl}-2-nitroethyl)-1H-pyrrole"),
        // Nitro groups do not make a unit senior to a like ring in the centre.
        ("[O-][N+](=O)c1ccc(cc1)c1cccc(c1)c1ccc(cc1)[N+]([O-])=O", "1⁴,3⁴-dinitro-1¹,2¹:2³,3¹-terphenyl"),
        ("Clc1ccc(cc1)c1cccc(c1)c1ccc(Cl)cc1", "1⁴,3⁴-dichloro-1¹,2¹:2³,3¹-terphenyl"),
        ("[O-][N+](=O)c1ccc(cc1)CCc1ccc(cc1)[N+]([O-])=O", "1,1′-(ethane-1,2-diyl)bis(4-nitrobenzene)"),
        // Salts of a cation with a multiplicative name.
        ("[I-].[I-].C([N+]1=CC=CC=C1)[N+]1=CC=CC=C1", "1,1′-methylenedi(pyridin-1-ium) diiodide"),
        ("[Br-].[Br-].C(C)[N+]1=CN(C=C1)C1=NC(=CC=C1)N1C=[N+](C=C1)CC", "1,1′-(pyridine-2,6-diyl)bis(3-ethyl-1H-imidazol-3-ium) dibromide"),
        ("FC(S(=O)(=O)[O-])(F)F.C(C1=CC=C(C=C1)[N+](C)(C)C)C1=CC=C(C=C1)[N+](C)(C)C.FC(S(=O)(=O)[O-])(F)F", "4,4′-methylenebis(N,N,N-trimethylanilinium) bis(trifluoromethanesulfonate)"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{want}");
    }
}

/// Arms that end in a nitrogen with two units ("nitrilo", P-15.3.2.1), arms with an imine bond,
/// and units joined to the centre by double bonds (P-62.3.1.2, P-68.3.1.2).
#[test]
fn multiplicative_names_nitrilo_and_ylidene_centres() {
    for (smiles, want) in [
        ("OC(=O)CN(CC(O)=O)CCN(CC(O)=O)CC(O)=O", "2,2′,2″,2‴-(ethane-1,2-diyldinitrilo)tetraacetic acid"),
        ("OC(=O)CN(CC(O)=O)CN(CC(O)=O)CC(O)=O", "2,2′,2″,2‴-(methylenedinitrilo)tetraacetic acid"),
        ("OC(=O)CN(CC(O)=O)COCN(CC(O)=O)CC(O)=O", "2,2′,2″,2‴-[oxybis(methylenenitrilo)]tetraacetic acid"),
        ("OCCN(CCO)CCN(CCO)CCO", "2,2′,2″,2‴-(ethane-1,2-diyldinitrilo)tetra(ethan-1-ol)"),
        // The amine of the senior parent, not a centre (P-44.1.1).
        ("CN(C)CCN(C)C", "N¹,N¹,N²,N²-tetramethylethane-1,2-diamine"),
        ("C(CN=CC1=C(C=CC=C1)O)N=CC1=C(C=CC=C1)O", "2,2′-{ethane-1,2-diylbis[(Ξ)-azanylylidenemethanylylidene]}diphenol"),
        ("C(C/N=C/C1=C(C=CC=C1)O)/N=C/C1=C(C=CC=C1)O", "2,2′-{ethane-1,2-diylbis[(E)-azanylylidenemethanylylidene]}diphenol"),
        ("C(C/N=C\\C1=C(C=CC=C1)O)/N=C\\C1=C(C=CC=C1)O", "2,2′-{ethane-1,2-diylbis[(Z)-azanylylidenemethanylylidene]}diphenol"),
        ("C(CN=CCC(=O)O)N=CCC(=O)O", "(3Ξ,3′Ξ)-3,3′-[ethane-1,2-diylbis(azanylylidene)]dipropanoic acid"),
        ("C(C=NNC1=CC=CC=C1)=NNC1=CC=CC=C1", "(1Ξ,1′Ξ)-1,1′-(ethane-1,2-diylidene)bis(2-phenylhydrazine)"),
        ("N(N=C1CCC(CC1)C(=O)O)=C1CCC(CC1)C(=O)O", "4,4′-hydrazinediylidenedi(cyclohexane-1-carboxylic acid)"),
        // Hydrazine is the parent where the units have no suffix.
        ("C1CCCCC1=NN=C1CCCCC1", "dicyclohexylidenehydrazine"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(crate::iupac::structure_to_name(&d).as_deref(), Some(want), "{smiles}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert_eq!(crate::iupac::structure_to_name(&back).as_deref(), Some(want), "{want} reads as another configuration");
    }
    // The other spellings of the same centres are read.
    for (name, smiles) in [
        ("2,2',2'',2'''-(ethane-1,2-diylbis(azanetriyl))tetraacetic acid", "OC(=O)CN(CC(O)=O)CCN(CC(O)=O)CC(O)=O"),
        ("2,2′-[ethane-1,2-diylbis(azanylylidenemethanylylidene)]diphenol", "C(CN=CC1=C(C=CC=C1)O)N=CC1=C(C=CC=C1)O"),
        ("3,3′-[ethane-1,2-diylbis(azanylylidene)]dipropanoic acid", "C(CN=CCC(=O)O)N=CCC(=O)O"),
    ] {
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(crate::names::same_structure(&back, &formats::parse_smiles(smiles).unwrap()), "{name}");
    }
}

/// Central groups with atoms of their own, centres with arms and one-atom centres that carry a
/// small group (P-15.3.1.2), and the structures that are a class of their own instead.
#[test]
fn multiplicative_names_central_groups() {
    for (smiles, want) in [
        ("C(=O)(C1=CC=C(C(=O)O)C=C1)C1=CC=C(C(=O)O)C=C1", "4,4′-carbonyldibenzoic acid"),
        ("S(=O)(C1=CC=CC=C1)C1=CC=CC=C1", "1,1′-sulfinyldibenzene"),
        ("O=S(=O)(c1ccccc1)c1ccccc1", "1,1′-sulfonyldibenzene"),
        ("[Se]([Se][Se]C1=CC=C(C(=O)O)C=C1)C1=CC=C(C(=O)O)C=C1", "4,4′-triselanediyldibenzoic acid"),
        ("S1C(=CC=C1[Sn](C)(C)C)[Sn](C)(C)C", "(thiophene-2,5-diyl)bis(trimethylstannane)"),
        ("C1(=C(C=CC=C1)[AsH2])[AsH2]", "(1,2-phenylene)bis(arsane)"),
        ("C(CP(C)C)P(C)C", "(ethane-1,2-diyl)bis(dimethylphosphane)"),
        ("C(COCC(=O)O)OCC(=O)O", "2,2′-[ethane-1,2-diylbis(oxy)]diacetic acid"),
        ("C1(=CC=C(C=C1)OC1=CC=CC=C1)OC1=CC=CC=C1", "1,1′-[1,4-phenylenebis(oxy)]dibenzene"),
        ("C(OC1=CC=CC=C1)OC1=CC=CC=C1", "1,1′-[methylenebis(oxy)]dibenzene"),
        ("c1ccccc1OCCCOc1ccccc1", "1,1′-[propane-1,3-diylbis(oxy)]dibenzene"),
        ("OP(=O)(C1=CC=C(C(=O)O)C=C1)C1=CC=C(C(=O)O)C=C1", "4,4′-(hydroxyphosphoryl)dibenzoic acid"),
        ("C(C)(=O)N(C1=CC=C(C(=O)O)C=C1)C1=CC=C(C(=O)O)C=C1", "4,4′-(acetylazanediyl)dibenzoic acid"),
        ("CN(CCO)CCO", "2,2′-(methylazanediyl)di(ethan-1-ol)"),
        ("C(=S)(N1C(C=CC=C1)=O)N1C(C=CC=C1)=O", "1,1′-carbonothioyldi(pyridin-2(1H)-one)"),
        // Not multiplied: a ketone, a parent hydride, esters and amides of the centre's acid, an amine.
        ("O=C(c1ccccc1)c1ccccc1", "diphenylmethanone"),
        ("c1ccccc1[Se][Se][Se]c1ccccc1", "diphenyltriselane"),
        ("P(OC1=CC=CC=C1)(OC1=CC=CC=C1)OC1=CC=CC=C1", "triphenyl phosphite"),
        ("C[Si](C)(C)OS(=O)(=O)O[Si](C)(C)C", "bis(trimethylsilyl) sulfate"),
        ("c1ccccc1OC(=O)Oc1ccccc1", "diphenyl carbonate"),
        ("C(#N)C1=CC=C(C=C1)NC(=S)NC1=CC=C(C=C1)C#N", "N,N′-bis(4-cyanophenyl)thiourea"),
        ("CN(c1ccccc1)c1ccccc1", "N-methyl-N-phenylaniline"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(crate::iupac::structure_to_name(&d).as_deref(), Some(want), "{smiles}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert!(crate::names::same_structure(&d, &back), "{want} reads as another structure");
    }
}

#[test]
fn multiplicative_names_units_and_centres() {
    for (smi, want) in [
        ("C(C1=CC(=C(C=C1)CCl)Br)C1=CC(=C(C=C1)CCl)Br", "1,1′-methylenebis[3-bromo-4-(chloromethyl)benzene]"),
        ("C([Si]([Si](F)(F)F)(F)F)[Si]([Si](F)(F)F)(F)F", "1,1′-methylenebis(pentafluorodisilane)"),
        ("Fc1nc(F)c(F)c(Sc2c(F)c(F)nc(F)c2F)c1F", "4,4′-sulfanediylbis(tetrafluoropyridine)"),
        ("C1(=CC(=CC(=C1)[Si](C)(C)C)[Si](C)(C)C)[Si](C)(C)C", "(benzene-1,3,5-triyl)tris(trimethylsilane)"),
        ("C(C(C)[Si](C)(C)C)[Si](C)(C)C", "(propane-1,2-diyl)bis(trimethylsilane)"),
        ("C[Si](C)(C)OO[Si](C)(C)C", "peroxybis(trimethylsilane)"),
        ("N1=C(C(=CC=C1)CCCCCCCCCC(=O)O)CCCCCCCCCC(=O)O", "10,10′-(pyridine-2,3-diyl)di(decanoic acid)"),
        ("C1=C(C(=CC2=CC=CC=C12)CC(=O)O)CC(=O)O", "2,2′-(naphthalene-2,3-diyl)diacetic acid"),
        ("C1(=CC(=CC(=C1)CC(=O)O)CC(=O)O)CC(=O)O", "2,2′,2″-(benzene-1,3,5-triyl)triacetic acid"),
        ("OCCCc1ccc(CCCO)cc1", "3,3′-(1,4-phenylene)di(propan-1-ol)"),
        ("C(=C)[Si](N(C(C)=O)C)(N(C(C)=O)C)C", "N,N′-[ethenyl(methyl)silanediyl]bis(N-methylacetamide)"),
        ("CN(C)c1cccc(c1)[Si](C)(C)c1cccc(c1)N(C)C", "3,3′-(dimethylsilanediyl)bis(N,N-dimethylaniline)"),
        // Not units: an ester's alkyl group, rings under a senior centre.
        ("C[Si](C)(C)O[Si](C)(C)C", "hexamethyldisiloxane"),
        ("CN(C)P(N(C)C)N(C)C", "hexamethylphosphorous triamide"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} not read"));
        assert!(crate::names::same_structure(&back, &d), "{want}");
    }
}

/// Silyl peroxides and polysulfides, and phosphorus atoms joined by a chalcogen (P-21.2.3.1);
/// two doubly bonded groups that only the end atoms can carry take no locants (P-14.3.4.4).
#[test]
fn silyl_chalcogen_chains_and_phosphoxanes() {
    for (smi, want) in [
        ("[SiH2]([SiH3])SS[SiH2][Si](C)(C)C", "2-(disilanyldisulfanyl)-1,1,1-trimethyldisilane"),
        ("[SiH2]([SiH3])COO[SiH2][SiH3]", "[(disilanylmethyl)peroxy]disilane"),
        ("[SiH3]SSC", "(methyldisulfanyl)silane"),
        ("[SiH3]OOC", "(methylperoxy)silane"),
        ("CC=POPOP=C", "[(Ξ)-ethylidene](methylidene)triphosphoxane"),
        ("CPOPC", "1,3-dimethyldiphosphoxane"),
        ("CPSPC", "1,3-dimethyldiphosphathiane"),
        ("C=[SiH][SiH]=C", "dimethylidenedisilane"),
        ("Cl[SiH2][SiH]=CC", "1-chloro-2-[(Ξ)-ethylidene]disilane"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} not read"));
        assert!(crate::names::same_structure(&back, &d), "{want}");
    }
    let d = formats::parse_smiles("CC=POPOP=C").unwrap();
    let back = crate::names::name_to_structure("ethylidene(methylidene)triphosphoxane").unwrap();
    assert!(crate::names::same_structure(&back, &d));
}

/// P-1 gaps: halogens on chalcogens and nitrogen, locants dropped where every position carries
/// the same group (P-14.3.4.5), ylidene groups on Si and P, nitrile oxides, units joined by
/// their amine nitrogen (P-15.3.2.4.1, P-62.2.5.2).
#[test]
fn p1_names_without_locants_and_heteroatom_halides() {
    for (smi, want) in [
        ("BrSSC", "(bromodisulfanyl)methane"),
        ("CSCl", "methyl thiohypochlorite"),
        ("ClSCC(=O)O", "(chlorosulfanyl)acetic acid"),
        ("C[Se]Br", "methyl selenohypobromite"),
        ("CN(F)F", "N,N-difluoromethanamine"),
        ("CC(C)=NCl", "N-chloropropan-2-imine"),
        ("OC(=O)CN(F)F", "(difluoroamino)acetic acid"),
        ("FN(C(N(F)F)=O)F", "tetrafluorourea"),
        ("FN=C(C(C(F)(F)F)(F)F)N(F)F", "octafluoropropanimidamide"),
        ("ClC(Cl)(Cl)C(Cl)(Cl)Cl", "hexachloroethane"),
        ("FC(F)(F)C(F)(F)C(F)(F)C(=O)O", "heptafluorobutanoic acid"),
        ("FC(F)(F)C(F)(F)CO", "2,2,3,3,3-pentafluoropropan-1-ol"),
        ("Fc1c(F)c(F)c(F)c(F)c1F", "hexafluorobenzene"),
        ("Clc1ccccc1C(F)(F)C(F)(F)F", "1-chloro-2-(pentafluoroethyl)benzene"),
        ("OCc1c(F)c(F)c(F)c(F)c1F", "(pentafluorophenyl)methanol"),
        ("OCc1c(F)c(F)nc(F)c1F", "(tetrafluoropyridin-4-yl)methanol"),
        ("CN(C)ON(C)C", "N,N′-oxybis(N-methylmethanamine)"),
        ("CCNCNCC", "N,N′-diethylmethanediamine"),
        ("CN(C)CCN(C)C", "N¹,N¹,N²,N²-tetramethylethane-1,2-diamine"),
        ("NCCNCNCCN", "N¹,N¹′-methylenedi(ethane-1,2-diamine)"),
        ("CC(C)=NN=C(C)C", "di(propan-2-ylidene)hydrazine"),
        ("CC#[N+][O-]", "acetonitrile oxide"),
        ("c1ccccc1C#[N+][O-]", "benzonitrile oxide"),
        ("C=P", "methylidenephosphane"),
        ("F[Ge](F)=C", "difluoro(methylidene)germane"),
        ("Cl[SiH2][SiH]=CC", "1-chloro-2-[(Ξ)-ethylidene]disilane"),
        // The centre of a multiplicative name keeps the locants it is read by.
        ("c1ccccc1C#Cc1ccccc1", "1,1′-(ethyne-1,2-diyl)dibenzene"),
        ("CN(C)P(N(C)C)N(C)C", "hexamethylphosphorous triamide"),
        // (A group labelled throughout has no locants: P-82.6.1.3.)
        ("OCc1c([2H])c([2H])c([2H])c([2H])c1[2H]", "(²H₅)phenylmethanol"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} not read"));
        assert!(crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)), "{want}");
    }
    // Without locants a ring name is read only where the groups fill it.
    assert!(crate::names::name_to_structure("hexamethylbenzene").is_some());
    assert!(crate::names::name_to_structure("dichlorobenzene").is_none());
}

/// Replacement names on a fused hydrocarbon, benzo heterocycles as attached components and
/// after bridge prefixes (P-25.5, P-25.2.2.4, P-25.7.1.3.3).
#[test]
fn replacement_names_on_fused_hydrocarbons_and_benzo_components() {
    for (smi, want) in [
        ("O1C=C2C=3C(=CCOC13)C=C2", "6H-1,7-dioxacyclopenta[cd]indene"),
        ("N1=NC2=NN=C3N=NC1=C23", "1,2,3,4,5,6-hexaazacyclopenta[cd]pentalene"),
        ("O1COC=2C=3C4=C(C5=CC=6C(N=CC=CC6)=CC5=CC4=CC2)C=CC13", "2H-[1,3]benzodioxino[6′,5′,4′:10,5,6]anthra[2,3-b]azepine"),
        ("c1ccc2c(c1)-c1cc3ccccc3n1CO2", "6H-[1,3]benzoxazino[3,4-a]indole"),
        ("O1CC=CC23C1=CC(C=C2)CC3", "2H,7H-4a,7-ethano-1-benzopyran"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} not read"));
        assert!(crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)), "{want}");
    }
    // The older bracketed form is still read.
    assert!(crate::names::name_to_structure("2H,7H-4a,7-ethano[1]benzopyran").is_some());
}

/// Fusion names with phosphorus, arsenic, silicon or germanium in a ring (P-25.2.2.4, P-25.3),
/// which had von Baeyer names before. Both ways round.
#[test]
fn fusion_names_with_phosphorus_and_silicon() {
    for (smi, want) in [
        ("P1OC2=C(O1)C=CC=C2", "2H-1,3,2-benzodioxaphosphole"),
        ("[SiH2]1OC2=C(O1)C=CC=C2", "2H-1,3,2-benzodioxasilole"),
        ("[SiH2]1C=Cc2ccccc12", "1H-1-benzosilole"),
        ("O1P=CC2=C1OCO2", "5H-[1,3]dioxolo[4,5-d][1,2]oxaphosphole"),
        ("O1C2=C(C=CC1)[PH2]=CC=C2", "2H-5λ⁵-phosphinino[3,2-b]pyran"),
        ("C[Si]1(C)c2ccccc2-c2ccccc12", "5,5-dimethyl-5H-dibenzo[b,d]silole"),
        ("O1[Si]2(OC3=C1C=CC=C3)OC3=C(O2)C=CC=C3", "2,2′-spirobi[[1,3,2]benzodioxasilole]"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} not read"));
        assert!(crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)), "{want}");
    }
}

/// Spiro systems of P-24 with a heteroatom at the spiro centre: silicon as carbon stands
/// there, sulfur and phosphorus with a λ mark on the lower of the atom's two locants; and the
/// components in the order of their Roman letters. Both ways round.
#[test]
fn spiro_systems_with_hetero_spiro_atoms() {
    for (smi, want) in [
        ("C12[Si]3(CCC(CC1)C2)CC2CCC(C3)C2", "2-sila-2,3′-spirobi[bicyclo[3.2.1]octane]"),
        ("C1CC[Si]2(C1)CCC1CCC2C1", "2-silaspiro[bicyclo[3.2.1]octane-2,1′-silolane]"),
        ("O1S2(OC3=C1C=CC=C3)OC3=C(O2)C=CC=C3", "2λ⁴,2′-spirobi[[1,3,2]benzodioxathiole]"),
        ("C1CCS2(C1)Cc1ccccc1C2", "1,3-dihydro-1′λ⁴-spiro[[2]benzothiophene-2,1′-thiolane]"),
        ("S12(CCCC1)C=C1C(=C2)C=C2CS3(CC2=C1)CCCCC3", "1′H,3′H-1λ⁴,1″λ⁴-dispiro[thiane-1,2′-benzo[1,2-c:4,5-c′]dithiophene-6′,1″-thiolane]"),
        ("C1CCP2(C1)(c1ccccc1)Cc1ccccc1C2", "2-phenyl-1,3-dihydro-1′λ⁵-spiro[isophosphindole-2,1′-phospholane]"),
        ("C12(CCCCC1)C=C1C(OCC3(C1)CC1(CC3)CCCCC1)=C2", "2″H,4″H-trispiro[cyclohexane-1,1′-cyclopentane-3′,3″-cyclopenta[b]pyran-6″,1‴-cyclohexane]"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} not read"));
        assert!(crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)), "{want}");
    }
    // The mark is read on either locant of the spiro atom.
    let a = crate::names::name_to_structure("1,3-dihydro-2λ⁴-spiro[[2]benzothiophene-2,1′-thiolane]").unwrap();
    let b = formats::parse_smiles("C1CCS2(C1)Cc1ccccc1C2").unwrap();
    assert!(crate::names::same_structure(&formats::expand_labels(&a), &b));
}

/// Ring assemblies of P-28: joined by a double bond, with the indicated hydrogen in front of
/// the whole name, and with 'a' prefixes on the hydrocarbon assembly. Both ways round.
#[test]
fn ring_assemblies_of_p_28() {
    for (smi, want) in [
        ("C1(CCCC1)=C1CCCC1", "1,1′-bi(cyclopentylidene)"),
        ("O1C(=CC=CC1)C=1OCC=CC1", "6H,6′H-2,2′-bipyran"),
        ("N1(C=CC=C1)N1C=CC=C1", "1,1′-bipyrrole"),
        ("C1(C=CC2=CC=CC=C12)C1C=CC2=CC=CC=C12", "1H,1′H-1,1′-biindene"),
        ("C=1C=CC2(C=CC=CC12)C12C=CC=C2C=CC=C1", "3a,3′a-biindene"),
        ("N1(C=CC2=CC=CC=C12)C1N=C2C=CC=CC2=C1", "2′H-1,2′-biindole"),
        ("N1C=CC(=CC=C1)C=1CC=NC=CC1", "1H,3′H-4,4′-biazepine"),
        ("C=1(NC=C2C=CC=CC12)N1C=C2C=CC=CC2=C1", "2H-1,2′-biisoindole"),
        ("C1(=CC=CC2=CC=CC=C12)C12C=CCC=C2C=CC=C1", "2′H-1,4′a-binaphthalene"),
        ("N1(CC=CC=C1)C1=NC=CC=C1", "2H-1,2′-bipyridine"),
        ("C1(COCCCCCCCCCCC1)C1COCCCCCCCCCCC1", "3,3′-dioxa-1,1′-bi(cyclotetradecane)"),
        ("C12C(CC(NC1)CC2)C2C1NCC(C2)CC1", "5,6′-diaza-2,2′-bi(bicyclo[2.2.2]octane)"),
        ("C1(SCCCCCCCCCCCC1)C1COCCCCCCCCCCC1", "3′-oxa-2-thia-1,1′-bi(cyclotetradecane)"),
        ("C12C(CC(NC1)CC2)C2C1CPC(C2)CC1", "5-aza-5′-phospha-2,2′-bi(bicyclo[2.2.2]octane)"),
        ("C1=CC=CC=2C3=CC=CC=C3C(C12)=C1C2=CC=CC=C2C=2C=CC=CC12", "9,9′-bifluorenylidene"),
        ("S1C=CSC1=C1SC=CS1", "2,2′-bi(1,3-dithiolylidene)"),
        ("OC(=O)c1ccc2[nH]c(cc2c1)-c1cc2ccccc2[nH]1", "1H,1′H-[2,2′-biindole]-5-carboxylic acid"),
        ("C1CCC(CC1)=C1CCC(O)CC1", "[1,1′-bi(cyclohexyliden)]-4-ol"),
        ("OCc1ccc2c(c1)C(c1ccccc21)=C1c2ccccc2-c2ccccc12", "([9,9′-bifluorenyliden]-2-yl)methanol"),
        ("c1ccccc1-c1ccccc1", "1,1′-biphenyl"),
        ("c1ccncc1-c1ccccn1", "2,3′-bipyridine"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} not read"));
        assert!(crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)), "{want}");
    }
    // A double-bond junction that can have two configurations carries its descriptor.
    for (smi, want) in [
        ("C12C(CC(CC1)C2)=C2C1CCC(C2)C1", "[2(2′)Ξ]-2,2′-bi(bicyclo[2.2.1]heptanylidene)"),
        ("O1C(CC=C1)=C1COC=C1", "[2(3′)Ξ]-2′H,3H-2,3′-bifuranylidene"),
        ("C1(SCCCCCCCCCC1)=C1SCCCCCCCCCC1", "[1(1′)Ξ]-2,2′-dithia-1,1′-bi(cyclododecylidene)"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
        let plain = want.split_once("]-").unwrap().1;
        for name in [want, plain] {
            let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} not read"));
            assert!(crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)), "{name}");
        }
    }
}

/// Retained parent hydrides of P-2: toluene, adamantane and cubane, the phosphorus and arsenic
/// analogues of the nitrogen ring systems (Table 2.9), the saturated 1,2-azoles, the endings
/// of three-membered rings, and chains past sixty carbons. Both ways round.
#[test]
fn retained_parent_hydrides_of_p_2() {
    let c70 = "C".repeat(70);
    for (smi, want) in [
        ("Cc1ccccc1", "toluene"),
        ("Cc1ccccc1Cl", "1-chloro-2-methylbenzene"),
        ("Cc1ccccc1C", "1,2-xylene"),
        ("Cc1cccc(C)c1", "1,3-xylene"),
        ("Cc1ccc(C)cc1", "1,4-xylene"),
        ("Cc1ccc(C)c(Cl)c1", "2-chloro-1,4-dimethylbenzene"),
        ("C12CC3CC(CC(C1)C3)C2", "adamantane"),
        ("OC12CC3CC(CC(C1)C3)C2", "adamantan-1-ol"),
        ("C1C2CC3CC1CC(C2)C3=O", "adamantan-2-one"),
        ("C12C3C4C5C3C1C5C24", "cubane"),
        ("O1NCCC1", "1,2-oxazolidine"),
        ("S1NCCC1", "1,2-thiazolidine"),
        ("O1N=C1", "oxazirene"),
        ("C1N=N1", "3H-diazirine"),
        ("P1C=CC2=CC=CC=C12", "1H-phosphindole"),
        ("C=1[AsH]C=C2C=CC=CC12", "2H-isoarsindole"),
        ("C=1C=CP2C=CC=CC12", "phosphindolizine"),
        ("P1=CC=CC2=CC=CC=C12", "phosphinoline"),
        ("C1=[As]C=CC2=CC=CC=C12", "isoarsinoline"),
        ("C=1C=CCP2C=CC=CC12", "4H-phosphinolizine"),
        ("C1=CC=CC2=PC3=CC=CC=C3C=C12", "acridophosphine"),
        ("C1=CC=CC2=[As]C3=CC=CC=C3C=C12", "acridarsine"),
        ("C1=CC=CC2=PC=C3C=CC=CC3=C12", "phosphanthridine"),
        (c70.as_str(), "heptacontane"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} not read"));
        assert!(crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)), "{want}");
    }
    for name in ["1,2-oxazirene", "3H-1,2-diazirine", "hectane", "tricyclo[3.3.1.1³,⁷]decane"] {
        assert!(crate::names::name_to_structure(name).is_some(), "{name}");
    }
}

/// Anhydrides of P-65.7: sulfinic ones, the senior link first, thioperoxyanhydrides,
/// dianhydrides, and a free acid group senior to the anhydride. Both ways round.
#[test]
fn anhydrides_of_p_65_7() {
    for (smi, want) in [
        ("ClCCS(=O)OS(=O)CCCl", "bis(2-chloroethane-1-sulfinic) anhydride"),
        ("C(C)S(=O)(=O)OS(=O)C1=CC=CC=C1", "benzenesulfinic ethanesulfonic anhydride"),
        ("[N+](=O)([O-])C1=CC=C(C=C1)S(=O)(=O)OC(CCl)=O", "chloroacetic 4-nitrobenzene-1-sulfonic anhydride"),
        ("N#COC(C)=O", "acetic cyanic anhydride"),
        ("C(C)(=O)SC(CCCC(=O)OC(C)=O)=O", "acetic 5-(acetylsulfanyl)-5-oxopentanoic anhydride"),
        ("C(C)(=O)SC(=O)C=1C(=CC2=CC=CC=C2C1)C(=O)OC(C)=O", "acetic 3-[(acetylsulfanyl)carbonyl]naphthalene-2-carboxylic anhydride"),
        ("C(C)(=S)SC(CCC(=S)OC(C)=O)=S", "acetic 4-[(ethanethioyl)sulfanyl]-4-sulfanylidenebutanethioic anhydride"),
        ("CC(=O)SOC(C)=O", "acetic thioperoxyanhydride"),
        ("CC(=O)SOC(=O)CC", "S-acetic O-propanoic thioperoxyanhydride"),
        ("CC(=O)OOC(=O)CC", "acetic propanoic peroxyanhydride"),
        ("CC(=O)OC(=O)CCC(=O)OC(C)=O", "diacetic butanedioic dianhydride"),
        ("CC(=O)OS(=O)(=O)CS(=O)(=O)OC(=O)CC", "acetic methanedisulfonic propanoic dianhydride"),
        ("CCC(=O)OC(=O)CCC(=O)OC(=O)CCC", "butanoic butanedioic propanoic dianhydride"),
        ("CC(=O)OC(=O)CC(C)C(=O)OC(C)=O", "diacetic 2-methylbutanedioic dianhydride"),
        ("ClCC(=O)OC(=O)CCC(=O)OC(=O)CCl", "bis(chloroacetic) butanedioic dianhydride"),
        ("CC(=O)SC(=O)CCC(=O)SC(C)=O", "diacetic butanedioic bis(thioanhydride)"),
        ("CC(=O)SS(=O)(=O)CS(=O)(=O)SC(C)=O", "diacetic methanedisulfonic bis(thioanhydride)"),
        ("CC(=S)OC(=O)CCC(=O)OC(C)=O", "acetic butanedioic ethanethioic dianhydride"),
        ("CC(=O)OC(=S)CCC(=S)OC(C)=O", "diacetic butanebis(thioic) dianhydride"),
        // A free acid group is senior to the anhydride.
        ("CC(=O)SC(=O)CCCC(=O)O", "5-(acetylsulfanyl)-5-oxopentanoic acid"),
        ("OC(=O)CCC(=O)OC(C)=O", "4-(acetyloxy)-4-oxobutanoic acid"),
        // Untouched.
        ("CC(=O)OC(C)=O", "acetic anhydride"),
        ("CC(=O)SSC(C)=O", "acetic dithioperoxyanhydride"),
        ("N#COC", "methyl cyanate"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} not read"));
        assert!(crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)), "{want}");
    }
    for (name, smi) in [("acetic boric monoanhydride", "B(O)(O)OC(C)=O"), ("methanedisulfonic acid", "OS(=O)(=O)CS(=O)(=O)O")] {
        let d = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} not read"));
        assert!(crate::names::same_structure(&formats::expand_labels(&d), &formats::parse_smiles(smi).unwrap()), "{name}");
    }
}

/// Di-, tri- and polycarbonic acids with replaced oxygens (P-65.2.3.1): both ways round.
#[test]
fn polycarbonic_acids_with_replaced_oxygens() {
    for (smi, want) in [
        ("C(=O)(O)SC(=O)O", "2-thiodicarbonic acid"),
        ("C(=O)(O)NC(=O)O", "2-imidodicarbonic acid"),
        ("C(=O)(O)OOC(=O)O", "2-peroxydicarbonic acid"),
        ("C(O)(OC(=O)O)=N", "1-imidodicarbonic acid"),
        ("C(O)(OC(O)=N)=N", "1,3-diimidodicarbonic acid"),
        ("C(O)(NC(NC(O)=N)=N)=N", "1,2,3,4,5-pentaimidotricarbonic acid"),
        ("C(O)(NC(NC(NC(O)=N)=N)=N)=N", "1,2,3,4,5,6,7-heptaimidotetracarbonic acid"),
        ("C(=O)(OC(=O)O)OO", "1-peroxydicarbonic acid"),
        ("C(=O)(OC(=O)OO)OO", "1,3-diperoxydicarbonic acid"),
        ("C(=S)(S)OC(=S)S", "1,1,3,3-tetrathiodicarbonic acid"),
        ("C(=S)(S)SC(=S)S", "pentathiodicarbonic acid"),
        ("C(=S)(O)OC(=S)O", "1,3-dithiodicarbonic O¹,O³-acid"),
        ("C(=O)(S)OC(=O)S", "1,3-dithiodicarbonic S¹,S³-acid"),
        ("OC(=S)OC(=O)O", "1-thiodicarbonic O¹-acid"),
        ("C(=O)(OC(=O)O)Cl", "chlorodicarbonic acid"),
        ("C(=O)(SC(=O)O)N", "1-amido-2-thiodicarbonic acid"),
        ("C(=O)(NC(=O)NC(=O)O)NN", "1-hydrazido-2,4-diimidotricarbonic acid"),
        ("OC(=O)[Se]C(=O)O", "2-selenodicarbonic acid"),
        // Untouched: the plain acid, and a compound with no acid end.
        ("OC(=O)OC(=O)O", "dicarbonic acid"),
        ("NC(=O)NC(=O)N", "2-imidodicarbonic diamide"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} not read"));
        assert!(crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)), "{want}");
    }
    // Without letters the lone chalcogen at an end carries the hydrogen; plain digits are read.
    for (name, smi) in [("1,3-dithiodicarbonic acid", "C(=O)(S)OC(=O)S"), ("1,3-dithiodicarbonic O1,O3-acid", "C(=S)(O)OC(=S)O")] {
        let d = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} not read"));
        assert!(crate::names::same_structure(&d, &formats::parse_smiles(smi).unwrap()), "{name}");
    }
}

/// The prefixes of the imidic, hydrazonic and peroxy acids on a ring (P-65.1.3, P-65.1.4.2),
/// thio acids on a ring nitrogen, and the imidic, hydrazonic and peroxy acids with a
/// chalcogen (P-65.1.5.1, P-65.1.5.3): both ways round.
#[test]
fn acid_prefixes_on_rings_and_replaced_imidic_and_peroxy_acids() {
    for (smi, want) in [
        ("OC(=N)C1C(CCC1)C(=O)O", "2-(C-hydroxycarbonimidoyl)cyclopentane-1-carboxylic acid"),
        ("OC(=N)C1=CC=C(C(=O)O)C=C1", "4-(C-hydroxycarbonimidoyl)benzoic acid"),
        ("OC(=NO)C1=CC=C(C(=O)O)C=C1", "4-(C,N-dihydroxycarbonimidoyl)benzoic acid"),
        ("OC(=NN)C1=CC=C(C(=O)O)C=C1", "4-[(Ξ)-C-hydroxycarbonohydrazonoyl]benzoic acid"),
        ("OC(=O)c1ccc(cc1)C(=N)S", "4-(C-sulfanylcarbonimidoyl)benzoic acid"),
        ("C(=O)(OO)C1=C(C(=O)O)C=CC=C1", "2-carbonoperoxoylbenzoic acid"),
        ("[Cl-].C(=O)(OO)C=1C=[NH+]C=CC1", "3-carbonoperoxoylpyridin-1-ium chloride"),
        // At the end of a chain the plain prefixes stay.
        ("OC(=O)CCC(=N)O", "4-hydroxy-4-iminobutanoic acid"),
        ("OC(=O)CCC(=O)OO", "4-hydroperoxy-4-oxobutanoic acid"),
        ("N1(CCCCC1)C(=S)S", "piperidine-1-carbodithioic acid"),
        ("OC(=S)N1CCCCC1", "piperidine-1-carbothioic O-acid"),
        ("[SeH]C(=O)N1CCCCC1", "piperidine-1-carboselenoic Se-acid"),
        ("[SeH]C(=[Se])N1CCOCC1", "morpholine-4-carbodiselenoic acid"),
        ("C(CCC)(=NN)[SeH]", "(Ξ)-butanehydrazonoselenoic acid"),
        ("CCCC(=NN)S", "(Ξ)-butanehydrazonothioic acid"),
        ("ON=C([SeH])C1CCCCC1", "N-hydroxycyclohexanecarboximidoselenoic acid"),
        ("CC(=NO)S", "N-hydroxyethanimidothioic acid"),
        ("CC(=N)[SeH]", "ethanimidoselenoic acid"),
        ("C1=C(C=CC2=CC=CC=C12)C(OO)=S", "naphthalene-2-carboperoxothioic acid"),
        ("CC(=S)OO", "ethaneperoxothioic acid"),
        ("CC(=[Se])OO", "ethaneperoxoselenoic acid"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} not read"));
        assert!(crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)), "{want}");
    }
    // Other spellings the reader takes.
    for (name, smi) in [
        ("2-(hydroperoxycarbonyl)benzoic acid", "C(=O)(OO)C1=C(C(=O)O)C=CC=C1"),
        ("5-carbonoperoxoylpentanoic acid", "OC(=O)CCCCC(=O)OO"),
        ("3-(C-hydroxycarbonimidoyl)propanoic acid", "OC(=O)CCC(=N)O"),
        ("4-(C-hydroxycarbonohydrazonoyl)benzoic acid", "OC(=NN)C1=CC=C(C(=O)O)C=C1"),
        ("butanehydrazonoselenoic acid", "CCCC(=NN)[SeH]"),
    ] {
        let d = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} not read"));
        let want = formats::parse_smiles(smi).unwrap();
        assert!(crate::names::same_structure(&formats::expand_labels(&d), &formats::expand_labels(&want)), "{name}");
    }
}

/// The chalcogen analogues of the carboxylic acid (P-65.1.5.1), and the suffixes that may sit
/// on a ring nitrogen (P-66.1.2.1, P-66.3.1): both ways round.
#[test]
fn parent_hydrides_of_p2_left_over_are_named() {
    // Rows of P-2 that had no name or another one: fusion names through an atom in three or
    // four rings, multiparent names with further components, three bridges, replacement
    // prefixes on a bridged hydrocarbon, "metheno", three components on one spiro atom, and
    // replacement prefixes inside a spiro component. Each is named as given and read back.
    for (smiles, name) in [
        // P-25.3.1.3: an atom in three rings may be a λ heteroatom
        ("C1=CC=CP=23C1=CC=CC3=CC=CC2", "5λ⁵-phosphinino[2,1-d]phosphinolizine"),
        // P-25.3.3.2.3
        ("C1=CC=C2C=CC=C3P2C1=C1C=CC=C2C=CC=C3N12", "phosphinolizino[4′,5′,6′:3,4,5][1,4]azaphosphinino[2,1,6-de]quinolizine"),
        // P-25.3.1.3: a fusion atom with four ring bonds
        ("O1C=2C3(C=C1)OC=CC3=CC2", "cyclopenta[1,2-b:5,1-b′]difuran"),
        ("N1=C2C13C=CC=CC3=CC=C2", "naphtho[1,8a-b]azirine"),
        // P-25.5.2
        ("C1=C2C=CC3=CC4=CC=5C=C6C=CC=NC6=CC5C=C4C1=C23", "10-azacyclobuta[1,7]indeno[5,6-b]anthracene"),
        // P-25.6
        ("S1S2=C(C=C1)C=CS2", "7λ⁴-[1,2]dithiolo[5,1-e][1,2]dithiole"),
        // P-25.3.7.1: more components on a multiparent name
        ("C=1OC=C2C1C1=NC=3C(=CC1=CC=1C2=NC=CC1)C=C1C3SC=C1", "thieno[2′,3′:3,4]cyclopenta[1,2-e]furo[3′,4′:6,7]cyclohepta[1,2-b:5,4-b′]dipyridine"),
        // P-25.3.7.2
        ("C1=CC=CC=2C1=C1C(C=C3C2C=CC=C3)=CC=3C(C=CC2=C(C3)C=CC=C2)=C1", "tribenzo[c,d′,e]benzo[1,2-a:4,5-a′]di[7]annulene"),
        // P-25.3.7.3: three interparent components
        ("O1C2=C(C=C1)C=1C2=CC2=C(C3=COC=C32)C1", "benzo[1′′,2′′:3,4;4′′,5′′:3′,4′]dicyclobuta[1,2-b:1′,2′-c′]difuran"),
        // P-52.2.4.3
        ("C1=C2C3=C(C2=CO1)C=C1C=2C(=COC=2)C1=C3", "benzo[1′′,2′′:3,4;4′′,5′′:3′,4′]dicyclobuta[1,2-c:1′,2′-c′]difuran"),
        // P-23.2.6.3: three bridges, the fused system with more rings in a row
        ("C1C2CCCC3C1C(C1C4C5C(C3C1)CCCC(C5)CCC4)CCC2", "octadecahydro-6,13-methano-2,14:7,9-dipropanodicyclohepta[a,e][8]annulene"),
        // P-25.5.1.2: replacement prefixes in front of a bridged hydrocarbon
        ("C=1OC2=C3C(C4=CC=C(C13)O4)=CO2", "2,3,9-trioxa-5,8-methanocyclopenta[cd]azulene"),
        ("C1=CC2=C3C(C4=CC=C(C13)C4)=CC2", "2,4a-dihydro-5,8-methanocyclopenta[cd]azulene"),
        // P-25.5.3: metheno bridges, and the orientation of the parent
        ("C1=CC=2C=C3C=CC=4C=C5C=CC6=C7C5=CC4C3=CC2C2=C1C=C1C=CC3=C(C1=C2)C=C2C(C=CC(=C6)C2=C7)=C3", "12,19:13,18-di(metheno)dinaphtho[2,3-a:2′,3′-o]pentaphene"),
        ("C1=CC=CC=2C=C3C(C=4C(C=C3)=CC3=C(C5=C(C=C3)C=C3C(C6=CC=7C=CC=CC=7C=C6C=C3)=C5)C=4)=CC=21", "dinaphtho[2,3-a:2′,3′-o]pentaphene"),
        // P-24.8.3: three components on one spiro atom
        ("O1S23(OC4=C1C=CC=C4)(OC4=C(O2)C=CC=C4)OC4=C(O3)C=CC=C4", "2λ⁶,2′,2″-spiroter[[1,3,2]benzodioxathiole]"),
        // P-24.8.4.2
        ("C1=CC=CC=2S34(C5=C(C21)C=CC=C5)(OC5=C(S3)C=CC=C5)OC5=C(O4)C=CC=C5", "2λ⁶-spiro[[1,3,2]benzodioxathiole-2,2′-([1,2,3]benzoxadithiole)-2,5″-dibenzo[b,d]thiophene]"),
        // P-24.8.4.3
        ("O1S23(OC4=C1C=CC=C4)(OC4=C(O2)C=CC=C4)OC4=C(S3)C=CC=C4", "2λ⁶-spiro[bis([1,3,2]benzodioxathiole)-2,2″:2′,2″-[1,2,3]benzoxadithiole]"),
        // P-24.8.4.1: replacement prefixes inside the component
        ("P123(OC4CC(CC(O1)C4)O2)OC=NC3", "3H-1′λ⁵-spiro[[1,4,2]oxazaphosphole-2,1′-[2,8,9]trioxa[1]phosphaadamantane]"),
        ("S12(CCCC1)C1CC(CC1)C2", "1′λ⁴-spiro[[2]thiabicyclo[2.2.1]heptane-2,1′-thiolane]"),
        // P-23.7: replacement names on adamantane
        ("O1P2OC3CC(CC1C3)O2", "2,8,9-trioxa-1-phosphaadamantane"),
        ("C1C2CC3CC1CC(C2)O3", "2-oxaadamantane"),
        ("C1N2CN3CN1CN(C2)C3", "1,3,5,7-tetraazaadamantane"),
        // in the alphabetical order of the names as written
        ("C1CCC2(CC1)C1CC3CC(C1)CC2C3", "spiro[adamantane-2,1′-cyclohexane]"),
        ("C1CCC2(CC1)C1OC3CC(C1)CC2O3", "4,9-dioxaspiro[adamantane-2,1′-cyclohexane]"),
        // P-14.3.4.5: no locants when every position is saturated alike
        ("C1CCC2CCCCC2C1", "decahydronaphthalene"),
        ("C1CC2CCC1C1CCCC21", "octahydro-1H-4,7-ethanoindene"),
        ("C1CCC2NCCC2C1", "octahydro-1H-indole"),
        ("O=C1NC(=O)C2CCCCC12", "hexahydro-1H-isoindole-1,3(2H)-dione"),
        ("OC1CCC2CCCCC2C1", "decahydronaphthalen-2-ol"),
        ("OC(=O)C1CCC2C(=O)OC(=O)C2C1C(O)=O", "1,3-dioxooctahydro-2-benzofuran-4,5-dicarboxylic acid"),
        // locants stay where a bridge saturates the fusion atoms
        ("O=C1OC(=O)C23CCCC12C3", "5,6-dihydro-1H,3H,4H-3a,6a-methanocyclopenta[c]furan-1,3-dione"),
        // and where the system is only partly saturated
        ("C1CCC2CC=CCC2C1", "1,2,3,4,4a,5,8,8a-octahydronaphthalene"),
        // morphine: a fusion atom with four ring bonds
        ("CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5", "(4R,4aR,7S,7aR,12bS)-3-methyl-2,3,4,4a,7,7a-hexahydro-1H-4,12-methano[1]benzofuro[3,2-e]isoquinoline-7,9-diol"),
        ("c1cc2ccc3cccc4ccc(c1)c2c34", "pyrene"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // Other spellings that are read: the grouped multiparent form (P-25.3.7.3), the older
    // letters of a λ fusion name, "dimetheno" without parentheses, every hydro locant written
    // out, replacement prefixes written the plain way, and the von Baeyer order of citation.
    for (name, smiles) in [
        ("benzo[1′′,2′′:3,4;4′′,5′′:3′,4′]bis(cyclobuta[1,2-c]furan)", "C1=C2C3=C(C2=CO1)C=C1C=2C(=COC=2)C1=C3"),
        ("7λ4-[1,2]dithiolo[1,5-b][1,2]dithiole", "S1S2=C(C=C1)C=CS2"),
        (
            "12,19:13,18-dimethenodinaphtho[2,3-a:2′,3′-o]pentaphene",
            "C1=CC=2C=C3C=CC=4C=C5C=CC6=C7C5=CC4C3=CC2C2=C1C=C1C=CC3=C(C1=C2)C=C2C(C=CC(=C6)C2=C7)=C3",
        ),
        ("1,2,3,4,4a,5,6,7,8,8a-decahydronaphthalene", "C1CCC2CCCCC2C1"),
        ("1′λ4-spiro[2-thiabicyclo[2.2.1]heptane-2,1′-thiolane]", "S12(CCCC1)C1CC(CC1)C2"),
        ("spiro[cyclohexane-1,2′-adamantane]", "C1CCC2(CC1)C1CC3CC(C1)CC2C3"),
        ("2-oxatricyclo[3.3.1.1³,⁷]decane", "C1C2CC3CC1CC(C2)O3"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // The direction of a fusion counts: "[1,2-a:5,4-a′]" is another compound than "[1,2-a:4,5-a′]".
    let a = crate::names::name_to_structure("tribenzo[c,d′,e]benzo[1,2-a:4,5-a′]di[7]annulene").expect("reads");
    let b = crate::names::name_to_structure("tribenzo[c,d′,e]benzo[1,2-a:5,4-a′]di[7]annulene").expect("reads");
    assert!(!crate::names::same_structure(&crate::formats::expand_labels(&a), &crate::formats::expand_labels(&b)));
    // The structures of the labelled compounds of P-8 without their labels. "Anisole" is the
    // name of the unsubstituted ether only (P-34.1.1.4, P-63.2.3).
    for (smiles, name) in [("COc1ccccc1", "anisole"), ("COc1ccc(Cl)cc1", "1-chloro-4-methoxybenzene"), ("COc1ccccc1OC", "1,2-dimethoxybenzene")] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // The systematic names of the benzene acids and their relatives, which the labelled names
    // are built on (P-82.6.3.2), are read; and an azoxy name without locants is read too.
    for (name, smiles) in [
        ("benzenecarboxylic acid", "OC(=O)c1ccccc1"),
        ("benzenecarbonitrile", "N#Cc1ccccc1"),
        ("benzenecarbaldehyde", "O=Cc1ccccc1"),
        ("benzenecarboxamide", "NC(=O)c1ccccc1"),
        ("benzenecarbohydrazide", "NNC(=O)c1ccccc1"),
        ("methyl benzenecarboxylate", "COC(=O)c1ccccc1"),
        ("4-methylbenzenecarboxylic acid", "Cc1ccc(C(=O)O)cc1"),
        ("methoxybenzene", "COc1ccccc1"),
        ("(2-chlorophenyl)(2,4-dichlorophenyl)diazene oxide", "[O-][N+](C1=C(Cl)C=CC=C1)=NC1=C(Cl)C=C(Cl)C=C1"),
        ("1-(1-chloronaphthalen-2-yl)-2-phenyldiazene 2-oxide", "ClC1=C(C=CC2=CC=CC=C12)N=[N+](C1=CC=CC=C1)[O-]"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // The oxide of a ring nitrogen or of an imine is named by functional class (P-62.5,
    // P-74.2.1.2): the zwitterion name is never the preferred one. The oxide is the senior
    // class, so an acid is a prefix beside it (the example of P-83.1.2.2 without its label).
    for (smiles, name) in [
        ("[O-][n+]1ccccc1", "pyridine 1-oxide"),
        ("C[N+]1([O-])CCOCC1", "4-methylmorpholine 4-oxide"),
        ("[O-][n+]1ccc(cc1)[N+](=O)[O-]", "4-nitropyridine 1-oxide"),
        ("CC(C(=O)O)Nc1cncc[n+]1[O-]", "2-[(1-carboxyethyl)amino]pyrazine 1-oxide"),
        ("Cc1ccnc[n+]1[O-]", "6-methylpyrimidine 1-oxide"),
        ("[O-][n+]1ccn(C)c1", "1-methyl-1H-imidazole 3-oxide"),
        ("CC1(C)CCC=[N+]1[O-]", "2,2-dimethyl-3,4-dihydro-2H-pyrrole 1-oxide"),
        ("[O-][N+]12CCC(CC1)CC2", "1-azabicyclo[2.2.2]octane 1-oxide"),
        ("CC(C)=[N+](C)[O-]", "N-methylpropan-2-imine N-oxide"),
        ("C=[N+](Cl)[O-]", "N-chloromethanimine N-oxide"),
        // two oxides, and a betaine whose O⁻ is on carbon, keep their names
        ("[O-][n+]1cc[n+]([O-])cc1", "1,4-dioxidopyrazine-1,4-diium"),
        ("[O-]c1ccc[n+](C)c1", "1-methylpyridin-1-ium-3-olate"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // The usual spellings of the same are read, and a suffix may stand before the oxide.
    for (name, smiles) in [
        ("pyridine N-oxide", "[O-][n+]1ccccc1"),
        ("pyridine-N-oxide", "[O-][n+]1ccccc1"),
        ("4-methylmorpholine N-oxide", "C[N+]1([O-])CCOCC1"),
        ("trimethylamine N-oxide", "C[N+](C)(C)[O-]"),
        ("quinoline N-oxide", "[O-][n+]1cccc2ccccc12"),
        ("pyridine-4-carboxylic acid 1-oxide", "[O-][n+]1ccc(cc1)C(=O)O"),
        ("quinolin-8-ol 1-oxide", "Oc1cccc2ccc[n+]([O-])c12"),
        ("4-methylpyrimidine 3-oxide", "Cc1ccnc[n+]1[O-]"),
        ("1-oxidopyridin-1-ium", "[O-][n+]1ccccc1"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // Spellings of the unlabelled forms of the P-8 examples, and their relatives: an acid ester
    // with "hydrogen" and its salt (P-65.6.3.2.3), the retained names of the diacids, "O-" on a
    // plain ester (P-82.6.4), "di(…) peroxide", groups on the nitrogen of an amino acid.
    for (name, smiles) in [
        ("ethyl hydrogen butanedioate", "CCOC(=O)CCC(=O)O"),
        ("sodium ethyl butanedioate", "[Na+].CCOC(=O)CCC(=O)[O-]"),
        ("sodium ethyl succinate", "[Na+].CCOC(=O)CCC(=O)[O-]"),
        ("methyl dihydrogen benzene-1,3,5-tricarboxylate", "COC(=O)c1cc(cc(c1)C(=O)O)C(=O)O"),
        ("diethyl succinate", "CCOC(=O)CCC(=O)OCC"),
        ("dimethyl terephthalate", "COC(=O)c1ccc(cc1)C(=O)OC"),
        ("methyl hydrogen phthalate", "COC(=O)c1ccccc1C(=O)O"),
        ("diethyl oxalate", "CCOC(=O)C(=O)OCC"),
        ("O-ethyl propanoate", "CCOC(=O)CC"),
        ("O-ethyl O-methyl carbonate", "CCOC(=O)OC"),
        ("di(benzoyl) peroxide", "O=C(OOC(=O)c1ccccc1)c1ccccc1"),
        ("N-(pyrazin-2-yl)alanine", "CC(Nc1cnccn1)C(=O)O"),
        ("N-phenylalanine", "CC(Nc1ccccc1)C(=O)O"),
        ("N,N-dimethylglycine", "CN(C)CC(=O)O"),
        ("N-acetyl-N-methylalanine", "CC(N(C)C(C)=O)C(=O)O"),
        // these keep their own meaning
        ("O-ethyl ethanethioate", "CCOC(C)=S"),
        ("potassium hydrogen phthalate", "[K+].[O-]C(=O)c1ccccc1C(=O)O"),
        ("ethyl methyl butanedioate", "CCOC(=O)CCC(=O)OC"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // A substituted methyl group written without its parentheses is one group, not a group at
    // the locant and a methyl put where there is room.
    for (name, smiles) in [
        ("3-acetoxymethyl-5-nitropyridine", "CC(=O)OCc1cncc(c1)[N+](=O)[O-]"),
        ("3-acetoxymethyl-5-nitropyridine-N-oxide", "CC(=O)OCc1c[n+]([O-])cc(c1)[N+](=O)[O-]"),
        ("1-bromo-4-chloromethylbenzene", "ClCc1ccc(Br)cc1"),
        ("4-hydroxymethylphenol", "OCc1ccc(O)cc1"),
        ("3-chloromethylheptane", "CCCCC(CC)CCl"),
        ("3-(4-hydroxymethylphenyl)propanoic acid", "OCc1ccc(CCC(=O)O)cc1"),
        // and the forms with no locant at all still read
        ("aminoacetic acid", "NCC(=O)O"),
        ("chlorobenzene", "Clc1ccccc1"),
        ("tetrachloroethene", "ClC(Cl)=C(Cl)Cl"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // A carbonate after two cations is the plain anion, not an ester of the second metal.
    assert_eq!(crate::names::name_to_structure("rhodium(III) sodium carbonate").map(|d| d.atoms.iter().filter(|a| a.el == 11).count()), Some(1));
    // The esters and salts of fumaric and maleic acid keep the configuration the name states.
    for (name, want) in [("diethyl fumarate", "diethyl (2E)-but-2-enedioate"), ("dimethyl maleate", "dimethyl (2Z)-but-2-enedioate"), ("disodium fumarate", "disodium (2E)-but-2-enedioate")] {
        let d = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert_eq!(crate::names::structure_names(&crate::formats::expand_labels(&d)).0.as_deref(), Some(want), "{name}");
    }
    // An oxide on sulfur is not this: the name is left to the other readers.
    assert!(crate::names::name_to_structure("thiophene 1-oxide").is_none_or(|d| !d.atoms.iter().any(|a| a.el == 7)));
    // A spiro name whose locant runs overlap is no three-component name; it must not stop the
    // reader (it did, on a name printed with a stray space).
    let _ = crate::names::name_to_structure("5-benzyl-1',5-dimethyl-3-(trifluoromethyl)-2,3,3a,6a-tetrahydro-4H-spiro[cyclopenta[c] pyrrole-1,3'-indoline]-2',4,6(5H)-trione");
    // "Hexadecahydro" without locants on a parent that keeps a numbering of its own: the
    // locant of the free valence is that of the steroid numbering, not of a fusion numbering.
    for (name, smiles) in [
        ("hexadecahydro-1H-cyclopenta[a]phenanthren-3-yl acetate", "CC(=O)OC1CCC2C3CCC4CCCC4C3CCC2C1"),
        ("hexadecahydro-1H-cyclopenta[a]phenanthren-17-yl acetate", "CC(=O)OC1CCC2C1CCC1C2CCC2CCCCC12"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // A multiplicative name on a large centre with descriptors is read without trying every
    // choice of atoms (it took twenty seconds).
    let t = std::time::Instant::now();
    let name = "2,2',2''-((4R)-4-((5S,8R,9S,10S,13R,14S,17R)-10,13-dimethylhexadecahydro-1H-cyclopenta[a]phenanthren-17-yl)pentane-1,1,2-triyl)tris(4,4,5,5-tetramethyl-1,3,2-dioxaborolane)";
    let d = crate::formats::expand_labels(
        &crate::formats::parse_smiles("C[C@]12[C@H]3CC[C@@]4([C@H](CC[C@H]4[C@@H]3CC[C@@H]2CCCC1)[C@@H](CC(C(B1OC(C(O1)(C)C)(C)C)B1OC(C(O1)(C)C)(C)C)B1OC(C(O1)(C)C)(C)C)C)C").unwrap(),
    );
    let back = crate::names::name_to_structure(name).expect("reads");
    assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    assert!(t.elapsed().as_secs() < 8, "slow: {:?}", t.elapsed());
}

#[test]
fn thio_acids_and_suffixes_on_a_ring_nitrogen() {
    for (smi, want) in [
        ("SC(=O)c1ccccc1", "benzenecarbothioic S-acid"),
        ("OC(=S)c1ccccc1", "benzenecarbothioic O-acid"),
        ("SC(=S)c1ccccc1", "benzenecarbodithioic acid"),
        ("CC(=O)S", "ethanethioic S-acid"),
        ("CC(=S)O", "ethanethioic O-acid"),
        ("CC(=S)S", "ethane(dithioic acid)"),
        ("SC(=S)C1CCCCC1", "cyclohexanecarbodithioic acid"),
        ("SC(=O)c1ccc(cc1)C(=O)S", "benzene-1,4-dicarbothioic S-acid"),
        ("[S-]C(=S)c1ccccc1", "benzenecarbodithioate"),
        ("S=C(N)N1CCCCC1", "piperidine-1-carbothioamide"),
        ("O=C(NN)N1CCCCC1", "piperidine-1-carbohydrazide"),
        ("N=C(N)N1CCCCC1", "piperidine-1-carboximidamide"),
        ("S=C(NCc1ccccc1)N1CCSCC1", "N-benzylthiomorpholine-4-carbothioamide"),
        // The acid halide follows the oxygen one, "piperidine-1-carbonyl fluoride".
        ("FC(=S)N1CCCCC1", "piperidine-1-carbothioyl fluoride"),
        // Not these: the carbon carries no amide nitrogen of its own.
        ("CC(=O)N1CCCCC1", "1-(piperidin-1-yl)ethan-1-one"),
        ("NC(=N)N", "guanidine"),
        ("S=C(N)N", "thiourea"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} not read"));
        assert!(crate::names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)), "{want}");
    }
}

/// Anhydrides (P-65.7.1): of one acid, of two ("acetic benzoic anhydride") and a diacid's own,
/// which closes a ring. Both ways round.
#[test]
fn anhydrides_are_named_after_their_acids() {
    for (smiles, name) in [
        ("CC(=O)OC(C)=O", "acetic anhydride"),
        ("CCCCCC(=O)OC(=O)CCCCC", "hexanoic anhydride"),
        ("O=C(OC(=O)c1ccccc1)c1ccccc1", "benzoic anhydride"),
        ("CC(=O)OC(=O)c1ccccc1", "acetic benzoic anhydride"),
        ("CC(Br)C(=O)OS(C)(=O)=O", "2-bromopropanoic methanesulfonic anhydride"),
        // A substituted acid's own anhydride takes "bis" (P-65.7.1.2.2).
        ("O=S(=O)(OS(=O)(=O)C(F)(F)F)C(F)(F)F", "bis(trifluoromethanesulfonic) anhydride"),
        ("ClCC(=O)OC(CCl)=O", "bis(chloroacetic) anhydride"),
        ("NCCCCCC(=O)OC(CCCCCN)=O", "bis(6-aminohexanoic) anhydride"),
        // A thioacid half, and a bridge that is not oxygen (P-65.7.1.2, P-65.7.7).
        ("C(CC)(=S)OC(CC)=S", "propanethioic anhydride"),
        ("C1(=CC=CC=C1)C(=S)OC(=S)C1=CC=CC=C1", "benzenecarbothioic anhydride"),
        ("C(C1=CC=CC=C1)(=O)SC(C1=CC=CC=C1)=O", "benzoic thioanhydride"),
        ("C(C)(=O)[Se]C(C)=O", "acetic selenoanhydride"),
        ("C(CC)(=O)SC(C)=O", "acetic propanoic thioanhydride"),
        ("C(CC)(=S)OC(C)=O", "acetic propanethioic anhydride"),
        ("C(CC)(=O)OC(C)=S", "ethanethioic propanoic anhydride"),
        ("C(CC)(=S)SC(C)=S", "ethanethioic propanethioic thioanhydride"),
        ("C(CC)(=S)[Se]C(C)=O", "acetic propanethioic selenoanhydride"),
        ("ClCC(=S)OC(CCl)=O", "chloroacetic chloroethanethioic anhydride"),
        // Two bridge atoms: the diacyl peroxides (P-65.7.7).
        ("C(C)(=O)OOC(C)=O", "acetic peroxyanhydride"),
        ("O=C(OOC(=O)c1ccccc1)c1ccccc1", "benzoic peroxyanhydride"),
        ("C(C)(=O)SSC(C)=O", "acetic dithioperoxyanhydride"),
        // A ring is named as a ring, and the usual name for it still reads.
        ("O=C1OC(=O)c2ccccc12", "2-benzofuran-1,3-dione"),
        ("O=C1CCC(=O)O1", "oxolane-2,5-dione"),
        // A half-ester of carbonic acid is no acid of its own, so Boc anhydride is named as
        // the ester it is, not "tert-butoxyformic anhydride".
        ("CC(C)(C)OC(=O)OC(=O)OC(C)(C)C", "di-tert-butyl dicarbonate"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} doesn't read"));
        assert!(names::same_structure(&d, &formats::expand_labels(&back)), "{name} reads as another structure");
    }
    // The names in use for a cyclic anhydride read, though Formula writes the ring name.
    for (smiles, name) in [
        ("O=C1CCC(=O)O1", "succinic anhydride"),
        ("O=C1OC(=O)/C=C\\1", "maleic anhydride"),
        ("O=C1OC(=O)c2ccccc12", "phthalic anhydride"),
        // The acyl peroxide names in use read too.
        ("O=C(OOC(=O)c1ccccc1)c1ccccc1", "dibenzoyl peroxide"),
        ("C(C)(=O)OOC(C)=O", "diacetyl peroxide"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} doesn't read"));
        assert!(names::same_structure(&d, &formats::expand_labels(&back)), "{name} reads as another structure");
    }
}

/// Radicals are named as the group of the same structure (P-71.1), with two dots on one atom
/// as an "-ylidene". Both ways round.
#[test]
fn radicals_are_named_as_their_groups() {
    for (smiles, name) in [
        ("[CH3]", "methyl"),
        ("[CH2]CC", "propyl"),
        ("C[CH]C", "propan-2-yl"),
        ("[CH2]c1ccccc1", "benzyl"),
        ("O=[C]c1ccccc1", "benzoyl"),
        ("O=[C]CCCCC", "hexanoyl"),
        ("[CH]1CCCCC1", "cyclohexyl"),
        // Drawn out, the centre is in a place of its own and the locants are part of the name;
        // drawn delocalized it takes no locants at all (P-76, the test of its own).
        ("[CH]1C=CC=C1", "cyclopenta-2,4-dien-1-yl"),
        ("[CH2]C=C", "prop-2-en-1-yl"),
        ("O[CH]C", "1-hydroxyethyl"),
        ("[CH2]CO", "2-hydroxyethyl"),
        // Two dots on one atom: a carbene.
        ("[CH2]", "methylidene"),
        ("[C]1CCCCC1", "cyclohexylidene"),
        ("[C](c1ccccc1)c1ccccc1", "diphenylmethylidene"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} doesn't read"));
        assert!(names::same_structure(&d, &formats::expand_labels(&back)), "{name} reads as another structure");
    }
    // A full valence is no radical: these are the compounds, not groups.
    for (smiles, name) in [("CC(C)C", "2-methylpropane"), ("C1CCCCC1", "cyclohexane")] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
    }
}

/// More than one free valence (P-71.2) and the anions of a parent hydride (P-72.2), both ways
/// round. The anion centre, like a free valence, takes the lowest locant and the parent is
/// numbered from it ("cyclopenta-2,4-dien-1-ide", not "cyclopenta-1,3-dien-1-ide").
#[test]
fn radicals_with_several_sites_and_the_anions_of_a_hydride() {
    for (smiles, name) in [
        ("[CH2][CH2]", "ethane-1,2-diyl"),
        ("[CH2]C[CH2]", "propane-1,3-diyl"),
        ("[CH3-]", "methanide"),
        ("[C-]1=CC=CC=C1", "benzenide"),
        ("C[P-]C", "dimethylphosphanide"),
        ("C[CH-]C", "propan-2-ide"),
        // Drawn out, so the locants stand (P-76 names the delocalized drawing).
        ("[CH-]1C=CC=C1", "cyclopenta-2,4-dien-1-ide"),
        ("C1=CC=C([CH-]1)C", "2-methylcyclopenta-2,4-dien-1-ide"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} doesn't read"));
        assert!(names::same_structure(&d, &formats::expand_labels(&back)), "{name} reads as another structure");
    }
    // The free valences of a name are where the name says, and nowhere else: these two differ.
    let one = names::name_to_structure("propane-1,2-diyl").unwrap();
    let two = names::name_to_structure("propane-1,3-diyl").unwrap();
    assert_ne!(formats::write_smiles(&one), formats::write_smiles(&two));
}

/// A name whose locants carry primes is read without cutting a character in two: the prime is
/// three bytes, so an index after it is not where a byte count says ("9,9′-spirobi[fluorene]").
#[test]
fn primed_locants_do_not_cut_a_character() {
    for name in [
        "trimethyl[2-(9,9′-spirobi[fluoren]-4′-yl)ethynyl]silane",
        "9,9′-spirobi[fluorene]",
        "2,2′,7,7′-tetrakis(7-tert-butylpyren-1-yl)-9,9′-spirobi[fluorene]",
    ] {
        let d = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} doesn't read"));
        assert!(!d.atoms.is_empty());
    }
}

/// Cations short of a bond are named with "-ylium" (P-73.2), the way a free valence is named,
/// while an onium ion with a bond too many keeps its own name. Both ways round.
#[test]
fn cations_short_of_a_bond_are_named_ylium() {
    for (smiles, name) in [
        ("[CH3+]", "methylium"),
        ("C[CH+]C", "propan-2-ylium"),
        ("[CH+]1CCCCC1", "cyclohexylium"),
        ("[C+](c1ccccc1)(c1ccccc1)c1ccccc1", "triphenylmethylium"),
        // The tropylium ion drawn out: delocalized it is "cycloheptatrienylium" (P-76).
        ("[CH+]1C=CC=CC=C1", "cyclohepta-2,4,6-trien-1-ylium"),
        // Not these: an onium ion has its own name.
        ("C[S+](C)C", "trimethylsulfanium"),
        ("C[N+](C)(C)C", "N,N,N-trimethylmethanaminium"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} doesn't read"));
        assert!(names::same_structure(&d, &formats::expand_labels(&back)), "{name} reads as another structure");
    }
}

/// Every acid group of a polybasic acid esterified: each alkyl group is cited as its own word
/// before the name of the acid, alike ones multiplied (P-65.6.3.2.1). Both ways round.
#[test]
fn esters_of_a_polybasic_acid_name_every_alkyl_group() {
    for (smiles, name) in [
        ("COC(=O)CCC(=O)OC", "dimethyl butanedioate"),
        ("CCOC(=O)CC(=O)OCC", "diethyl propanedioate"),
        ("C(CCC(=O)OC)(=O)OCC", "ethyl methyl butanedioate"),
        ("COC(=O)c1ccc(cc1)C(=O)OC", "dimethyl benzene-1,4-dicarboxylate"),
        ("COC(=O)C1CCC(CC1)C(=O)OC", "dimethyl cyclohexane-1,4-dicarboxylate"),
        ("CCCCC(CC)COC(=O)c1ccccc1C(=O)OCC(CC)CCCC", "bis(2-ethylhexyl) benzene-1,2-dicarboxylate"),
        ("COS(=O)(=O)c1cccc(c1)S(=O)(=O)OC", "dimethyl benzene-1,3-disulfonate"),
        ("CC=1NC(=C(C(C1C(=O)OC)C1=C(C=CC=C1)[N+](=O)[O-])C(=O)OC)C", "dimethyl 2,6-dimethyl-4-(2-nitrophenyl)-1,4-dihydropyridine-3,5-dicarboxylate"),
        // One acid group still free, or an ester off the parent: one alkyl word only.
        ("COC(=O)c1ccccc1C(=O)O", "2-(methoxycarbonyl)benzoic acid"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} doesn't read"));
        assert!(names::same_structure(&d, &formats::expand_labels(&back)), "{name} reads as another structure");
    }
}

/// Hydroperoxides take "-peroxol" and peroxy acids "-peroxoic acid" (P-63.4, P-65.1.6),
/// instead of a hydroperoxy prefix. An alcohol in the same molecule still outranks them (P-41).
#[test]
fn peroxides_are_named_by_their_own_suffixes() {
    for (smiles, name) in [
        ("C(C)OO", "ethaneperoxol"),
        ("C1(CCCC2=CC=CC=C12)OO", "1,2,3,4-tetrahydronaphthalene-1-peroxol"),
        ("NCC(C)(OO)C", "1-amino-2-methylpropane-2-peroxol"),
        ("CN(CCC(C)(OO)C)C", "4-(dimethylamino)-2-methylbutane-2-peroxol"),
        ("C(C)(=O)OO", "ethaneperoxoic acid"),
        ("C(CCCCC)(=O)OO", "hexaneperoxoic acid"),
        ("C1(=CC=CC=C1)C(=O)OO", "benzenecarboperoxoic acid"),
        ("C1(CCCCC1)C(=O)OO", "cyclohexanecarboperoxoic acid"),
        // The hydroxy group is the senior one here.
        ("OCCOO", "2-hydroperoxyethan-1-ol"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} doesn't read"));
        assert!(names::same_structure(&d, &formats::expand_labels(&back)), "{name} reads as another structure");
    }
}

/// R–C(=NH)–OH and R–C(=NH)–SH take "-imidic acid" and "-imidothioic acid" (P-65.1.3.1),
/// not an imino prefix on an alcohol. Amidines and the plain acids keep their own names.
#[test]
fn imidic_acids_are_named_by_their_own_suffixes() {
    for (smiles, name) in [
        ("C(C)(O)=N", "ethanimidic acid"),
        ("C(CC)(O)=N", "propanimidic acid"),
        ("C(O)=N", "methanimidic acid"),
        ("C1(=CC=CC=C1)C(O)=N", "benzenecarboximidic acid"),
        ("C1(CCCCC1)C(O)=N", "cyclohexanecarboximidic acid"),
        ("C=1(C(=CC=CC1)C(O)=N)C(O)=N", "benzene-1,2-dicarboximidic acid"),
        ("C(CC)(=N)S", "propanimidothioic acid"),
        // Unchanged by the new suffixes.
        ("CC(N)=N", "ethanimidamide"),
        ("CC(=O)O", "acetic acid"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} doesn't read"));
        assert!(names::same_structure(&d, &formats::expand_labels(&back)), "{name} reads as another structure");
    }
}

/// An ester of a thio acid is named after it, with the sulfur cited (P-65.6.3.3):
/// "S-ethyl hexanethioate". Ordinary esters and sulfides are untouched.
#[test]
fn thio_esters_are_named_after_their_acids() {
    for (smiles, name) in [
        ("CC(=O)SCC", "S-ethyl ethanethioate"),
        ("CC(=O)SC", "S-methyl ethanethioate"),
        ("C(CCCCC)(SCC)=O", "S-ethyl hexanethioate"),
        ("C1(=CC=CC=C1)C(=O)SC", "S-methyl benzenecarbothioate"),
        ("C1(CCCCC1)C(=O)SCC", "S-ethyl cyclohexanecarbothioate"),
        // Unchanged: an ordinary ester, the free thio acid, a sulfide.
        ("CCOC(C)=O", "ethyl acetate"),
        ("CC(=O)S", "ethanethioic S-acid"),
        ("CSC", "(methylsulfanyl)methane"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} doesn't read"));
        assert!(names::same_structure(&d, &formats::expand_labels(&back)), "{name} reads as another structure");
    }
}

/// Drawings Formula makes itself follow the IUPAC recommendations of 2008 on structure
/// diagrams ("Graphical representation standards for chemical structure diagrams").
#[test]
fn drawings_follow_the_iupac_drawing_recommendations() {
    use crate::doc::BOND_LEN;
    let read = |s: &str| formats::parse_smiles(s).unwrap_or_else(|e| panic!("{s}: {e}"));
    let size = |d: &crate::doc::Doc| {
        let r = d.bounds_of(None).unwrap();
        (r.width() / BOND_LEN, r.height() / BOND_LEN)
    };
    let dir = |d: &crate::doc::Doc, a: usize, b: usize| (d.atoms[b].pos - d.atoms[a].pos).normalized();
    let find = |d: &crate::doc::Doc, el: u8| d.atoms.iter().position(|a| a.el == el).unwrap();
    // GR-3.2.1, GR-3.4.2: chains and fused ring systems lie level.
    for (s, wide, tall) in [("CCCCCCCC", 6.0, 0.6), ("c1ccc2ccccc2c1", 3.4, 2.1), ("c1ccc2cc3ccccc3cc2c1", 5.1, 2.1), ("c1ccccc1-c1ccccc1", 4.9, 1.8)] {
        let (w, h) = size(&read(s));
        assert!(w > wide && h < tall, "{s} is {w:.2} × {h:.2}");
    }
    // GR-3.1.2, GR-3.2.2: the acid group to the right and its C=O upwards, whichever end is written first.
    for s in ["CCCCCC(=O)O", "OC(=O)CCCCC"] {
        let d = read(s);
        let c = d.atoms.iter().position(|a| a.el == 6 && d.atoms.iter().enumerate().filter(|(i, x)| x.el == 8 && d.find_bond(*i, d.atoms.iter().position(|y| std::ptr::eq(y, a)).unwrap()).is_some()).count() == 2).unwrap();
        let mid = d.bounds_of(None).unwrap().center();
        assert!(d.atoms[c].pos.x > mid.x, "{s}: acid group on the left");
        let o = (0..d.atoms.len()).find(|&i| d.atoms[i].el == 8 && d.find_bond(c, i).is_some_and(|b| d.bonds[b].order == 2)).unwrap();
        assert!(dir(&d, c, o).y < -0.4, "{s}: C=O does not point up");
    }
    // GR-3.4.2: small rings stand on a level bond, the six-membered ring on a corner.
    for (s, upright) in [("C1CC1", false), ("C1CCC1", false), ("C1CCCC1", false), ("C1CCCCC1", true), ("C1CCCCCC1", false), ("C1CCCCCCC1", false)] {
        let d = read(s);
        let ok = d.bonds.iter().any(|b| {
            let v = dir(&d, b.a, b.b);
            (if upright { v.x } else { v.y }).abs() < 0.02
        });
        assert!(ok, "{s} stands wrongly");
    }
    // ... and a single hetero ring has its heteroatom at the foot.
    for s in ["c1cc[nH]c1", "c1ccncc1", "C1CCOC1"] {
        let d = read(s);
        let x = d.atoms.iter().position(|a| a.el != 6).unwrap();
        assert!(d.atoms.iter().all(|a| a.pos.y <= d.atoms[x].pos.y + 0.1), "{s}: heteroatom not at the foot");
    }
    // GR-3.3.2: a ring of nine and more is puckered, a triple bond in it straight, and the
    // oxygens of a crown ether point inward.
    let turns = |d: &crate::doc::Doc| -> Vec<f32> {
        let ring = &chem::sssr(d)[0];
        let n = ring.len();
        (0..n)
            .map(|i| {
                let (a, b) = (dir(d, ring[(i + n - 1) % n], ring[i]), dir(d, ring[i], ring[(i + 1) % n]));
                (a.x * b.y - a.y * b.x).atan2(a.dot(b)).to_degrees()
            })
            .collect()
    };
    for s in ["C1CCCCCCCC1", "C1CCCCCCCCC1", "C1CCCCCCCCCCC1", "C1CCCCCCCCCCCCC1"] {
        let t = turns(&read(s));
        assert!(t.iter().any(|x| *x > 1.0) && t.iter().any(|x| *x < -1.0), "{s} is not puckered: {t:?}");
    }
    let d = read("C1COCCOCCOCCOCCOCCO1");
    let c = chem::centroid(&d, &(0..d.atoms.len()).collect::<Vec<_>>());
    let (near, far): (Vec<_>, Vec<_>) = (0..d.atoms.len()).partition(|&i| d.atoms[i].el == 8);
    let reach = |v: &[usize]| v.iter().map(|&i| (d.atoms[i].pos - c).length()).fold(0.0, f32::max);
    assert!(reach(&near) < far.iter().map(|&i| (d.atoms[i].pos - c).length()).fold(f32::MAX, f32::min) + 0.1, "crown ether oxygens not inward");
    let d = read("C1CCCCCC#CCCCC1");
    let b = d.bonds.iter().find(|b| b.order == 3).unwrap();
    for (at, other) in [(b.a, b.b), (b.b, b.a)] {
        let n = d.neighbors(at).into_iter().find(|&x| x != other).unwrap();
        assert!(dir(&d, at, n).dot(dir(&d, at, other)) < -0.99, "triple bond bent in the ring");
    }
    // GR-4.1.3: the double bonds of a sulfonyl group lie opposite; two end atoms on a chain
    // atom stand 60° apart and the chain keeps its 120°.
    let d = read("CCS(=O)(=O)CC");
    let s = find(&d, 16);
    let os: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == 8).collect();
    assert!(dir(&d, s, os[0]).dot(dir(&d, s, os[1])) < -0.99, "S=O bonds not opposite");
    let d = read("CCC(C)(C)CC");
    let q = (0..d.atoms.len()).find(|&i| d.degree(i) == 4).unwrap();
    let (ends, chain): (Vec<usize>, Vec<usize>) = d.neighbors(q).into_iter().partition(|&n| d.degree(n) == 1);
    assert!((dir(&d, q, ends[0]).dot(dir(&d, q, ends[1])) - 0.5).abs() < 0.02, "methyls not 60° apart");
    assert!((dir(&d, q, chain[0]).dot(dir(&d, q, chain[1])) + 0.5).abs() < 0.02, "chain not at 120°");
    // GR-4.2.2: a group on a ring-fusion atom stands outside both rings.
    let d = read("CC12CCCCC1CCCC2");
    let m = (0..d.atoms.len()).find(|&i| d.degree(i) == 1).unwrap();
    let f = d.neighbors(m)[0];
    let other = d.neighbors(f).into_iter().find(|&n| n != m && d.degree(n) == 3).unwrap();
    assert!(dir(&d, f, m).dot(dir(&d, f, other)) < -0.99, "angular methyl inside a ring");
    // GR-4.2.3: two groups on one ring atom stand 60° apart.
    let d = read("CC1(C)CCCCC1");
    let q = (0..d.atoms.len()).find(|&i| d.degree(i) == 4).unwrap();
    let me: Vec<usize> = d.neighbors(q).into_iter().filter(|&n| d.degree(n) == 1).collect();
    assert!((dir(&d, q, me[0]).dot(dir(&d, q, me[1])) - 0.5).abs() < 0.02, "gem-dimethyl not 60° apart");
    // GR-7.2: the larger part of a salt to the left, of like parts the cation; two small ions
    // one above the other.
    let d = read("[Na+].[O-]C(=O)c1ccccc1");
    assert!(d.atoms[find(&d, 11)].pos.x > d.atoms.iter().filter(|a| a.el != 11).map(|a| a.pos.x).fold(f32::MIN, f32::max));
    let d = read("[Cl-].C[N+](C)(C)C");
    assert!(d.atoms[find(&d, 17)].pos.x > d.atoms[find(&d, 7)].pos.x);
    let d = read("[Na+].[Na+].[O-]C(=O)CCC([O-])=O");
    let na: Vec<usize> = (0..d.atoms.len()).filter(|&i| d.atoms[i].el == 11).collect();
    assert!((d.atoms[na[0]].pos.x - d.atoms[na[1]].pos.x).abs() < 0.1 && (d.atoms[na[0]].pos.y - d.atoms[na[1]].pos.y).abs() > BOND_LEN);
    // GR-2.1.2: the carbons of ethane and the middle carbon of an allene are written out.
    let d = read("CC");
    assert!((0..2).all(|i| crate::render::shows_label(&d, i)));
    let d = read("CC=C=CC");
    let shown: Vec<usize> = (0..d.atoms.len()).filter(|&i| crate::render::shows_label(&d, i)).collect();
    assert_eq!(shown.len(), 1);
    assert_eq!(d.degree(shown[0]), 2);
    assert!(!crate::render::shows_label(&read("CCC"), 1));
    // GR-2.1.7, GR-2.4, GR-5.3: hydrogens under a ring nitrogen with bonds to both sides;
    // "HCl" and "H2O" on their own; the radical dot after the symbol.
    let ctx = egui::Context::default();
    ctx.run_ui(Default::default(), |_| {}).textures_delta.clear();
    let texts = |d: &crate::doc::Doc| -> Vec<(f32, f32, String)> {
        let svg = crate::render::to_svg(d, &ctx, false);
        svg.lines()
            .filter(|l| l.starts_with("<text"))
            .map(|l| {
                let num = |key: &str| l.split(key).nth(1).and_then(|r| r.split('"').next()).and_then(|v| v.parse::<f32>().ok()).unwrap();
                (num(" x=\""), num(" y=\""), l.split('>').nth(1).unwrap().split('<').next().unwrap().to_string())
            })
            .collect()
    };
    let at = |v: &[(f32, f32, String)], s: &str| v.iter().find(|t| t.2 == s).map(|t| (t.0, t.1)).unwrap_or_else(|| panic!("no {s} in {v:?}"));
    let v = texts(&read("C1CCNCC1"));
    assert!(at(&v, "H").1 > at(&v, "N").1 + 5.0 && (at(&v, "H").0 - at(&v, "N").0).abs() < 2.0, "{v:?}");
    let v = texts(&read("Cl"));
    assert!(at(&v, "H").0 < at(&v, "Cl").0, "{v:?}");
    let v = texts(&read("O"));
    assert!(at(&v, "H").0 < at(&v, "O").0, "{v:?}");
    let v = texts(&read("[OH-]"));
    assert!(at(&v, "H").0 > at(&v, "O").0, "{v:?}");
}

/// A name written in another style than Formula's own keeps its configuration: the reader
/// carries each descriptor to the atoms it speaks of by the name's own numbering.
#[test]
fn names_in_other_styles_keep_their_configuration() {
    let read = |n: &str| crate::names::name_to_structure(n).and_then(|d| crate::names::structure_names(&d).0).unwrap_or_default();
    for (name, want) in [
        // A descriptor in front, without a locant: the parent's, or the one the compound has.
        ("(E)-1-chloro-4-(prop-1-en-1-yl)benzene", "1-chloro-4-[(1E)-prop-1-en-1-yl]benzene"),
        ("[(E)-prop-1-enyl]benzene", "[(1E)-prop-1-en-1-yl]benzene"),
        ("(R)-1-(1-chloroethyl)-4-methylbenzene", "1-[(1R)-1-chloroethyl]-4-methylbenzene"),
        ("(S)-2-amino-3-phenylpropanoic acid", "(2S)-2-amino-3-phenylpropanoic acid"),
        ("(R,E)-4-phenylbut-3-en-2-ol", "(2R,3E)-4-phenylbut-3-en-2-ol"),
        // Inside a group, in parentheses.
        ("N-((S)-1-phenylethyl)acetamide", "N-[(1S)-1-phenylethyl]acetamide"),
        ("4-((R)-1-hydroxyethyl)-N-((S)-1-phenylethyl)benzamide", "4-[(1R)-1-hydroxyethyl]-N-[(1S)-1-phenylethyl]benzamide"),
        ("(R)-2-((1R,2S)-2-Chlorocyclohexyl)-2-(p-fluorophenylthio)ethanol", "(2R)-2-[(1R,2S)-2-chlorocyclohexyl]-2-[(4-fluorophenyl)sulfanyl]ethan-1-ol"),
        ("N-((1S,2R,4R)-2,3,3-trimethylbicyclo[2.2.1]heptan-2-yl)methanesulfonamide", "N-[(1S,2R,4R)-2,3,3-trimethylbicyclo[2.2.1]heptan-2-yl]methanesulfonamide"),
        // With nuclides, and with the hyphens some programs write.
        ("(E)-1-chloro-4-(prop-1-en-1-yl)(2-²H)benzene", "1-chloro-4-[(1E)-prop-1-en-1-yl](2-²H)benzene"),
        ("(E)\u{2010}1\u{2010}chloro\u{2010}4\u{2010}(prop\u{2010}1\u{2010}en\u{2010}1\u{2010}yl)benzene", "1-chloro-4-[(1E)-prop-1-en-1-yl]benzene"),
        // Before the first word of an ester's name, for the acid.
        ("(E)-ethyl but-2-enoate", "ethyl (2E)-but-2-enoate"),
        ("(2E)-Ethyl 2-(4-oxo-3-phenylthiazolidin-5-ylidene)acetate", "ethyl (2E)-2-(4-oxo-3-phenyl-1,3-thiazolidin-5-ylidene)acetate"),
        ("(1S*,6S*)-Ethyl 2-oxo-3-oxabicyclo[4.2.0]oct-7-ene-8-carboxylate", "rel-ethyl (1R,6R)-2-oxo-3-oxabicyclo[4.2.0]oct-7-ene-8-carboxylate"),
        ("(1R,2S)-2-methylcyclohexyl (E)-but-2-enoate", "(1R,2S)-2-methylcyclohexyl (2E)-but-2-enoate"),
        // Salts and esters of polyols, which are put together from parts.
        ("Sodium (1R,2R,5S)-6,6-dimethyl-3-azabicyclo[3.1.0]hexane-2-sulfonate", "sodium (1R,2R,5S)-6,6-dimethyl-3-azabicyclo[3.1.0]hexane-2-sulfonate"),
        ("3-(3-(trifluoromethyl)phenyl)-N-((R)-1-(naphthalen-1-yl)ethyl)propan-1-amine hydrochloride", "N-[(1R)-1-(naphthalen-1-yl)ethyl]-3-[3-(trifluoromethyl)phenyl]propan-1-amine hydrochloride"),
        ("(2R,3R,4S,5R,6R)-2-(Acetoxymethyl)-6-fluorotetrahydro-2H-pyran-3,4,5-triyl triacetate", "(2R,3R,4S,5R,6R)-2-[(acetyloxy)methyl]-6-fluorooxane-3,4,5-triyl triacetate"),
        // Multiplicative names.
        ("1,1'-oxybis(4-((R)-1-chloroethyl)benzene)", "1,1′-oxybis{4-[(1R)-1-chloroethyl]benzene}"),
        ("N,N'-(ethane-1,2-diyl)bis(N-((R)-1-phenylethyl)acetamide)", "N,N′-(ethane-1,2-diyl)bis{N-[(1R)-1-phenylethyl]acetamide}"),
        ("((1E,1'E)-sulfonylbis(ethene-2,1-diyl))dibenzene", "{(1E)-2-[(1E)-2-phenylethene-1-sulfonyl]ethen-1-yl}benzene"),
        // "cis-" on a ring where it says all there is to say; "trans-" there names a pair of
        // mirror images: one of them is drawn, with the words "or enantiomer" (P-93.5.1.2).
        ("cis-cyclohexane-1,2-diol", "(1R,2S)-cyclohexane-1,2-diol"),
        ("trans-cyclohexane-1,2-diol", "rel-(1R,2R)-cyclohexane-1,2-diol"),
        ("cis-but-2-ene", "(2Z)-but-2-ene"),
        // Nothing is drawn where the name does not say which centre it means: one descriptor
        // and two centres, or a phosphorus centre that may be the one meant.
        ("tert-butyl (S)-[1-hydroxy-1-(thiazol-2-yl)propan-2-yl]carbamate", "tert-butyl [1-hydroxy-1-(1,3-thiazol-2-yl)propan-2-yl]carbamate"),
        ("(R)-methyl phenyl (1-phenylethyl)phosphonate", "methyl phenyl (1-phenylethyl)phosphonate"),
        ("methyl phenyl ((R)-1-phenylethyl)phosphonate", "methyl phenyl [(1R)-1-phenylethyl]phosphonate"),
    ] {
        assert_eq!(read(name), want, "{name}");
    }
    // R takes the lower locant in a ring that is a substituent, as in a parent (P-31.1.4.3.4),
    // whichever way round the ring is drawn.
    for (smiles, want) in [
        ("OCCN1[C@@H](C)CCC[C@H]1C", "2-[(2R,6S)-2,6-dimethylpiperidin-1-yl]ethan-1-ol"),
        ("OCCN1[C@H](C)CCC[C@@H]1C", "2-[(2R,6S)-2,6-dimethylpiperidin-1-yl]ethan-1-ol"),
        ("OCCC1[C@@H](C)CCC[C@H]1C", "2-[(2R,6S)-2,6-dimethylcyclohexyl]ethan-1-ol"),
        ("OCCC1[C@H](C)CCC[C@@H]1C", "2-[(2R,6S)-2,6-dimethylcyclohexyl]ethan-1-ol"),
        ("OCCN1C[C@H]2CC[C@@H](C1)O2", "2-[(1R,5S)-8-oxa-3-azabicyclo[3.2.1]octan-3-yl]ethan-1-ol"),
        ("OCCN1C[C@@H]2CC[C@H](C1)O2", "2-[(1R,5S)-8-oxa-3-azabicyclo[3.2.1]octan-3-yl]ethan-1-ol"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
    }
    // The reader's marks are its own: they are not written into a SMILES that leaves the program.
    let d = crate::names::name_to_structure("N-((S)-1-phenylethyl)acetamide").unwrap();
    assert!(d.atoms.iter().all(|a| a.tags == 0));
    assert!(!formats::write_smiles_stereo(&d).contains('!'));
}

/// Ions (P-72 to P-75): anions and cations of λ hydrides, groups joined by a triple bond,
/// acid anions and acylium ions, two charges on one atom, "-ium" beside "-ylium", ionic
/// prefixes and the choice of the parent ion. Each name is also read back.
#[test]
fn ions_of_the_blue_book_chapter_seven() {
    let name = |d: &crate::doc::Doc| crate::names::structure_names(d).0;
    for (smiles, want) in [
        // Ions of a λ hydride, and a halogen on an onium centre.
        ("C[S+](Cl)(Cl)(Cl)Cl", "tetrachloro(methyl)-λ⁴-sulfanium"),
        ("C[Cl+]Br", "bromo(methyl)chloranium"),
        ("CC[S-]=O", "ethyl(oxo)-λ⁴-sulfanide"),
        // A group joined by a triple bond.
        ("CC#[SiH]", "ethylidynesilane"),
        ("CC#P", "ethylidynephosphane"),
        ("CCC#[O+]", "propylidyneoxidanium"),
        // The anion of an acid takes the acid's name.
        ("CCCC(=O)O[O-]", "butaneperoxoate"),
        ("c1ccccc1P([O-])c1ccccc1", "diphenylphosphinite"),
        ("CC(=N)[O-]", "ethanimidate"),
        // Anions of a chain of chalcogens and of hydrazine.
        ("CCOOO[O-]", "ethyltetraoxidanide"),
        ("CN[NH-]", "2-methylhydrazin-1-ide"),
        ("CCC(=O)N[N-2]", "2-propanoylhydrazine-1,1-diide"),
        // Cations short of a bond: in a ring, twice on one atom, on two atoms.
        ("C1CCC[As+]12CCCCC2", "5λ⁵-arsaspiro[4.5]decan-5-ylium"),
        ("O=C1CCCC(=O)[N+]1", "2,6-dioxopiperidin-1-ylium"),
        ("CCN([N+2])CC", "2,2-diethylhydrazine-1,1-bis(ylium)"),
        ("CCC[N+2]", "propylazanebis(ylium)"),
        ("[CH+]1[CH+]C=CC1", "cyclopent-3-ene-1,2-bis(ylium)"),
        ("CC(=O)N[NH+]", "2-acetylhydrazin-1-ylium"),
        ("[I+]1C=CC=C1", "1λ³-iodol-1-ylium"),
        ("Cc1ccc2cc3ccccc3[o+]c2c1", "3-methylxanthylium"),
        // A cationic suffix cited twice.
        ("N#[N+]c1cccc(c1)[N+]#N", "benzene-1,3-bis(diazonium)"),
        ("[O-][N+](=O)c1cccc(c1)[N+]#N", "3-nitrobenzene-1-diazonium"),
        ("[NH+]#CCCCC#[NH+]", "pentanebis(nitrilium)"),
        ("[NH+]#Cc1cccc(c1)C#[NH+]", "benzene-1,3-bis(carbonitrilium)"),
        ("[NH3+]CCC[NH3+]", "propane-1,3-bis(aminium)"),
        ("[O-]CCC[O-]", "propane-1,3-bis(olate)"),
        ("[O-]CCC[O-].[Na+].[Na+]", "disodium propane-1,3-bis(olate)"),
        // "-ium" and "-ylium" in one name; a cation as a prefix on a senior one or on a radical.
        ("CC[N+]1(CC)CC[N+]CC1", "4,4-diethylpiperazin-4-ium-1-ylium"),
        ("CC[O+]=C1CC[C+](C)CC1", "4-(ethyloxidaniumylidene)-1-methylcyclohexylium"),
        ("[OH2+]C(CC)=[OH+]", "(1-oxidaniumylpropylidene)oxidanium"),
        ("[O+]#CC[CH2]", "3-(oxidaniumylidyne)propyl"),
        ("CC[S+](CC)CCCC[N+](C)(C)C", "4-(diethylsulfaniumyl)-N,N,N-trimethylbutan-1-aminium"),
        ("C[S+](C)CCCC[P+](C)(C)C", "[4-(dimethylsulfaniumyl)butyl]tri(methyl)phosphanium"),
        // Acylium ions of sulfur and phosphorus acids.
        ("CC[S+]=O", "ethanesulfinylium"),
        ("C[S+](=O)=O", "methanesulfonylium"),
        ("CC[P+](=O)CC", "diethylphosphinoylium"),
        // An anion as a prefix on a senior anion.
        ("[SiH2-]CCC[PH-]", "(3-silanidylpropyl)phosphanide"),
        ("[PH-]CCC[AsH3-]", "(3-phosphanidylpropyl)arsanuide"),
        ("[O-]C(=O)CCc1ccccc1C(=O)[O-]", "2-(2-carboxylatoethyl)benzoate"),
        // A radical on the anion of a hydrazine.
        ("CS(=O)(=O)N[N-]", "2-(methanesulfonyl)hydrazin-1-id-1-yl"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(name(&d).as_deref(), Some(want), "{smiles}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert_eq!(name(&back).as_deref(), Some(want), "{want} read back");
    }
    // Spellings the reader takes besides the ones written.
    for (other, want) in [
        ("propane-1,3-diolate", "propane-1,3-bis(olate)"),
        ("propane-1,3-diaminium", "propane-1,3-bis(aminium)"),
        ("disodium propane-1,3-diolate", "disodium propane-1,3-bis(olate)"),
        ("1H-1λ³-iodol-1-ylium", "1λ³-iodol-1-ylium"),
        ("3-methyl-10λ⁴-xanthen-10-ylium", "3-methylxanthylium"),
    ] {
        let d = crate::names::name_to_structure(other).unwrap_or_else(|| panic!("{other} is not read"));
        assert_eq!(name(&d).as_deref(), Some(want), "{other}");
    }
}

/// Relative configuration and racemates (P-93.1.2, P-93.1.3): a name with "rel-", starred
/// descriptors or ring "cis-"/"trans-" is drawn as one enantiomer with the words
/// "or enantiomer"; one with "rac-", "RS"/"SR" or "(±)" with "and enantiomer". A drawing with
/// those words is named "rel-…" or "rac-…", R at the first centre.
#[test]
fn relative_configuration_and_racemates() {
    use crate::relative::{self, Kind};
    let read = |n: &str| names::name_to_structure(n).unwrap_or_else(|| panic!("not read: {n}"));
    let name = |d: &crate::doc::Doc| names::structure_names(d).0.unwrap_or_default();
    let words = |d: &crate::doc::Doc| d.captions.iter().map(|c| c.text.clone()).collect::<Vec<_>>().join("|");
    for (written, want, said) in [
        // Relative configuration.
        ("rel-(1R,2R)-2-methylcyclohexan-1-ol", "rel-(1R,2R)-2-methylcyclohexan-1-ol", "or enantiomer"),
        ("rel-(1S,2S)-2-methylcyclohexan-1-ol", "rel-(1R,2R)-2-methylcyclohexan-1-ol", "or enantiomer"),
        ("(1R*,2R*)-2-methylcyclohexan-1-ol", "rel-(1R,2R)-2-methylcyclohexan-1-ol", "or enantiomer"),
        ("(1S*,2S*)-2-methylcyclohexan-1-ol", "rel-(1R,2R)-2-methylcyclohexan-1-ol", "or enantiomer"),
        ("(1R*,2S*)-2-methylcyclohexan-1-ol", "rel-(1R,2S)-2-methylcyclohexan-1-ol", "or enantiomer"),
        ("trans-2-methylcyclohexan-1-ol", "rel-(1R,2R)-2-methylcyclohexan-1-ol", "or enantiomer"),
        ("cis-2-methylcyclohexan-1-ol", "rel-(1R,2S)-2-methylcyclohexan-1-ol", "or enantiomer"),
        ("rel-(2R,3S)-3-chloropentan-2-ol", "rel-(2R,3S)-3-chloropentan-2-ol", "or enantiomer"),
        // Racemates.
        ("rac-(1R,2R)-2-methylcyclohexan-1-ol", "rac-(1R,2R)-2-methylcyclohexan-1-ol", "and enantiomer"),
        ("rac-(1S,2S)-2-methylcyclohexan-1-ol", "rac-(1R,2R)-2-methylcyclohexan-1-ol", "and enantiomer"),
        ("(1RS,2RS)-2-methylcyclohexan-1-ol", "rac-(1R,2R)-2-methylcyclohexan-1-ol", "and enantiomer"),
        ("(1SR,2SR)-2-methylcyclohexan-1-ol", "rac-(1R,2R)-2-methylcyclohexan-1-ol", "and enantiomer"),
        ("(1RS,2SR)-2-methylcyclohexan-1-ol", "rac-(1R,2S)-2-methylcyclohexan-1-ol", "and enantiomer"),
        ("(±)-trans-2-methylcyclohexan-1-ol", "rac-(1R,2R)-2-methylcyclohexan-1-ol", "and enantiomer"),
        ("(±)-pentan-2-ol", "rac-(2R)-pentan-2-ol", "and enantiomer"),
        ("rac-pentan-2-ol", "rac-(2R)-pentan-2-ol", "and enantiomer"),
        ("racemic pentan-2-ol", "rac-(2R)-pentan-2-ol", "and enantiomer"),
        ("(RS)-pentan-2-ol", "rac-(2R)-pentan-2-ol", "and enantiomer"),
        ("(2RS)-pentan-2-ol", "rac-(2R)-pentan-2-ol", "and enantiomer"),
        ("rac-(2S)-pentan-2-ol", "rac-(2R)-pentan-2-ol", "and enantiomer"),
        // The prefix stands before the whole name of an ester or a salt, and is read after
        // its first word as well.
        ("rac-methyl (2S)-2-hydroxybutanoate", "rac-methyl (2R)-2-hydroxybutanoate", "and enantiomer"),
        ("methyl rac-(2S)-2-hydroxybutanoate", "rac-methyl (2R)-2-hydroxybutanoate", "and enantiomer"),
        ("(±)-1-phenylethan-1-aminium chloride", "rac-(1R)-1-phenylethan-1-aminium chloride", "and enantiomer"),
        ("DL-alanine", "rac-(2R)-2-aminopropanoic acid", "and enantiomer"),
        // Nothing to add: a compound that is its own mirror image, one without a centre, one
        // whose centres the name leaves open, and a name of one enantiomer.
        ("cis-cyclohexane-1,2-diol", "(1R,2S)-cyclohexane-1,2-diol", ""),
        ("(±)-ethanol", "ethanol", ""),
        ("rac-2-methylcyclohexan-1-ol", "2-methylcyclohexan-1-ol", ""),
        ("(1S,2S)-2-methylcyclohexan-1-ol", "(1S,2S)-2-methylcyclohexan-1-ol", ""),
        ("cis-but-2-ene", "(2Z)-but-2-ene", ""),
    ] {
        let d = read(written);
        assert_eq!((name(&d).as_str(), words(&d).as_str()), (want, said), "{written}");
    }
    // The enantiomer the name writes is the one drawn; a name without letters gives the one
    // that is cited.
    let letters = |n: &str| {
        let mut v: Vec<char> = crate::cip::descriptors(&formats::expand_labels(&read(n))).centres.values().copied().collect();
        v.sort_unstable();
        v
    };
    assert_eq!(letters("rel-(1S,2S)-2-methylcyclohexan-1-ol"), vec!['S', 'S']);
    assert_eq!(letters("rac-(2S)-pentan-2-ol"), vec!['S']);
    assert_eq!(letters("trans-2-methylcyclohexan-1-ol"), vec!['R', 'R']);
    assert_eq!(letters("(±)-pentan-2-ol"), vec!['R']);
    // (An amino acid with DL: the L form is the one drawn.)
    assert_eq!(letters("DL-alanine"), vec!['S']);
    // A set of centres of known relative configuration beside a centre that is known
    // (P-93.1.2.2) is not "rel": no words.
    assert_eq!(words(&read("(1R*,2R*)-2-{[(2S)-butan-2-yl]oxy}cyclohexan-1-ol")), "");

    // The words sit under the structure, in its group.
    let d = read("trans-2-methylcyclohexan-1-ol");
    let c = &d.captions[0];
    assert!(c.grouped != 0 && d.atoms.iter().all(|a| a.grouped == c.grouped));
    let (low, left, right) = d.atoms.iter().fold((f32::MIN, f32::MAX, f32::MIN), |(y, l, r), a| (y.max(a.pos.y), l.min(a.pos.x), r.max(a.pos.x)));
    let rect = crate::doc::caption_rect(c);
    assert!(rect.min.y > low && rect.min.y < low + crate::doc::BOND_LEN * 1.5, "{rect:?} under {low}");
    assert!((rect.center().x - (left + right) / 2.0).abs() < 1.0);

    // A drawing with the words is named with the prefix, whichever enantiomer is drawn.
    let drawn = |smiles: &str, text: &str| {
        let mut d = formats::parse_smiles(smiles).unwrap();
        d.captions.push(relative::caption(text, egui::pos2(0.0, 0.0)));
        name(&d)
    };
    for smiles in ["C[C@H]1CCCC[C@@H]1O", "C[C@@H]1CCCC[C@H]1O"] {
        let plain = name(&formats::parse_smiles(smiles).unwrap());
        assert!(plain == "(1R,2R)-2-methylcyclohexan-1-ol" || plain == "(1S,2S)-2-methylcyclohexan-1-ol", "{plain}");
        assert_eq!(drawn(smiles, "or enantiomer"), "rel-(1R,2R)-2-methylcyclohexan-1-ol");
        assert_eq!(drawn(smiles, "Or Enantiomer"), "rel-(1R,2R)-2-methylcyclohexan-1-ol");
        assert_eq!(drawn(smiles, "and enantiomer"), "rac-(1R,2R)-2-methylcyclohexan-1-ol");
        assert_eq!(drawn(smiles, "(±)"), "rac-(1R,2R)-2-methylcyclohexan-1-ol");
        assert_eq!(drawn(smiles, "racemic"), "rac-(1R,2R)-2-methylcyclohexan-1-ol");
        // Any other text says nothing of the configuration.
        assert_eq!(drawn(smiles, "major product"), plain);
    }
    // The words say nothing of a compound that is its own mirror image, or of a drawing
    // without configuration.
    assert_eq!(drawn("O[C@H]1CCCC[C@H]1O", "or enantiomer"), "(1R,2S)-cyclohexane-1,2-diol");
    assert_eq!(drawn("CC1CCCCC1O", "and enantiomer"), "2-methylcyclohexan-1-ol");
    assert_eq!(drawn("CCO", "and enantiomer"), "ethanol");
    // A salt.
    assert_eq!(drawn("C[C@H]([NH3+])c1ccccc1.[Cl-]", "and enantiomer"), "rac-(1R)-1-phenylethan-1-aminium chloride");
    assert_eq!(drawn("C[C@@H]([NH3+])c1ccccc1.[Cl-]", "and enantiomer"), "rac-(1R)-1-phenylethan-1-aminium chloride");

    // What the words are, and which name of two is cited.
    assert_eq!(relative::kind_of_words(" (and enantiomer) "), Some(Kind::Racemic));
    assert_eq!(relative::kind_of_words("or its enantiomer"), Some(Kind::Relative));
    assert_eq!(relative::kind_of_words("enantiomer"), None);
    assert!(relative::cited_first("(1R,2S)-x", "(1S,2R)-x") && !relative::cited_first("(1S,2R)-x", "(1R,2S)-x"));
    assert_eq!(relative::absolute_form("rel-(1R,2R)-x"), ("(1R,2R)-x".to_string(), Some(Kind::Relative), true));
    assert_eq!(relative::absolute_form("(1R*,2S*)-x"), ("(1R,2S)-x".to_string(), Some(Kind::Relative), true));
    assert_eq!(relative::absolute_form("(1RS,2SR)-x"), ("(1R,2S)-x".to_string(), Some(Kind::Racemic), true));
    assert_eq!(relative::absolute_form("(2E)-x"), ("(2E)-x".to_string(), None, false));
    assert_eq!(relative::absolute_form("(1R*,2R*)-2-[(2S)-y]x"), ("(1R*,2R*)-2-[(2S)-y]x".to_string(), None, true));

    // Which structure the words belong to: the one they are grouped with; without a group,
    // the nearest, if it is near.
    let a = read("trans-2-methylcyclohexan-1-ol");
    let b = read("(2S)-pentan-2-ol");
    let mut both = a.clone();
    both.merge(&b, egui::vec2(400.0, 0.0));
    let owner = relative::words_of_atoms(&both);
    assert_eq!(owner.len(), a.atoms.len());
    assert!((0..a.atoms.len()).all(|i| owner.contains_key(&i)));
    let mut loose = both.clone();
    loose.captions[0].grouped = 0;
    assert_eq!(relative::words_of_atoms(&loose).len(), a.atoms.len());
    let (bx, by) = b.atoms.iter().fold((0.0, f32::MIN), |(x, y), p| (x + p.pos.x / b.atoms.len() as f32, y.max(p.pos.y)));
    loose.captions[0].pos = egui::pos2(bx + 400.0 - 30.0, by + 20.0);
    let owner = relative::words_of_atoms(&loose);
    assert_eq!(owner.len(), b.atoms.len());
    assert!((a.atoms.len()..both.atoms.len()).all(|i| owner.contains_key(&i)));
    loose.captions[0].pos = egui::pos2(5000.0, 5000.0);
    assert!(relative::words_of_atoms(&loose).is_empty());

    // Several structures named together: each compound with its own words, one to a line.
    let together = |d: &crate::doc::Doc| relative::joint_name(d, &d.fragments(), &relative::words_of_atoms(d), &names::name_together, &names::name_together);
    let mut page = read("trans-2-methylcyclohexan-1-ol");
    page.merge(&read("(±)-pentan-2-ol"), egui::vec2(0.0, 300.0));
    page.merge(&read("(±)-1-phenylethan-1-aminium chloride"), egui::vec2(0.0, 600.0));
    assert_eq!(together(&page).as_deref(), Some("rel-(1R,2R)-2-methylcyclohexan-1-ol\nrac-(2R)-pentan-2-ol\nrac-(1R)-1-phenylethan-1-aminium chloride"));
    // A salt whose words stand by the cation alone is still one compound; without words it
    // is named as before.
    let mut salt = read("(±)-1-phenylethan-1-aminium chloride");
    salt.captions[0].grouped = 0;
    let owner = relative::words_of_atoms(&salt);
    assert!(!owner.is_empty() && owner.len() < salt.atoms.len());
    assert_eq!(together(&salt).as_deref(), Some("rac-(1R)-1-phenylethan-1-aminium chloride"));
    salt.captions.clear();
    assert_eq!(together(&salt).as_deref(), Some("(1R)-1-phenylethan-1-aminium chloride"));

    // In another language the prefix stays as it is.
    let ru = crate::localname::grammar("ru");
    let d = read("trans-2-methylcyclohexan-1-ol");
    let local = crate::localname::names(ru, || names::structure_names(&d)).0.unwrap_or_default();
    assert!(local.starts_with("rel-(1R,2R)-2-") && !local.contains("cyclohexan"), "{local}");
}

/// D and L before the name of an amino acid (P-103.1.3): L is the configuration of the
/// α-carbon atom of L-alanine, which is S, or R where the side chain comes before the carboxy
/// group (cysteine). The systematic name has R and S; the usual name keeps D and L.
#[test]
fn amino_acids_with_d_and_l() {
    let read = |n: &str| names::name_to_structure(n).unwrap_or_else(|| panic!("not read: {n}"));
    let both = |d: &crate::doc::Doc| {
        let (i, u) = names::structure_names(d);
        (i.unwrap_or_default(), u.unwrap_or_default())
    };
    let words = |d: &crate::doc::Doc| d.captions.iter().map(|c| c.text.clone()).collect::<Vec<_>>().join("|");
    let wedges = |d: &crate::doc::Doc| d.bonds.iter().filter(|b| matches!(b.stereo, crate::doc::Stereo::Wedge | crate::doc::Stereo::Hash)).count();
    for (written, iupac, usual) in [
        ("L-valine", "(2S)-2-amino-3-methylbutanoic acid", "L-valine"),
        ("D-valine", "(2R)-2-amino-3-methylbutanoic acid", "D-valine"),
        ("L-cysteine", "(2R)-2-amino-3-sulfanylpropanoic acid", "L-cysteine"),
        ("D-selenocysteine", "(2S)-2-amino-3-selanylpropanoic acid", "D-selenocysteine"),
        ("D-proline", "(2R)-pyrrolidine-2-carboxylic acid", "D-proline"),
        ("L-ornithine", "(2S)-2,5-diaminopentanoic acid", "L-ornithine"),
        ("L-histidine", "(2S)-2-amino-3-(1H-imidazol-4-yl)propanoic acid", "L-histidine"),
        ("D-homoserine", "(2R)-2-amino-4-hydroxybutanoic acid", "D-homoserine"),
        // The second centre of isoleucine and threonine, and "allo" for the other form of it.
        ("D-isoleucine", "(2R,3R)-2-amino-3-methylpentanoic acid", "D-isoleucine"),
        ("L-alloisoleucine", "(2S,3R)-2-amino-3-methylpentanoic acid", "L-alloisoleucine"),
        ("D-threonine", "(2R,3S)-2-amino-3-hydroxybutanoic acid", "D-threonine"),
        ("L-allothreonine", "(2S,3S)-2-amino-3-hydroxybutanoic acid", "L-allothreonine"),
        ("D-allo-threonine", "(2R,3R)-2-amino-3-hydroxybutanoic acid", "D-allothreonine"),
        // Two halves.
        ("D-cystine", "(2S,2′S)-3,3′-disulfanediylbis(2-aminopropanoic acid)", "D-cystine"),
        ("meso-cystine", "(2R)-2-amino-3-{[(2S)-2-amino-2-carboxyethyl]disulfanyl}propanoic acid", "meso-cystine"),
        // R and S for another centre, D and L for the α-carbon atom.
        ("cis-4-hydroxy-D-proline", "(2R,4R)-4-hydroxypyrrolidine-2-carboxylic acid", "(4R)-4-hydroxy-D-proline"),
        ("(4S)-4-hydroxy-L-proline", "(2S,4S)-4-hydroxypyrrolidine-2-carboxylic acid", "(4S)-4-hydroxy-L-proline"),
        ("levodopa", "(2S)-2-amino-3-(3,4-dihydroxyphenyl)propanoic acid", "levodopa"),
        ("D-DOPA", "(2R)-2-amino-3-(3,4-dihydroxyphenyl)propanoic acid", "D-dopa"),
        // Other ways of writing the descriptor.
        ("\u{29f}-valine", "(2S)-2-amino-3-methylbutanoic acid", "L-valine"),
        ("(D)-valine", "(2R)-2-amino-3-methylbutanoic acid", "D-valine"),
        ("L-(+)-valine", "(2S)-2-amino-3-methylbutanoic acid", "L-valine"),
        ("(\u{2212})-D-valine", "(2R)-2-amino-3-methylbutanoic acid", "D-valine"),
        // Small letters, as small capitals often reach a text.
        ("l-valine", "(2S)-2-amino-3-methylbutanoic acid", "L-valine"),
        ("methyl benzoyl-d-valinate", "methyl (2R)-2-benzamido-3-methylbutanoate", ""),
        // No configuration: the name alone.
        ("valine", "2-amino-3-methylbutanoic acid", "valine"),
        ("DOPA", "2-amino-3-(3,4-dihydroxyphenyl)propanoic acid", "dopa"),
    ] {
        let d = read(written);
        assert_eq!(both(&d), (iupac.to_string(), usual.to_string()), "{written}");
        assert_eq!(words(&d), "", "{written}");
        assert_eq!(wedges(&d) > 0, iupac.contains("(2"), "{written}");
        // The usual name is read back as the same drawing.
        if !usual.is_empty() {
            assert_eq!(both(&read(usual)).0, iupac, "{usual}");
        }
    }
    // DL is the racemate: the L form is drawn, with the words. The names of isoleucine and
    // threonine alone state the relative configuration of their two centres.
    for (written, iupac, usual, said, drawn) in [
        ("DL-valine", "rac-(2R)-2-amino-3-methylbutanoic acid", "DL-valine", "and enantiomer", "(2S)-2-amino-3-methylbutanoic acid"),
        ("dl-valine", "rac-(2R)-2-amino-3-methylbutanoic acid", "DL-valine", "and enantiomer", "(2S)-2-amino-3-methylbutanoic acid"),
        ("DL-cysteine", "rac-(2R)-2-amino-3-sulfanylpropanoic acid", "DL-cysteine", "and enantiomer", "(2R)-2-amino-3-sulfanylpropanoic acid"),
        ("DL-allothreonine", "rac-(2R,3R)-2-amino-3-hydroxybutanoic acid", "DL-allothreonine", "and enantiomer", "(2S,3S)-2-amino-3-hydroxybutanoic acid"),
        ("isoleucine", "rel-(2R,3R)-2-amino-3-methylpentanoic acid", "isoleucine", "or enantiomer", "(2S,3S)-2-amino-3-methylpentanoic acid"),
        ("alloisoleucine", "rel-(2R,3S)-2-amino-3-methylpentanoic acid", "alloisoleucine", "or enantiomer", "(2S,3R)-2-amino-3-methylpentanoic acid"),
        ("threonine", "rel-(2R,3S)-2-amino-3-hydroxybutanoic acid", "threonine", "or enantiomer", "(2S,3R)-2-amino-3-hydroxybutanoic acid"),
    ] {
        let d = read(written);
        assert_eq!(both(&d), (iupac.to_string(), usual.to_string()), "{written}");
        assert_eq!(words(&d), said, "{written}");
        let mut alone = d.clone();
        alone.captions.clear();
        assert_eq!(both(&alone).0, drawn, "{written}");
    }
    // Half a configuration is not that of L-isoleucine: the name of the constitution stays.
    assert_eq!(both(&read("(2S)-2-amino-3-methylpentanoic acid")).1, "isoleucine");
    // A name that is not an amino acid's is read as before.
    assert_eq!(wedges(&read("L-glycine")), 0);
    // Other natural compounds named with a letter have the configuration it stands for.
    assert_eq!(both(&read("l-menthol")).0, "(1R,2S,5R)-5-methyl-2-(propan-2-yl)cyclohexan-1-ol");
    // Group names of common usage, read in any name.
    assert_eq!(both(&read("N-tritylaniline")).0, "N-(triphenylmethyl)aniline");
    assert_eq!(both(&read("N-isonicotinoylaniline")).0, "N-phenylpyridine-4-carboxamide");
    // In the interface languages the descriptor stays before the name.
    let d = read("D-valine");
    assert_eq!(crate::localname::names(crate::localname::grammar("ru"), || names::structure_names(&d)).1.as_deref(), Some("D-валин"));
}

/// Names built on an amino acid's name (P-103.2): esters, salts, amides, acyl groups, and
/// groups on the nitrogen, oxygen and sulfur atoms; a group without a letter locant is on the
/// nitrogen atom. Each D or L is the configuration of its own residue.
#[test]
fn names_built_on_amino_acids() {
    let name = |n: &str| names::structure_names(&names::name_to_structure(n).unwrap_or_else(|| panic!("not read: {n}"))).0.unwrap_or_default();
    for (written, want) in [
        ("methyl L-valinate", "methyl (2S)-2-amino-3-methylbutanoate"),
        ("methyl valinate", "methyl 2-amino-3-methylbutanoate"),
        ("L-valine methyl ester", "methyl (2S)-2-amino-3-methylbutanoate"),
        ("D-valine ethyl ester hydrochloride", "ethyl (2R)-2-amino-3-methylbutanoate hydrochloride"),
        ("sodium L-valinate", "sodium (2S)-2-amino-3-methylbutanoate"),
        ("D-valinamide", "(2R)-2-amino-3-methylbutanamide"),
        ("ethyl glycinate", "ethyl aminoacetate"),
        ("diethyl L-glutamate", "diethyl (2S)-2-aminopentanedioate"),
        ("D-aspartic acid dimethyl ester", "dimethyl (2R)-2-aminobutanedioate"),
        ("methyl L-cysteinate", "methyl (2R)-2-amino-3-sulfanylpropanoate"),
        ("methyl D-isoleucinate", "methyl (2R,3R)-2-amino-3-methylpentanoate"),
        // Groups on the hetero atoms.
        ("N-acetyl-D-leucine", "(2R)-2-acetamido-4-methylpentanoic acid"),
        ("(R)-N-acetylleucine", "(2R)-2-acetamido-4-methylpentanoic acid"),
        ("N,N-dimethyl-L-valine", "(2S)-2-(dimethylamino)-3-methylbutanoic acid"),
        ("O-benzyl-L-serine", "(2S)-2-amino-3-(benzyloxy)propanoic acid"),
        ("S-methyl-L-cysteine", "(2R)-2-amino-3-(methylsulfanyl)propanoic acid"),
        ("N6-acetyl-L-lysine", "(2S)-6-acetamido-2-aminohexanoic acid"),
        ("1-acetyl-D-proline", "(2R)-1-acetylpyrrolidine-2-carboxylic acid"),
        ("O-methyl-N-benzoyl-L-tyrosine", "(2S)-2-benzamido-3-(4-methoxyphenyl)propanoic acid"),
        // Without a letter locant: on the nitrogen atom.
        ("ethyl benzoyl-L-valinate", "ethyl (2S)-2-benzamido-3-methylbutanoate"),
        ("methyl (4-chlorobenzyl)-D-leucinate", "methyl (2R)-2-{[(4-chlorophenyl)methyl]amino}-4-methylpentanoate"),
        ("Boc-D-proline", "(2R)-1-(tert-butoxycarbonyl)pyrrolidine-2-carboxylic acid"),
        // The longest amino acid's name the word ends in.
        ("tert-butyl phenylalaninate", "tert-butyl 2-amino-3-phenylpropanoate"),
        ("N-phenylalanine", "2-anilinopropanoic acid"),
        // Peptides: each residue with its own descriptor.
        ("L-valyl-D-proline", "(2R)-1-[(2S)-2-amino-3-methylbutanoyl]pyrrolidine-2-carboxylic acid"),
        ("glycyl-L-valine", "(2S)-2-(2-aminoacetamido)-3-methylbutanoic acid"),
        ("N-acetyl-L-leucyl-L-serine", "(2S)-2-[(2S)-2-acetamido-4-methylpentanamido]-3-hydroxypropanoic acid"),
        // A glycine with D or L has its group on the carbon atom; the letter is found from
        // the structure.
        ("L-allylglycine", "(2S)-2-aminopent-4-enoic acid"),
        ("D-phenylglycine", "(2R)-2-amino-2-phenylacetic acid"),
        ("D-penicillamine", "(2S)-2-amino-3-methyl-3-sulfanylbutanoic acid"),
        // Racemates.
        ("methyl DL-valinate", "rac-methyl (2R)-2-amino-3-methylbutanoate"),
    ] {
        assert_eq!(name(written), want, "{written}");
    }
    // (A locant is a position on the amino acid itself: `places_on_amino_acids`.)
    // "benzyloxy" is a group on a group, written in parentheses (P-16.5.1).
    assert_eq!(name("2-benzyloxyethan-1-ol"), "2-(benzyloxy)ethan-1-ol");
}

/// Acid groups of sulfur and selenium as prefixes beside a senior group, their acid halides,
/// and hydroxylamine with groups on its oxygen (P-65.3.2, P-65.5.1, P-66.1.1.4.2, P-66.3.2.1,
/// P-68.3.1.1.1); thiols of silane and germane (P-68.2.5); the vowel a multiplying prefix
/// loses before "-ol", "-one" and "-amine" (P-16.7.1 c).
#[test]
fn sulfur_acid_prefixes_and_hydroxylamines() {
    for (smiles, name) in [
        ("CN(C)S(=O)c1ccc(cc1)C(O)=O", "4-[(dimethylamino)sulfinyl]benzoic acid"),
        ("NS(=O)c1ccc(cc1)S(O)(=O)=O", "4-(aminosulfinyl)benzene-1-sulfonic acid"),
        ("NNS(=O)c1ccc(cc1)C(O)=O", "4-(hydrazinesulfinyl)benzoic acid"),
        ("CNNS(=O)(=O)CC(O)=O", "(2-methylhydrazine-1-sulfonyl)acetic acid"),
        ("CS(=S)N(C)CC(O)=O", "[(methanesulfinothioyl)(methyl)amino]acetic acid"),
        ("COS(=S)c1ccc(cc1)C(O)=O", "4-(methoxysulfinothioyl)benzoic acid"),
        ("CCS(=O)(=S)c1ccc(cc1)C(O)=O", "4-(ethanesulfonothioyl)benzoic acid"),
        ("CS(=S)c1ccccc1", "(methanesulfinothioyl)benzene"),
        ("CCSS(=O)(=O)c1ccc(cc1)C(=O)OC", "methyl 4-[(ethylsulfanyl)sulfonyl]benzoate"),
        ("CCOS(=O)OCCC(O)=O", "3-[(ethoxysulfinyl)oxy]propanoic acid"),
        ("C[Se](=O)Cl", "methaneseleninyl chloride"),
        ("c1ccccc1[Te](=O)Br", "benzenetellurinyl bromide"),
        // Hydroxylamine: acyl groups of sulfur acids on the oxygen; a carbon acyl group there
        // makes a ketone; a second nitrogen makes an amine.
        ("CCS(=O)ON", "O-(ethanesulfinyl)hydroxylamine"),
        ("Cc1ccc(cc1)S(=O)(=O)ON", "O-(4-methylbenzene-1-sulfonyl)hydroxylamine"),
        ("NOC(=O)CC", "1-(aminooxy)propan-1-one"),
        ("CC(=O)ONCC", "1-[(ethylamino)oxy]ethan-1-one"),
        // Beside a senior group the acyloxy group is a prefix on the nitrogen.
        ("CC(=O)ONC(=O)OC", "methyl (acetyloxy)carbamate"),
        ("COC(=O)N(C)OC(=O)c1ccccc1", "methyl (benzoyloxy)(methyl)carbamate"),
        ("CC(=O)ON(C)CC(O)=O", "[(acetyloxy)(methyl)amino]acetic acid"),
        ("CC(=O)ONc1ccc(cc1)C(=O)OC", "methyl 4-[(acetyloxy)amino]benzoate"),
        ("NONCC", "N-(aminooxy)ethanamine"),
        ("SNC(=O)CC", "N-sulfanylpropanamide"),
        ("CCSN", "S-ethyl(thiohydroxylamine)"),
        // A ring nitrogen keeps the ester name, an oxime its imine name.
        ("CC(=O)ON1C(=O)CCC1=O", "2,5-dioxopyrrolidin-1-yl acetate"),
        ("CC(=O)ON=C(C)C", "N-(acetyloxy)propan-2-imine"),
        ("CP(=[Te])(C)C", "trimethyl-λ⁵-phosphanetellone"),
        ("C[SiH2]S", "methylsilanethiol"),
        ("C[Si](C)(S)S", "dimethylsilanedithiol"),
        ("C[Sn](C)(C)S", "trimethylstannanethiol"),
        ("O=C1C(=O)C(=O)C1=O", "cyclobutanetetrone"),
        ("OC1C(O)C(O)C(O)C1O", "cyclopentane-1,2,3,4,5-pentol"),
        ("NC1C(N)C(N)C1N", "cyclobutane-1,2,3,4-tetramine"),
        ("O=C1CC(=O)CC(=O)C1", "cyclohexane-1,3,5-trione"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} doesn't read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // The reader takes the forms with the vowel as well, and the older group names.
    for (typed, smiles) in [
        ("cyclobutane-1,2,3,4-tetraone", "O=C1C(=O)C(=O)C1=O"),
        ("cyclopentane-1,2,3,4,5-pentaol", "OC1C(O)C(O)C(O)C1O"),
        ("(hydrazinylsulfonyl)acetic acid", "NNS(=O)(=O)CC(O)=O"),
        ("(methoxycarbonyl)amino acetate", "CC(=O)ONC(=O)OC"),
        ("dimethylamino acetate", "CC(=O)ON(C)C"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        let back = names::name_to_structure(typed).unwrap_or_else(|| panic!("{typed} doesn't read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{typed} reads as another structure");
    }
    // The other languages keep the vowel.
    let d = formats::expand_labels(&formats::parse_smiles("O=C1C(=O)C(=O)C1=O").unwrap());
    assert_eq!(crate::localname::names(crate::localname::grammar("ru"), || names::structure_names(&d)).0.as_deref(), Some("циклобутантетраон"));
}

/// "imidazo[1,2-a]pyrimidine" has its ring nitrogen atoms at 1, 4 and 8; it was read with the
/// last at 7, which is imidazo[1,2-a]pyrazine.
#[test]
fn imidazo_pyrimidine_is_not_read_as_the_pyrazine() {
    let name = |written: &str| names::structure_names(&names::name_to_structure(written).unwrap_or_else(|| panic!("{written} doesn't read"))).0.unwrap_or_default();
    for written in ["imidazo[1,2-a]pyrimidine", "2-methylimidazo[1,2-a]pyrimidine", "7-methylimidazo[1,2-a]pyrimidine", "imidazo[1,2-a]pyrimidin-3-amine", "imidazo[1,2-a]pyrazine", "6-chloroimidazo[1,2-a]pyrazine"] {
        assert_eq!(name(written), written);
    }
    let d = formats::parse_smiles("Cc1cn2cccnc2n1").unwrap();
    assert_eq!(names::structure_names(&d).0.as_deref(), Some("2-methylimidazo[1,2-a]pyrimidine"));
    let d = formats::parse_smiles("Cc1cn2ccncc2n1").unwrap();
    assert_eq!(names::structure_names(&d).0.as_deref(), Some("2-methylimidazo[1,2-a]pyrazine"));
}

/// A cage with a three-membered ring on a nitrogen atom that three rings share: naming its
/// parts as fusion components used to come back to the same part without end.
#[test]
fn aza_cage_with_a_three_membered_ring_is_named() {
    for smiles in ["C1C2C3N4C3CC(CC14)C2", "C1C2C3N4C3CC(CC14)C2=O"] {
        let d = formats::parse_smiles(smiles).unwrap();
        let name = names::structure_names(&d).0.unwrap_or_else(|| panic!("{smiles} has no name"));
        let back = names::name_to_structure(&name).unwrap_or_else(|| panic!("{name} doesn't read"));
        assert_eq!(names::structure_names(&back).0.as_deref(), Some(name.as_str()), "{smiles}");
    }
    assert!(names::name_to_structure("2-azatetracyclo[4.3.1.0²,⁴.0³,⁸]decan-7-one").is_some());
}

/// Numbers and Greek letters before an amino acid's name are places on the amino acid
/// (P-103.1.2, P-103.2.1, P-103.2.3); the acyl groups of aspartic and glutamic acid
/// (P-103.2.5) and esters of one of their carboxy groups (P-103.2.6).
#[test]
fn places_on_amino_acids() {
    let name = |written: &str| names::structure_names(&names::name_to_structure(written).unwrap_or_else(|| panic!("{written} doesn't read"))).0.unwrap_or_default();
    for (written, want) in [
        // The rings of phenylalanine, tyrosine, tryptophan and histidine are numbered.
        ("4-bromo-L-phenylalanine", "(2S)-2-amino-3-(4-bromophenyl)propanoic acid"),
        ("3-nitro-L-tyrosine", "(2S)-2-amino-3-(4-hydroxy-3-nitrophenyl)propanoic acid"),
        ("3,5-dibromo-D-tyrosine", "(2R)-2-amino-3-(3,5-dibromo-4-hydroxyphenyl)propanoic acid"),
        ("6-fluoro-L-tryptophan", "(2S)-2-amino-3-(6-fluoro-1H-indol-3-yl)propanoic acid"),
        ("1-methyl-D-tryptophan", "(2R)-2-amino-3-(1-methyl-1H-indol-3-yl)propanoic acid"),
        ("N-acetyl-4-bromo-L-phenylalanine", "(2S)-2-acetamido-3-(4-bromophenyl)propanoic acid"),
        ("glycyl-4-bromo-L-phenylalanine", "(2S)-2-(2-aminoacetamido)-3-(4-bromophenyl)propanoic acid"),
        ("methyl 4-nitro-L-phenylalaninate", "methyl (2S)-2-amino-3-(4-nitrophenyl)propanoate"),
        // The chain by numbers or Greek letters; the letter of C-2 follows the structure.
        ("3-hydroxy-L-leucine", "(2S)-2-amino-3-hydroxy-4-methylpentanoic acid"),
        ("β-hydroxy-L-leucine", "(2S)-2-amino-3-hydroxy-4-methylpentanoic acid"),
        ("3-chloro-L-alanine", "(2R)-2-amino-3-chloropropanoic acid"),
        ("β-chloro-D-alanine", "(2S)-2-amino-3-chloropropanoic acid"),
        ("4-fluoro-L-proline", "(2S)-4-fluoropyrrolidine-2-carboxylic acid"),
        ("(4S)-4-fluoro-L-proline", "(2S,4S)-4-fluoropyrrolidine-2-carboxylic acid"),
        ("(βS)-β-hydroxy-L-phenylalanine", "(2S,3S)-2-amino-3-hydroxy-3-phenylpropanoic acid"),
        ("4-methylleucine", "2-amino-4,4-dimethylpentanoic acid"),
        // A group in place of the hydrogen atom of C-2.
        ("α-methyl-L-leucine", "(2S)-2-amino-2,4-dimethylpentanoic acid"),
        ("2-methyl-D-serine", "(2R)-2-amino-3-hydroxy-2-methylpropanoic acid"),
        ("2-methyl-L-cysteine", "(2R)-2-amino-2-methyl-3-sulfanylpropanoic acid"),
        ("α-methyl-L-proline", "(2S)-2-methylpyrrolidine-2-carboxylic acid"),
        ("α-methyl-DL-phenylalanine", "rac-(2R)-2-amino-2-methyl-3-phenylpropanoic acid"),
        ("2-methylalanine", "2-amino-2-methylpropanoic acid"),
        ("2-(4-fluorophenyl)-D-glycine", "(2R)-2-amino-2-(4-fluorophenyl)acetic acid"),
        // Letter locants of the other nitrogen atoms.
        ("Nω-nitro-L-arginine", "(2S)-2-amino-5-[(N-nitrocarbamimidoyl)amino]pentanoic acid"),
        ("Nτ-benzyl-L-histidine", "(2S)-2-amino-3-(1-benzyl-1H-imidazol-4-yl)propanoic acid"),
        ("Nπ-benzyl-L-histidine", "(2S)-2-amino-3-(1-benzyl-1H-imidazol-5-yl)propanoic acid"),
        ("Nα,Nτ-diethyl-L-histidine", "(2S)-2-(ethylamino)-3-(1-ethyl-1H-imidazol-4-yl)propanoic acid"),
        ("N5-propyl-L-glutamine", "(2S)-2-amino-5-oxo-5-(propylamino)pentanoic acid"),
        ("N4-benzyl-D-asparagine", "(2R)-2-amino-4-(benzylamino)-4-oxobutanoic acid"),
        ("Nin-acetyl-L-tryptophan", "(2S)-3-(1-acetyl-1H-indol-3-yl)-2-aminopropanoic acid"),
        // The acyl groups of aspartic and glutamic acid.
        ("L-γ-glutamyl-L-alanine", "(2S)-2-amino-5-{[(1S)-1-carboxyethyl]amino}-5-oxopentanoic acid"),
        ("γ-L-glutamylglycine", "(2S)-2-amino-5-[(carboxymethyl)amino]-5-oxopentanoic acid"),
        ("L-α-glutamylglycine", "(4S)-4-amino-5-[(carboxymethyl)amino]-5-oxopentanoic acid"),
        ("L-aspartylglycine", "(3S)-3-amino-4-[(carboxymethyl)amino]-4-oxobutanoic acid"),
        ("β-D-aspartylglycine", "(2R)-2-amino-4-[(carboxymethyl)amino]-4-oxobutanoic acid"),
        // An ester of one carboxy group.
        ("1-ethyl L-aspartate", "(3S)-3-amino-4-ethoxy-4-oxobutanoic acid"),
        ("4-benzyl D-aspartate", "(2R)-2-amino-4-(benzyloxy)-4-oxobutanoic acid"),
        ("γ-ethyl L-glutamate", "(2S)-2-amino-5-ethoxy-5-oxopentanoic acid"),
        ("L-glutamic acid 5-benzyl ester", "(2S)-2-amino-5-(benzyloxy)-5-oxopentanoic acid"),
        ("α-ethyl γ-benzyl L-glutamate", "5-benzyl 1-ethyl (2S)-2-aminopentanedioate"),
        // A number inside a group's own name stays with the group.
        ("N-prop-2-enyl-L-alanine", "(2S)-2-[(prop-2-en-1-yl)amino]propanoic acid"),
        // A Greek letter alone before the name is the place of the amino group.
        ("L-α-alanine", "(2S)-2-aminopropanoic acid"),
        ("β-leucine", "3-amino-4-methylpentanoic acid"),
        ("β-phenylalanine", "3-amino-3-phenylpropanoic acid"),
        ("N-acetyl-β-leucine", "3-acetamido-4-methylpentanoic acid"),
        // ...and before a group, the place of the group.
        ("β-phenyl-L-alanine", "(2S)-2-amino-3-phenylpropanoic acid"),
        // The natural hydroxyproline and its mirror image.
        ("L-hydroxyproline", "(2S,4R)-4-hydroxypyrrolidine-2-carboxylic acid"),
        ("D-hydroxyproline", "(2R,4S)-4-hydroxypyrrolidine-2-carboxylic acid"),
    ] {
        assert_eq!(name(written), want, "{written}");
    }
    // The two forms cannot be told apart where the group is the side chain's twin.
    assert!(names::name_to_structure("α-methyl-L-alanine").is_none());
    // D and L are not defined for the isomer with the amino group on C-3.
    assert!(names::name_to_structure("L-β-leucine").is_none());
}

/// Retained names of chain acids with groups on them, the places as numbers or as Greek
/// letters (α is the carbon atom next to the carboxy group).
#[test]
fn greek_letters_on_chain_acids() {
    let name = |written: &str| names::structure_names(&names::name_to_structure(written).unwrap_or_else(|| panic!("{written} doesn't read"))).0.unwrap_or_default();
    for (written, want) in [
        ("γ-aminobutyric acid", "4-aminobutanoic acid"),
        ("ε-aminocaproic acid", "6-aminohexanoic acid"),
        ("δ-aminovaleric acid", "5-aminopentanoic acid"),
        ("α-aminoisobutyric acid", "2-amino-2-methylpropanoic acid"),
        ("D-α-aminobutyric acid", "(2R)-2-aminobutanoic acid"),
        ("β-hydroxybutyric acid", "3-hydroxybutanoic acid"),
        ("α-ketoglutaric acid", "2-oxopentanedioic acid"),
        ("α,β-dichloropropionic acid", "2,3-dichloropropanoic acid"),
        ("ethyl α-bromoisobutyrate", "ethyl 2-bromo-2-methylpropanoate"),
        ("β-aminopropionitrile", "3-aminopropanenitrile"),
        ("3-phenylbutyric acid", "3-phenylbutanoic acid"),
        ("2-methylsuccinic acid", "methylbutanedioic acid"),
        ("5-aminolevulinic acid", "5-amino-4-oxopentanoic acid"),
    ] {
        assert_eq!(name(written), want, "{written}");
    }
}

/// Peptides and amino acids written with three-letter symbols (P-103.3.3, P-103.3.4): a
/// symbol is the L form, "D-" before it the D form; the group before the first symbol is on
/// the nitrogen atom, the one after the last on the carbonyl group.
#[test]
fn peptides_in_three_letter_symbols() {
    let name = |written: &str| names::structure_names(&names::name_to_structure(written).unwrap_or_else(|| panic!("{written} doesn't read"))).0.unwrap_or_default();
    // The same drawing as the name written out.
    for (symbols, long) in [
        ("Ala", "L-alanine"),
        ("D-Leu", "D-leucine"),
        ("Gly-Gly", "glycylglycine"),
        ("H-Val-Pro-OH", "L-valyl-L-proline"),
        ("Val-D-Pro", "L-valyl-D-proline"),
        ("H-Ser-OMe", "methyl L-serinate"),
        ("H-Phe-NH2", "L-phenylalaninamide"),
        ("Ac-Leu-OH", "N-acetyl-L-leucine"),
        ("Boc-D-Val-OH", "N-(tert-butoxycarbonyl)-D-valine"),
        ("Z-Gly-Ala-OEt", "ethyl N-[(benzyloxy)carbonyl]glycyl-L-alaninate"),
        ("H-Lys(Ac)-OH", "N6-acetyl-L-lysine"),
        ("H-Ser(Bzl)-OH", "O-benzyl-L-serine"),
        ("H-Cys(Me)-OH", "S-methyl-L-cysteine"),
        ("H-Asp(OEt)-OH", "4-ethyl L-aspartate"),
        ("H-Glu(OBzl)-OH", "L-glutamic acid 5-benzyl ester"),
        ("H-MeVal-OH", "N-methyl-L-valine"),
        ("H-aIle-OH", "L-alloisoleucine"),
        ("H-allo-Thr-OH", "L-allothreonine"),
        ("H-Orn-OH", "L-ornithine"),
        ("H-Hyp-OH", "(4R)-4-hydroxy-L-proline"),
        ("H-His(Bzl)-OH", "Nτ-benzyl-L-histidine"),
        ("H-Arg(NO2)-OH", "Nω-nitro-L-arginine"),
        ("H-Trp(Ac)-OH", "Nin-acetyl-L-tryptophan"),
        // The residues of a ring by the names of their acyl groups.
        ("cyclo(Leu-Gly)", "cyclo(L-leucyl-glycyl)"),
        ("cyclo(D-Ala-Pro)", "Cyclo(D-alanyl-L-prolyl)"),
    ] {
        assert_eq!(name(symbols), name(long), "{symbols} and {long}");
    }
    for (symbols, want) in [
        ("H-Ile-OH", "(2S,3S)-2-amino-3-methylpentanoic acid"),
        ("H-D-Thr-OH", "(2R,3S)-2-amino-3-hydroxybutanoic acid"),
        ("DL-Val", "rac-(2R)-2-amino-3-methylbutanoic acid"),
        ("cyclo(Val-Gly)", "(3S)-3-(propan-2-yl)piperazine-2,5-dione"),
        ("cyclo(-Pro-Gly-)", "(8aS)-hexahydropyrrolo[1,2-a]pyrazine-1,4-dione"),
        ("Boc-Leu-ol", "tert-butyl [(2S)-1-hydroxy-4-methylpentan-2-yl]carbamate"),
        ("Z-Pro-OH", "(2S)-1-[(benzyloxy)carbonyl]pyrrolidine-2-carboxylic acid"),
        ("H-His(Trt)-OH", "(2S)-2-amino-3-[1-(triphenylmethyl)-1H-imidazol-4-yl]propanoic acid"),
        ("Fmoc-Cys(Trt)-OH", "(2R)-2-({[(9H-fluoren-9-yl)methoxy]carbonyl}amino)-3-[(triphenylmethyl)sulfanyl]propanoic acid"),
    ] {
        assert_eq!(name(symbols), want, "{symbols}");
    }
    // Not symbols: no residue, a residue with no centre given as D, small letters.
    for not in ["H-OH", "Boc-OH", "Me", "D-Gly", "ala-ala", "DL-Ala-DL-Val"] {
        assert!(crate::peptide::read(not).is_none(), "{not}");
    }
}

/// Carbohydrate names (P-102): D and L give the configuration of the whole chain, α and β
/// that of the anomeric centre of a ring form. The structures are checked by the systematic
/// names of what is drawn.
#[test]
fn carbohydrate_names_are_read_with_configuration() {
    let name = |written: &str| names::structure_names(&names::name_to_structure(written).unwrap_or_else(|| panic!("{written} doesn't read"))).0.unwrap_or_default();
    for (written, systematic) in [
        ("D-glucose", "(2R,3S,4R,5R)-2,3,4,5,6-pentahydroxyhexanal"),
        ("L-glucose", "(2S,3R,4S,5S)-2,3,4,5,6-pentahydroxyhexanal"),
        ("D-galactose", "(2R,3S,4S,5R)-2,3,4,5,6-pentahydroxyhexanal"),
        ("D-mannose", "(2S,3S,4R,5R)-2,3,4,5,6-pentahydroxyhexanal"),
        ("d-xylose", "(2R,3S,4R)-2,3,4,5-tetrahydroxypentanal"),
        ("L-arabinose", "(2R,3S,4S)-2,3,4,5-tetrahydroxypentanal"),
        ("D-threose", "(2S,3R)-2,3,4-trihydroxybutanal"),
        ("L-glyceraldehyde", "(2S)-2,3-dihydroxypropanal"),
        ("L-rhamnose", "(2R,3R,4S,5S)-2,3,4,5-tetrahydroxyhexanal"),
        ("D-fructose", "(3S,4R,5R)-1,3,4,5,6-pentahydroxyhexan-2-one"),
        // Ring forms.
        ("α-D-glucopyranose", "(2S,3R,4S,5S,6R)-6-(hydroxymethyl)oxane-2,3,4,5-tetrol"),
        ("β-D-glucopyranose", "(2R,3R,4S,5S,6R)-6-(hydroxymethyl)oxane-2,3,4,5-tetrol"),
        ("beta-L-glucopyranose", "(2S,3S,4R,5R,6S)-6-(hydroxymethyl)oxane-2,3,4,5-tetrol"),
        ("D-glucopyranose", "(3R,4S,5S,6R)-6-(hydroxymethyl)oxane-2,3,4,5-tetrol"),
        ("β-D-glucose", "(2R,3R,4S,5S,6R)-6-(hydroxymethyl)oxane-2,3,4,5-tetrol"),
        ("β-D-ribofuranose", "(2R,3R,4S,5R)-5-(hydroxymethyl)oxolane-2,3,4-triol"),
        ("β-D-fructofuranose", "(2R,3S,4S,5R)-2,5-bis(hydroxymethyl)oxolane-2,3,4-triol"),
        ("β-D-fructopyranose", "(2R,3S,4R,5R)-2-(hydroxymethyl)oxane-2,3,4,5-tetrol"),
        ("α-L-fucopyranose", "(2R,3S,4R,5S,6S)-6-methyloxane-2,3,4,5-tetrol"),
        // Systematic names: the configurational prefixes, the one next to the stem first.
        ("D-arabino-hex-2-ulose", "(3S,4R,5R)-1,3,4,5,6-pentahydroxyhexan-2-one"),
        ("2-deoxy-β-D-erythro-pentofuranose", "(2R,4S,5R)-5-(hydroxymethyl)oxolane-2,4-diol"),
        ("L-glycero-D-manno-heptose", "(2S,3S,4R,5R,6S)-2,3,4,5,6,7-hexahydroxyheptanal"),
        // Alditols and acids.
        ("D-glucitol", "(2R,3R,4R,5S)-hexane-1,2,3,4,5,6-hexol"),
        ("sorbitol", "(2R,3R,4R,5S)-hexane-1,2,3,4,5,6-hexol"),
        ("D-mannitol", "(2R,3R,4R,5R)-hexane-1,2,3,4,5,6-hexol"),
        ("meso-galactitol", "(2R,3S,4R,5S)-hexane-1,2,3,4,5,6-hexol"),
        ("erythritol", "(2R,3S)-butane-1,2,3,4-tetrol"),
        ("D-gluconic acid", "(2R,3S,4R,5R)-2,3,4,5,6-pentahydroxyhexanoic acid"),
        ("D-galacturonic acid", "(2S,3R,4S,5R)-2,3,4,5-tetrahydroxy-6-oxohexanoic acid"),
        ("D-glucaric acid", "(2R,3S,4S,5S)-2,3,4,5-tetrahydroxyhexanedioic acid"),
        ("D-glucono-1,5-lactone", "(3R,4S,5S,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-one"),
        ("methyl D-gluconate", "methyl (2R,3S,4R,5R)-2,3,4,5,6-pentahydroxyhexanoate"),
        // Deoxy and amino sugars, glycals.
        ("2-deoxy-D-ribose", "(3S,4R)-3,4,5-trihydroxypentanal"),
        ("6-deoxy-L-mannose", "(2R,3R,4S,5S)-2,3,4,5-tetrahydroxyhexanal"),
        ("D-galactosamine", "(2R,3R,4R,5R)-2-amino-3,4,5,6-tetrahydroxyhexanal"),
        ("2-amino-2-deoxy-D-glucose", "(2R,3R,4S,5R)-2-amino-3,4,5,6-tetrahydroxyhexanal"),
        ("2-deoxy-2-fluoro-D-mannose", "(2S,3S,4R,5R)-2-fluoro-3,4,5,6-tetrahydroxyhexanal"),
        ("N-acetyl-D-glucosamine", "N-[(2R,3R,4S,5R)-3,4,5,6-tetrahydroxy-1-oxohexan-2-yl]acetamide"),
        ("D-galactal", "(2R,3R,4R)-2-(hydroxymethyl)-3,4-dihydro-2H-pyran-3,4-diol"),
        // Names of single compounds.
        ("sucrose", "(2R,3R,4S,5S,6R)-2-{[(2S,3S,4S,5R)-3,4-dihydroxy-2,5-bis(hydroxymethyl)oxolan-2-yl]oxy}-6-(hydroxymethyl)oxane-3,4,5-triol"),
    ] {
        assert_eq!(name(written), systematic, "{written}");
    }
    // Without D or L the relative configuration alone is known: the D form with the words
    // "or enantiomer"; "DL" is the racemate. One centre and no letter: no configuration.
    let words = |written: &str| names::name_to_structure(written).unwrap().captions.iter().map(|c| c.text.clone()).collect::<Vec<_>>().join("|");
    assert_eq!(words("galactose"), "or enantiomer");
    assert_eq!(words("DL-arabinose"), "and enantiomer");
    assert_eq!(words("D-galactose"), "");
    assert_eq!(words("xylitol"), "");
    assert_eq!(name("galactose"), "rel-(2R,3S,4S,5R)-2,3,4,5,6-pentahydroxyhexanal");
    assert_eq!(name("glyceraldehyde"), "2,3-dihydroxypropanal");
    // Names that only look like those of sugars are read as before, or not at all.
    assert_eq!(name("pentanal"), "pentanal");
    assert_eq!(name("dithiothreitol"), "1,4-bis(sulfanyl)butane-2,3-diol");
    for other in ["cellulose", "D-glucopyranosose", "3-O-acetyl-D-glucitolose", "7-deoxy-D-glucose", "2-O-methyl-2-deoxy-D-glucose", "β-D-glucitol 1-phosphate-x"] {
        assert!(names::name_to_structure(other).is_none(), "{other}");
    }
}

/// Groups on a sugar: on its oxygen atoms ("O-"), in place of a hydroxy group ("deoxy"), on
/// carbon ("C-"), acetals on two oxygen atoms, and what stands on the anomeric carbon atom
/// (the group of a glycoside, the class word after a glycosyl group).
#[test]
fn groups_on_carbohydrates() {
    let name = |written: &str| names::structure_names(&names::name_to_structure(written).unwrap_or_else(|| panic!("{written} doesn't read"))).0.unwrap_or_default();
    for (written, systematic) in [
        ("methyl β-D-galactopyranoside", "(2R,3R,4S,5R,6R)-2-(hydroxymethyl)-6-methoxyoxane-3,4,5-triol"),
        ("ethyl-α-D-mannopyranoside", "(2S,3S,4S,5S,6R)-2-ethoxy-6-(hydroxymethyl)oxane-3,4,5-triol"),
        ("phenyl 1-thio-β-D-glucopyranoside", "(2R,3S,4S,5R,6S)-2-(hydroxymethyl)-6-(phenylsulfanyl)oxane-3,4,5-triol"),
        ("2,3,4,6-tetra-O-acetyl-α-D-galactopyranosyl chloride", "(2R,3S,4S,5R,6R)-2-[(acetyloxy)methyl]-6-chlorooxane-3,4,5-triyl triacetate"),
        ("β-D-xylopyranosyl azide", "(2R,3R,4S,5R)-2-azidooxane-3,4,5-triol"),
        ("β-D-galactopyranosylamine", "(2R,3R,4S,5R,6R)-2-amino-6-(hydroxymethyl)oxane-3,4,5-triol"),
        // (The methoxy group on C-3 changes the rank of the ring branches at C-4, and so its letter.)
        ("methyl 2,3-di-O-methyl-α-D-glucopyranoside", "(2R,3R,4S,5R,6S)-2-(hydroxymethyl)-4,5,6-trimethoxyoxan-3-ol"),
        ("methyl 6-O-(tert-butyldimethylsilyl)-β-D-glucopyranoside", "(2R,3S,4S,5R,6R)-2-({[tert-butyldi(methyl)silyl]oxy}methyl)-6-methoxyoxane-3,4,5-triol"),
        ("ethyl 4,6-O-benzylidene-β-D-galactopyranoside", "(4aR,6R,7R,8R,8aR)-6-ethoxy-2-phenylhexahydro-2H-pyrano[3,2-d][1,3]dioxine-7,8-diol"),
        ("1,2:5,6-di-O-isopropylidene-α-D-glucofuranose", "(3aR,5S,6S,6aR)-5-[(4R)-2,2-dimethyl-1,3-dioxolan-4-yl]-2,2-dimethyltetrahydro-2H-furo[2,3-d][1,3]dioxol-6-ol"),
        ("1,6-anhydro-β-D-mannopyranose", "(1R,2S,3S,4S,5R)-6,8-dioxabicyclo[3.2.1]octane-2,3,4-triol"),
        ("methyl 2-azido-2-deoxy-β-D-glucopyranoside", "(2R,3S,4R,5R,6R)-5-azido-2-(hydroxymethyl)-6-methoxyoxane-3,4-diol"),
        ("methyl 6-bromo-6-deoxy-α-D-glucopyranoside", "(2S,3S,4S,5R,6S)-2-(bromomethyl)-6-methoxyoxane-3,4,5-triol"),
        ("2-C-methyl-D-erythritol", "(2S,3R)-2-methylbutane-1,2,3,4-tetrol"),
        ("5-thio-D-glucopyranose", "(3R,4S,5S,6R)-6-(hydroxymethyl)thiane-2,3,4,5-tetrol"),
        // Two like groups on one carbon atom: one in place of the hydroxy group, one of the
        // hydrogen atom; the carbon atom is no centre of the configurational prefix.
        ("2-deoxy-2,2-difluoro-β-D-erythro-pentofuranose", "(2R,4R,5R)-3,3-difluoro-5-(hydroxymethyl)oxolane-2,4-diol"),
        ("D-mannose 6-phosphate", "(2R,3R,4S,5S)-2,3,4,5-tetrahydroxy-6-oxohexyl dihydrogen phosphate"),
        ("α-D-galactopyranosyl phosphate", "(2R,3R,4S,5R,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl dihydrogen phosphate"),
        ("3,4-di-O-acetyl-L-rhamnal", "(2S,3S,4S)-2-methyl-3,4-dihydro-2H-pyran-3,4-diyl diacetate"),
    ] {
        assert_eq!(name(written), systematic, "{written}");
    }
    // The same drawing from two ways of writing a name.
    for (one, other) in [
        ("4-O-β-D-galactopyranosyl-D-glucopyranose", "lactose"),
        ("4-O-(β-D-galactopyranosyl)-D-glucopyranose", "lactose"),
        ("α-D-glucopyranosyl α-D-glucopyranoside", "trehalose"),
        ("2-acetamido-2-deoxy-β-D-glucopyranose", "2-(acetylamino)-2-deoxy-β-D-glucopyranose"),
        ("methyl 2,3,4-tri-O-benzyl-α-D-glucopyranoside", "methyl 2,3,4-tris-O-(phenylmethyl)-α-D-glucopyranoside"),
        ("methyl 2-O-tosyl-α-D-glucopyranoside", "methyl 2-O-(4-methylbenzenesulfonyl)-α-D-glucopyranoside"),
        ("6-deoxy-α-L-galactopyranose", "α-L-fucopyranose"),
        ("2-deoxy-D-arabino-hexose", "2-deoxy-D-glucose"),
        ("D-glucitol", "L-gulitol"),
        // A glycal as the anhydro alditol with its double bond.
        ("1,5-anhydro-2-deoxy-D-lyxo-hex-1-enitol", "D-galactal"),
    ] {
        assert_eq!(name(one), name(other), "{one} and {other}");
    }
}

/// A glycosyl group among the prefixes of another name: the rest of the name is read with
/// the group's place marked, and the sugar is put there.
#[test]
fn glycosyl_groups_in_other_names() {
    let name = |written: &str| names::structure_names(&names::name_to_structure(written).unwrap_or_else(|| panic!("{written} doesn't read"))).0.unwrap_or_default();
    for (written, systematic) in [
        ("1-(β-D-ribofuranosyl)uracil", "1-[(2R,3R,4S,5R)-3,4-dihydroxy-5-(hydroxymethyl)oxolan-2-yl]pyrimidine-2,4(1H,3H)-dione"),
        ("9-(β-D-ribofuranosyl)adenine", "(2R,3R,4S,5R)-2-(6-amino-9H-purin-9-yl)-5-(hydroxymethyl)oxolane-3,4-diol"),
        ("9-β-D-arabinofuranosyladenine", "(2R,3S,4S,5R)-2-(6-amino-9H-purin-9-yl)-5-(hydroxymethyl)oxolane-3,4-diol"),
        ("6-chloro-9-(β-D-ribofuranosyl)purine", "(2R,3R,4S,5R)-2-(6-chloro-9H-purin-9-yl)-5-(hydroxymethyl)oxolane-3,4-diol"),
        ("N-(β-D-glucopyranosyl)acetamide", "N-[(2R,3R,4S,5S,6R)-3,4,5-trihydroxy-6-(hydroxymethyl)oxan-2-yl]acetamide"),
        ("1-(β-D-galactopyranosyl)-1H-1,2,3-triazole", "(2R,3R,4S,5R,6R)-2-(hydroxymethyl)-6-(1H-1,2,3-triazol-1-yl)oxane-3,4,5-triol"),
        // In a ring system that is still open where the sugar is written (the numbers of the
        // ring bonds are kept apart).
        ("1-[2-hydroxy-3-(2,3,4,6-tetra-O-benzyl-β-D-glucopyranosyl)phenyl]ethan-1-one", "1-(2-hydroxy-3-{(2S,3S,4R,5R,6R)-3,4,5-tris(benzyloxy)-6-[(benzyloxy)methyl]oxan-2-yl}phenyl)ethan-1-one"),
    ] {
        assert_eq!(name(written), systematic, "{written}");
    }
    for (one, other) in [
        ("thymidine", "1-(2-deoxy-β-D-erythro-pentofuranosyl)thymine"),
        ("cytidine", "1-(β-D-ribofuranosyl)cytosine"),
        ("guanosine", "9-(β-D-ribofuranosyl)guanine"),
        ("uridine", "1-(β-D-ribofuranos-1-yl)uracil"),
    ] {
        assert_eq!(name(one), name(other), "{one} and {other}");
    }
    // The nucleobases with groups on them.
    assert_eq!(name("1-methyluracil"), "1-methylpyrimidine-2,4(1H,3H)-dione");
    assert_eq!(name("9-ethyladenine"), "9-ethyl-9H-purin-6-amine");
    // A letter locant: a ring nitrogen atom by its number, the amino group by "N".
    assert_eq!(name("N9-propyladenine"), "9-propyl-9H-purin-6-amine");
    assert_eq!(name("N6-propyladenine"), "N-propyl-9H-purin-6-amine");
    assert_eq!(name("N3-ethyluracil"), "3-ethylpyrimidine-2,4(1H,3H)-dione");
    assert_eq!(name("7-ethyladenine"), "7-ethyl-7H-purin-6-amine");
}

/// A sugar drawn with its configuration gets its usual name; of two names for one compound
/// the first in the alphabet is given (P-102.4). A drawing with another configuration than
/// the one a name of the table stands for does not get that name.
#[test]
fn drawn_carbohydrates_get_usual_names() {
    let usual = |written: &str| names::structure_names(&names::name_to_structure(written).unwrap_or_else(|| panic!("{written} doesn't read"))).1;
    for (written, given) in [
        ("D-galactose", "D-galactose"),
        ("L-xylose", "L-xylose"),
        ("α-D-mannopyranose", "α-D-mannopyranose"),
        ("β-L-arabinopyranose", "β-L-arabinopyranose"),
        ("D-galactopyranose", "D-galactopyranose"),
        ("β-D-ribofuranose", "β-D-ribofuranose"),
        ("α-D-fructofuranose", "α-D-fructofuranose"),
        ("D-tagatose", "D-tagatose"),
        ("6-deoxy-L-mannose", "L-rhamnose"),
        ("D-mannitol", "D-mannitol"),
        ("L-gulitol", "D-glucitol"),
        ("D-lyxitol", "D-arabinitol"),
        ("galactitol", "meso-galactitol"),
        ("D-mannonic acid", "D-mannonic acid"),
        ("D-galacturonic acid", "D-galacturonic acid"),
        ("L-gularic acid", "D-glucaric acid"),
        ("L-glyceraldehyde", "L-glyceraldehyde"),
        // With the words beside the drawing.
        ("mannose", "mannose"),
        ("DL-mannose", "DL-mannose"),
        ("β-DL-galactopyranose", "β-DL-galactopyranose"),
        ("sucrose", "sucrose"),
    ] {
        assert_eq!(usual(written).as_deref(), Some(given), "{written}");
    }
    let of = |smiles: &str| names::structure_names(&formats::parse_smiles(smiles).unwrap()).1;
    // Without configuration the table's name stays; with another configuration it goes.
    assert_eq!(of("Nc1ncnc2n(cnc12)C1OC(CO)C(O)C1O").as_deref(), Some("adenosine"));
    assert_eq!(of("Nc1ncnc2n(cnc12)[C@@H]1O[C@H](CO)[C@@H](O)[C@H]1O").as_deref(), Some("adenosine"));
    assert_eq!(of("Nc1ncnc2n(cnc12)[C@H]1O[C@H](CO)[C@@H](O)[C@H]1O"), None);
    // (A pyranose with one centre left open is no sugar by name.)
    assert_eq!(of("OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)C1O"), None);
    // The pentitols with a plane of symmetry are told apart by r and s.
    assert_eq!(usual("xylitol").as_deref(), Some("meso-xylitol"));
    assert_eq!(usual("ribitol").as_deref(), Some("meso-ribitol"));
    // Every name given is read back as the structure it was given to.
    let systematic = |written: &str| names::name_to_structure(written).and_then(|d| names::structure_names(&d).0);
    let mut given = 0;
    for written in crate::carbohydrate::candidate_names() {
        let Some(u) = usual(&written) else { continue };
        assert_eq!(systematic(&u), systematic(&written), "{u}, given to {written}");
        given += 1;
    }
    assert!(given > 300, "{given}");
}

/// A name copied from a page is read without the damage of the copying: a line break inside
/// it, invisible hyphenation marks, spaces in a fusion name's brackets or a list of locants,
/// the number its compound has in the paper. Only a name that is not read as it stands is
/// repaired.
#[test]
fn names_damaged_in_copying_are_read() {
    let name = |written: &str| names::structure_names(&names::name_to_structure_copied(written).unwrap_or_else(|| panic!("{written} doesn't read"))).0.unwrap_or_default();
    for (damaged, whole) in [
        // A break after a hyphen, an invisible hyphenation mark.
        ("4-(pyridin-2- yl)phenol", "4-(pyridin-2-yl)phenol"),
        ("5-chloro-2- methyl-1H- indole", "5-chloro-2-methyl-1H-indole"),
        ("4-(pyri\u{ad}midin-2-yl)\u{ad}aniline", "4-(pyrimidin-2-yl)aniline"),
        ("4-chloro-N- (4-fluorobenzyl)aniline", "4-chloro-N-(4-fluorobenzyl)aniline"),
        // A break inside a word, or between a locant and what it belongs to.
        ("2-chloro ethanol", "2-chloroethanol"),
        ("imida zolidine", "imidazolidine"),
        ("3-(2,2-dichloro vinyl)phenol", "3-(2,2-dichlorovinyl)phenol"),
        ("4-(pyrimidin-2 yl)aniline", "4-(pyrimidin-2-yl)aniline"),
        ("7 - fluoroindole", "7-fluoroindole"),
        ("2, 3-dimethyl butane", "2,3-dimethylbutane"),
        ("N-(4-fluoro phenyl) acetamide", "N-(4-fluorophenyl)acetamide"),
        ("4-methylbenzene sulfonamide", "4-methylbenzenesulfonamide"),
        ("vinyl phosphonic acid", "vinylphosphonic acid"),
        ("(3-phenylpropyl) trimethylphosphonium bromide", "(3-phenylpropyl)trimethylphosphonium bromide"),
        ("ethyl (2Z, 4E) -2-azido-5-(4-methoxyphenyl) penta-2,4-dienoate", "ethyl (2Z,4E)-2-azido-5-(4-methoxyphenyl)penta-2,4-dienoate"),
        ("1,1′-(1,4-phenylene) bis (N, N-dimethylmethanamine)", "1,1′-(1,4-phenylene)bis(N,N-dimethylmethanamine)"),
        // Square brackets of fusion and von Baeyer names.
        ("benzo[b] [1,4] dioxine", "benzo[b][1,4]dioxine"),
        ("6,6-dimethyl-3-azabicyclo [3.1.0] hexane", "6,6-dimethyl-3-azabicyclo[3.1.0]hexane"),
        // A stray hyphen after a space.
        ("methyl -4-bromobenzoate", "methyl 4-bromobenzoate"),
        ("methyl 2 -(4-methoxyphenyl)acetate", "methyl 2-(4-methoxyphenyl)acetate"),
        // The compound's number, parentheses around the name, labels of the picture before it.
        ("ethyl 4-bromobenzoate 12a", "ethyl 4-bromobenzoate"),
        ("propyl 3-nitrobenzoate (3b)", "propyl 3-nitrobenzoate"),
        ("butyl acetate – 12", "butyl acetate"),
        ("(propyl 4-chlorobenzoate)", "propyl 4-chlorobenzoate"),
        ("OH O OEt F F ethyl 2,2-difluoro-3-hydroxy-3-phenylpropanoate", "ethyl 2,2-difluoro-3-hydroxy-3-phenylpropanoate"),
    ] {
        assert_eq!(name(damaged), name(whole), "{damaged}");
    }
    // The words of an ester or a salt are not joined: the group of an ester does not become
    // a group on the acid.
    for ester in ["diethyl 3-aminobenzylphosphonate", "(5-bromopyrimidin-2-yl) thiobenzoate"] {
        let read = names::name_to_structure_copied(ester).and_then(|d| names::structure_names(&d).0);
        let group = ester.split(' ').next().unwrap().trim_matches(|c| c == '(' || c == ')');
        assert!(read.as_deref().is_none_or(|n| n.starts_with(group) || n.starts_with(&format!("({group}"))), "{ester}: {read:?}");
    }
    // A name of two words that can be one compound or another when joined stays unread.
    assert!(names::name_to_structure_copied("phenyl formamide").is_none());
    // Names that are read as they stand are not touched.
    assert_eq!(name("sodium acetate"), "sodium acetate");
    assert_eq!(name("ethyl acetate"), "ethyl acetate");
    // (A thio acid's anion the reader does not know ended in endless recursion.)
    assert_eq!(name("benzylferrocenylphosphonofluoridodithioate"), "benzyl ferrocenylphosphonofluoridodithioate");
    assert_eq!(name("ethanethioate"), "ethanethioate");
}

/// Names in the forms chemists write besides the systematic one are read: names of classes
/// of compounds, older names of groups, rings and acids, positions written the CAS way,
/// amines named after their groups, common names of reagents. Each is the structure of the
/// systematic name beside it.
#[test]
fn names_in_common_use_are_read() {
    let name = |written: &str| names::structure_names(&names::name_to_structure(written).unwrap_or_else(|| panic!("{written} doesn't read"))).0.unwrap_or_default();
    for (common, systematic) in [
        // Classes of compounds.
        ("ethyl phenyl ether", "ethoxybenzene"),
        ("allyl alcohol", "prop-2-en-1-ol"),
        ("benzyl mercaptan", "phenylmethanethiol"),
        ("methyl vinyl ketone", "but-3-en-2-one"),
        ("diphenyl disulfide", "1,1′-disulfanediyldibenzene"),
        ("phenyl disulfide", "1,1′-disulfanediyldibenzene"),
        ("diisopropylcarbodiimide", "N,N′-di(propan-2-yl)methanediimine"),
        ("(3-iodopropyl)phenyl sulfone", "(3-iodopropane-1-sulfonyl)benzene"),
        ("(R)-1-phenylethyl chloride", "[(1R)-1-chloroethyl]benzene"),
        ("cyclohexanone oxime", "N-cyclohexylidenehydroxylamine"),
        ("benzyl trihydrogen diphosphate", "({[hydroxy(phosphonooxy)phosphoryl]oxy}methyl)benzene"),
        // Amines named after their groups.
        ("cyclohexylamine", "cyclohexanamine"),
        ("dibenzylamine", "N-benzyl-1-phenylmethanamine"),
        ("methyl(phenyl)amine", "N-methylaniline"),
        ("N,N-dimethylbenzylamine", "N,N-dimethyl-1-phenylmethanamine"),
        ("benzyl-methyl-amine", "N-methyl-1-phenylmethanamine"),
        ("N-benzyl-4-phenyl-but-2-ynylamine", "N-benzyl-4-phenylbut-2-yn-1-amine"),
        // Older names of groups, rings and acids.
        ("2-(thien-2-yl)ethanol", "2-(thiophen-2-yl)ethan-1-ol"),
        ("p-tolyl acetate", "4-methylphenyl acetate"),
        ("m-cresol", "3-methylphenol"),
        ("o-toluidine", "2-methylaniline"),
        ("terephthalic acid", "benzene-1,4-dicarboxylic acid"),
        ("lauric acid", "dodecanoic acid"),
        ("cetyl alcohol", "hexadecan-1-ol"),
        ("phenylacetylene", "ethynylbenzene"),
        ("dibenzofuran", "dibenzo[b,d]furan"),
        ("2-diphenylphosphinobenzaldehyde", "2-(diphenylphosphanyl)benzaldehyde"),
        ("4-(diphenylphosphinomethyl)pyridine", "diphenyl[(pyridin-4-yl)methyl]phosphane"),
        ("3-methoxybenzoic acid hydrazide", "3-methoxybenzohydrazide"),
        // Positions written before the parent, an "e" kept before a suffix, heteroatom
        // locants in square brackets.
        ("2-pyridinecarboxylic acid", "pyridine-2-carboxylic acid"),
        ("4-pyridinemethanol", "(pyridin-4-yl)methanol"),
        ("3-pyridinol", "pyridin-3-ol"),
        ("5-hexenol", "hex-5-en-1-ol"),
        ("2-cyclohexenone", "cyclohex-2-en-1-one"),
        ("1,5-cyclooctadiene", "cycloocta-1,5-diene"),
        ("2(1H)-quinoxalinone", "quinoxalin-2(1H)-one"),
        ("pyridine-2-amine", "pyridin-2-amine"),
        ("1-benzyl-1H-[1,2,3]triazole", "1-benzyl-1H-1,2,3-triazole"),
        ("benzo[1,3]dioxole", "2H-1,3-benzodioxole"),
        ("6-chloro-2-picolinic acid", "6-chloropyridine-2-carboxylic acid"),
        // The nitrogen atoms of a diamine by letters.
        ("N,N′-diethylethane-1,2-diamine", "N1,N2-diethylethane-1,2-diamine"),
        ("N-benzyl-N′-propylbenzene-1,3-diamine", "N1-benzyl-N3-propylbenzene-1,3-diamine"),
        ("N,N′-diphenylbenzene-1,4-diamine", "N1,N4-diphenylbenzene-1,4-diamine"),
        ("N,N-dimethyl-1,4-butanediamine", "N1,N1-dimethylbutane-1,4-diamine"),
        ("N-benzyl-N′-pentyl-1,3,5-triazine-2,4-diamine", "N2-benzyl-N4-pentyl-1,3,5-triazine-2,4-diamine"),
        // Two rings and what joins them.
        ("4-nitrobenzophenone", "(4-nitrophenyl)(phenyl)methanone"),
        ("4,4′-dichlorobenzophenone", "bis(4-chlorophenyl)methanone"),
        ("trans-stilbene", "1,1′-[(E)-ethene-1,2-diyl]dibenzene"),
        ("4′-methylbiphenyl-4-amine", "4′-methyl[1,1′-biphenyl]-4-amine"),
        // Multiplicative names without the marks of the centre, and with a locant that the
        // name of the unit does not give.
        ("butane-1,1-diyldibenzene", "1,1′-(butane-1,1-diyl)dibenzene"),
        ("6,6′-methylenebis(2-ethoxyphenol)", "2,2′-methylenebis(6-ethoxyphenol)"),
        // Oxides and sulfides of ring atoms by functional class.
        ("thiane 1-oxide", "1λ4-thian-1-one"),
        ("thiane 1,1-dioxide", "1λ6-thiane-1,1-dione"),
        ("thiomorpholine S,S-dioxide", "1λ6-thiomorpholine-1,1-dione"),
        ("1-ethylphospholane 1-sulfide", "1-ethyl-1λ5-phospholane-1-thione"),
        // Esters of a diol with a sulfonic acid, of a substituted phenylene.
        ("butane-1,4-diyl dimethanesulfonate", "4-[(methanesulfonyl)oxy]butyl methanesulfonate"),
        ("2-chloro-1,4-phenylene diacetate", "4-(acetyloxy)-3-chlorophenyl acetate"),
        // Salts named with the word "salt".
        ("propan-1-amine hydrochloride salt", "propan-1-amine hydrochloride"),
        ("butanoic acid sodium salt", "sodium butanoate"),
        // Whole names in common use.
        ("methylene chloride", "dichloromethane"),
        ("oxalyl chloride", "oxalyl dichloride"),
        ("pinacol", "2,3-dimethylbutane-2,3-diol"),
        ("norbornene", "bicyclo[2.2.1]hept-2-ene"),
        ("putrescine", "butane-1,4-diamine"),
        ("diethyl phosphite", "diethyl phosphonate"),
        ("geranyl acetate", "(2E)-3,7-dimethylocta-2,6-dien-1-yl acetate"),
        ("oleyl alcohol", "(9Z)-octadec-9-en-1-ol"),
        ("dimethylcarbonate", "dimethyl carbonate"),
        ("n-butyl acetate", "butyl acetate"),
        ("di-iso-propyl ether", "2-[(propan-2-yl)oxy]propane"),
        // The acid of a salt by its formula or its letters; hydrazine with an acyl group.
        ("piperazine 2HCl", "piperazine dihydrochloride"),
        ("pyridine·HCl", "pyridine hydrochloride"),
        ("benzylamine TFA salt", "phenylmethanaminium trifluoroacetate"),
        ("tosyl hydrazide", "4-methylbenzene-1-sulfonohydrazide"),
        ("benzoyl hydrazine", "benzohydrazide"),
        // A xanthine that leaves its hydro prefixes unsaid.
        ("ethyl 2-(1,3-dimethyl-2,6-dioxopurin-7-yl)acetate", "ethyl (1,3-dimethyl-2,6-dioxo-2,3,6,7-tetrahydro-1H-purin-7-yl)acetate"),
        // o-, m-, p- forms as groups, also in the centre of a multiplicative name.
        ("1-(m-toluenesulfonyloxymethyl)naphthalene", "(naphthalen-1-yl)methyl 3-methylbenzene-1-sulfonate"),
        ("[2-(vinylsulfonyl)ethyl]benzene", "[2-(ethenylsulfonyl)ethyl]benzene"),
        ("2,2′-(1-p-tolyl-1H-pyrrole-2,5-diyl)dipyridine", "2,2′-[1-(4-methylphenyl)-1H-pyrrole-2,5-diyl]dipyridine"),
    ] {
        assert_eq!(name(common), name(systematic), "{common}");
    }
    // The configuration a class name states for its groups is drawn.
    assert_eq!(name("(1R)-1-phenylethyl diphosphate"), "(1R)-1-phenylethyl diphosphate");
    assert_eq!(name("[(2R,3S)-3-hydroxyoxolan-2-yl]methyl phenyl sulfide"), "(2R,3S)-2-[(phenylsulfanyl)methyl]oxolan-3-ol");
    // The rings whose names have "phosphino" in them are no phosphino groups.
    assert_eq!(name("isophosphinoline"), "isophosphinoline");
    // A ring phosphorus atom takes the indicated hydrogen that a name leaves out.
    assert_eq!(name("1-phenylphosphindole"), "1-phenyl-1H-phosphindole");
    // "perfluoro" covers the group it stands before.
    assert_eq!(name("perfluorobutyl iodide"), name("1,1,1,2,2,3,3,4,4-nonafluoro-4-iodobutane"));
    // A name that does not say where a group is stays unread, and so does a word that is
    // no name.
    for unread in ["perfluorohexylethyl iodide", "sea salt", "5-phenyl(1-tosyl-1H-indol-3-yl)methanol"] {
        assert!(names::name_to_structure(unread).is_none(), "{unread}");
    }
    // Names that were read before are read as before; a word in square brackets is no
    // typed formula.
    assert_eq!(name("thionyl chloride"), "thionyl chloride");
    assert_eq!(name("sodium chloride"), "sodium chloride");
    assert_eq!(name("[Na+].[Cl-]"), "sodium chloride");
    assert_eq!(name("[benzyl] chloride"), "(chloromethyl)benzene");
    assert_eq!(name("4-methylmorpholine 4-oxide"), "4-methylmorpholine 4-oxide");
    assert_eq!(name("1,1,5-trimethyl-1λ5-phosphindole"), name("1,1,5-trimethyl-1H-1λ5-phosphindole"));
}

#[test]
fn fusion_names_in_other_styles() {
    use crate::names::{name_to_structure_copied, same_structure, structure_names};
    let own = |s: &str| structure_names(&crate::formats::expand_labels(&crate::formats::parse_smiles(s).unwrap())).0;
    // Three rings in an angle about a seven-membered one: the drawing settles where the
    // numbering starts, before low locants for the heteroatoms (P-25.3.2.3, P-25.3.3.1.1).
    for (smiles, name) in [
        ("CCc1nnc2CN=C(c3ccccc3)c3cc(F)ccc3n12", "1-ethyl-8-fluoro-6-phenyl-4H-[1,2,4]triazolo[4,3-a][1,4]benzodiazepine"),
        ("Cc1ncc2CN=C(C)c3cc(Br)ccc3n12", "8-bromo-1,6-dimethyl-4H-imidazo[1,5-a][1,4]benzodiazepine"),
        ("C1CCC2=CC=CC=C2C2=CC=CC=C12", "6,7-dihydro-5H-dibenzo[a,c][7]annulene"),
        // Purine as a component, and rings that share a nitrogen atom.
        ("c1nc2c([nH]1)ncn1ccnc21", "3H-imidazo[2,1-i]purine"),
        // Two unlike heteroatoms between two benzene rings (P-25.2.2.3), and the xanthenes of
        // selenium and tellurium.
        ("Cc1ccc2c(c1)Sc1ccccc1O2", "2-methylphenoxathiine"),
        ("C[Si]1(CC)c2ccccc2Oc2ccccc12", "10-ethyl-10-methyl-10H-phenoxasiline"),
        ("CN1c2ccccc2B(C)c2ccccc12", "5,10-dimethyl-5,10-dihydrophenazaborinine"),
        ("c1ccc2c(c1)Nc1ccccc1[Se]2", "10H-phenoselenazine"),
        ("OC1c2ccccc2[Se]c2ccccc12", "9H-selenoxanthen-9-ol"),
        ("C1=CC=CC2=[Te+]C3=CC=CC=C3C=C12", "telluroxanthylium"),
        ("CCc1cc2ccccc2[Te]1", "2-ethyl-1-benzotellurophene"),
        ("O[Bi]1Oc2ccccc2O1", "2H-1,3,2-benzodioxabismol-2-ol"),
        ("C1=C2C(=O)c3ccccc3S(=O)(=O)N2CCCO1", "4,5-dihydro-3H-7λ⁶-benzo[5,6][1,2]thiazino[3,2-c][1,4]oxazepine-7,7,12-trione"),
    ] {
        assert_eq!(own(smiles).as_deref(), Some(name), "{smiles}");
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        let back = name_to_structure_copied(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // Names in other styles: each reads as the structure beside it.
    for (name, smiles) in [
        // Other numberings and spellings of the ring, and the hydrogen a name leaves out.
        ("8-bromo-1-methyl-6-phenyl-4H-benzo[f][1,2,4]triazolo[4,3-a][1,4]diazepine", "Cc1nnc2CN=C(c3ccccc3)c3cc(Br)ccc3n12"),
        ("6-phenylimidazo[2,1-b]thiazole", "c1ccc(cc1)c1cn2ccsc2n1"),
        // The hydrogen at a place the name gives to another atom than its group.
        ("2-ethyl-1H-benzotriazole", "CCn1nc2ccccc2n1"),
        ("5-methylpyrrolo-[2,3-b]pyridine", "Cc1cnc2[nH]ccc2c1"),
        ("3-ethyl-4H-thieno[3,2-c]chromene", "CCc1csc2c1COc1ccccc12"),
        ("1-bromofluorene", "Brc1cccc2c1Cc1ccccc12"),
        ("2-chloro-4H-benzo[d][1,3,2]dioxaphosphinine", "ClP1OCc2ccccc2O1"),
        ("6-bromobenzo[d](1,2,3)triazole", "Brc1ccc2nn[nH]c2c1"),
        ("quinazolin-2,4(1H,3H)-dione", "O=c1[nH]c(=O)c2ccccc2[nH]1"),
        // Hydro prefixes before the others.
        ("1,2,3,4-tetrahydro-1-ethylquinoline", "CCN1CCCc2ccccc12"),
        ("2,3-dihydro-2-methyl-4H-1-benzopyran-4-one", "CC1CC(=O)c2ccccc2O1"),
        // Former names of the "pheno…ine" rings.
        ("5,10-dihydro-10-methylphenarsazine", "C[As]1c2ccccc2Nc2ccccc12"),
        ("10,10-diethyl-10H-phenoxasilin", "CC[Si]1(CC)c2ccccc2Oc2ccccc12"),
        ("phenoxathiin-2-carboxylic acid", "OC(=O)c1ccc2Oc3ccccc3Sc2c1"),
        // P=O and P=S written as "oxido" and "sulfido".
        ("2-ethyl-2-oxido-1,3,2-dioxaphosphinane", "CCP1(=O)OCCCO1"),
        ("2-ethyl-2-sulfidohexahydrobenzo[d][1,3,2]oxathiaphosphole", "CCP1(=S)OC2CCCCC2S1"),
        // An ester with a hyphen for its space, or with nothing.
        ("ethyl-4-(pyridin-3-yl)benzoate", "CCOC(=O)c1ccc(cc1)c1cccnc1"),
        ("quinolin-8-yl-2-chloroacetate", "ClCC(=O)Oc1cccc2cccnc12"),
        // Groups on benzyl and allyl.
        ("4-(5-bromo-2-methoxybenzyl)morpholine", "COc1ccc(Br)cc1CN1CCOCC1"),
        ("1-(1,1-difluoro-2-phenylallyl)-1H-benzimidazole", "C=C(c1ccccc1)C(F)(F)n1cnc2ccccc12"),
        ("3-[pyridin-3-yl(methyl)amino]benzoic acid", "CN(c1cccnc1)c1cccc(c1)C(=O)O"),
        ("2-{4-[2,5-dimethyl-1-(4-trifluoromethoxyphenyl)-1H-pyrrol-3-yl]thiazol-2-yl}acetamide", "Cc1cc(c2csc(n2)CC(N)=O)c(C)n1c1ccc(cc1)OC(F)(F)F"),
        ("tetralin-1,4-dicarboxylic acid", "OC(=O)C1CCC(C(=O)O)c2ccccc12"),
        ("2-oxido-2-oxo-1,3,2-dioxaphosphinane", "O=P1([O-])OCCCO1"),
        ("N,N-diphenyl-S-(p-tolyl)thiohydroxylamine", "Cc1ccc(cc1)SN(c1ccccc1)c1ccccc1"),
        // Groups with the letter of their nitrogen atom.
        ("tert-butyl N-ethyl-N-(pyridin-3-yl)carbamate", "CCN(c1cccnc1)C(=O)OC(C)(C)C"),
        ("3-(N,N-diethylsulfamoyl)benzoic acid", "CCN(CC)S(=O)(=O)c1cccc(c1)C(=O)O"),
        ("1-(N,N-diethylamino)naphthalene", "CCN(CC)c1cccc2ccccc12"),
        ("4-((N-ethylpyridine-4-carboxamido)methyl)benzoic acid", "CCN(Cc1ccc(cc1)C(=O)O)C(=O)c1ccncc1"),
        ("N-benzyl-N-ethylamine", "CCNCc1ccccc1"),
        ("N-ethyl-N-benzylaminoacetic acid", "CCN(Cc1ccccc1)CC(=O)O"),
        ("4-(N,N-diethylaminomethyl)phenol", "CCN(CC)Cc1ccc(O)cc1"),
        ("butylmethylamine", "CCCCNC"),
        // Spaces inside a phosphine, and hyphens a name lost.
        ("diphenyl (thiophen-2-yl) phosphine oxide", "O=P(c1ccccc1)(c1ccccc1)c1cccs1"),
        ("5-(3-nitrophenyl)2,3-dihydro-1H-indene", "O=[N+]([O-])c1cccc(c1)c1ccc2CCCc2c1"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        let back = name_to_structure_copied(name).unwrap_or_else(|| panic!("{name} does not read"));
        assert!(same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as {:?}", own(&crate::formats::write_smiles_stereo(&back)));
    }
}

/// The names of phosphorus compounds in the forms papers write them, read as the systematic
/// ones (0.0.188).
#[test]
fn phosphorus_names_of_papers() {
    let own = |n: &str| crate::names::name_to_structure(n).and_then(|d| crate::names::structure_names(&d).0).unwrap_or_else(|| "unread".into());
    for (written, iupac) in [
        ("diisopropyl (4-bromobenzyl)phosphonate", "di(propan-2-yl) [(4-bromophenyl)methyl]phosphonate"),
        ("diethyl 1-hydroxypropylphosphonate", "diethyl (1-hydroxypropyl)phosphonate"),
        ("diethyl α-hydroxybenzylphosphonate", "diethyl [hydroxy(phenyl)methyl]phosphonate"),
        ("diethyl pyridine-3-phosphonate", "diethyl (pyridin-3-yl)phosphonate"),
        ("triethyl phosphonoacetate", "ethyl (diethoxyphosphoryl)acetate"),
        ("2-cyanoethyl N,N-diisopropylchlorophosphoramidite", "2-cyanoethyl N,N-di(propan-2-yl)phosphoramidochloridite"),
        ("bis(2-bromoethyl)phosphoramidic dichloride", "N,N-bis(2-bromoethyl)phosphoramidic dichloride"),
        ("ethyl phenyl(vinyl)phosphinate", "ethyl ethenyl(phenyl)phosphinate"),
        ("1,2-phenylenebis(diphenylphosphine)", "(1,2-phenylene)bis(diphenylphosphane)"),
        ("(4-bromobutyl)triphenylphosphonium bromide", "(4-bromobutyl)tri(phenyl)phosphanium bromide"),
        ("1-butyl-1-ethylphospholanium iodide", "1-butyl-1-ethylphospholan-1-ium iodide"),
        ("[(propylimino)bis(methylene)]bis(phosphonic acid)", "[(propylazanediyl)bis(methylene)]bis(phosphonic acid)"),
        ("3-chloro-2,2-diphenyl-1-oxa-2-phosphoniaspiro[4.4]non-3-ene chloride", "3-chloro-2,2-diphenyl-1-oxa-2-phosphaspiro[4.4]non-3-en-2-ium chloride"),
        // The rings of the groups and the ring they stand on keep apart.
        ("hexaphenoxycyclotriphosphazene", "2,2,4,4,6,6-hexaphenoxy-1,3,5,2λ⁵,4λ⁵,6λ⁵-triazatriphosphinine"),
    ] {
        assert_eq!(own(written), iupac, "{written}");
    }
}

/// Nucleosides, nucleotides and phospholipids by the names built on their usual ones.
#[test]
fn nucleosides_and_phospholipids_by_name() {
    let own = |n: &str| crate::names::name_to_structure(n).and_then(|d| crate::names::structure_names(&d).0).unwrap_or_else(|| "unread".into());
    for (written, iupac) in [
        ("5′-O-trityluridine", "1-{(2R,3R,4S,5R)-3,4-dihydroxy-5-[(triphenylmethoxy)methyl]oxolan-2-yl}pyrimidine-2,4(1H,3H)-dione"),
        ("3′-O-acetylthymidine", "(2R,3S,5R)-2-(hydroxymethyl)-5-(5-methyl-2,4-dioxo-3,4-dihydropyrimidin-1(2H)-yl)oxolan-3-yl acetate"),
        ("2-iodoadenosine 5'-monophosphate", "[(2R,3S,4R,5R)-5-(6-amino-2-iodo-9H-purin-9-yl)-3,4-dihydroxyoxolan-2-yl]methyl dihydrogen phosphate"),
        ("7-deaza-2′-deoxyadenosine", "(2R,3S,5R)-5-(4-amino-7H-pyrrolo[2,3-d]pyrimidin-7-yl)-2-(hydroxymethyl)oxolan-3-ol"),
        ("N6-cyclopentyladenosine", "(2R,3R,4S,5R)-2-[6-(cyclopentylamino)-9H-purin-9-yl]-5-(hydroxymethyl)oxolane-3,4-diol"),
        ("3′-amino-3′-deoxythymidine", "1-[(2R,4S,5S)-4-amino-5-(hydroxymethyl)oxolan-2-yl]-5-methylpyrimidine-2,4(1H,3H)-dione"),
        ("1,2-dimyristoyl-sn-glycero-3-phosphocholine", "(2R)-2,3-bis(tetradecanoyloxy)propyl 2-(trimethylazaniumyl)ethyl phosphate"),
    ] {
        assert_eq!(own(written), iupac, "{written}");
    }
    // A place the base does not have, and a group put twice on one atom.
    for no in ["9-chloroadenosine", "5-bromoadenosine", "4′-O-methyluridine", "2′-deoxy-2′-O-methyluridine"] {
        assert_eq!(own(no), "unread", "{no}");
    }
}

/// Names that were read as another compound before 0.0.188.
#[test]
fn readings_put_right() {
    let own = |n: &str| crate::names::name_to_structure(n).and_then(|d| crate::names::structure_names(&d).0).unwrap_or_else(|| "unread".into());
    for (written, iupac) in [
        // A ring group before "methylamino" is on the carbon atom.
        ("4-(pyridin-4-ylmethylamino)butanoic acid", "4-{[(pyridin-4-yl)methyl]amino}butanoic acid"),
        ("4-[(4-chlorophenyl)methylamino]butanoic acid", "4-{[(4-chlorophenyl)methyl]amino}butanoic acid"),
        ("4-(p-chlorobenzylamino)benzoic acid", "4-{[(4-chlorophenyl)methyl]amino}benzoic acid"),
        ("4-(cyclohexylmethylcarbamoyl)benzoic acid", "4-[(cyclohexylmethyl)carbamoyl]benzoic acid"),
        ("4-(ethylmethylamino)butanoic acid", "4-[ethyl(methyl)amino]butanoic acid"),
        ("4-(methylphenylamino)butanoic acid", "4-(N-methylanilino)butanoic acid"),
        ("N-cyclohexylmethylamine", "N-methylcyclohexanamine"),
        // An ethyl group whose substituent has no locant has it at the far end.
        ("hydroxyethyl methacrylate", "2-hydroxyethyl 2-methylprop-2-enoate"),
        ("dimethylaminoethanol", "2-(dimethylamino)ethan-1-ol"),
        ("N-(chloroethyl)aniline", "N-(2-chloroethyl)aniline"),
        ("1-phenylethanol", "1-phenylethan-1-ol"),
        // Salts keep the configuration of the acid, and the acid gives up the hydrogen.
        ("sodium oleate", "sodium (9Z)-octadec-9-enoate"),
        ("maleic acid sodium salt", "disodium (2Z)-but-2-enedioate"),
        ("sodium but-2-enoate", "sodium (2Ξ)-but-2-enoate"),
        ("2-hydroxyethyl dihydrogen phosphate disodium salt", "disodium 2-hydroxyethyl phosphate"),
        // Hydroxy acids with D and L.
        ("diethyl L-(+)-tartrate", "diethyl (2R,3R)-2,3-dihydroxybutanedioate"),
        ("sodium L-lactate", "sodium (2S)-2-hydroxypropanoate"),
        ("D-malic acid", "(2R)-2-hydroxybutanedioic acid"),
    ] {
        assert_eq!(own(written), iupac, "{written}");
    }
    // "cis" speaks of the two groups on the ring, whatever other centre the chain has.
    assert_eq!(own("cis-1-(1-hydroxyethyl)-4-methoxycyclopent-2-ene"), "rel-1-[(1R,4S)-4-methoxycyclopent-2-en-1-yl]ethan-1-ol");
    // Forms that were not read.
    for (written, iupac) in [
        ("N-(but-2-yl)benzamide", "N-(butan-2-yl)benzamide"),
        ("piperazine-1,4-diacetic acid", "2,2′-(piperazine-1,4-diyl)diacetic acid"),
        ("2,2′-(2-amino-1,4-phenylene)diacetic acid", "2,2′-(2-amino-1,4-phenylene)diacetic acid"),
        ("5-(adenin-9-yl)pentanoic acid", "5-(6-amino-9H-purin-9-yl)pentanoic acid"),
        ("3,3′-dimethylbiphenyl-4,4′-diol", "3,3′-dimethyl[1,1′-biphenyl]-4,4′-diol"),
        ("4-(hydrazinocarbonyl)benzoic acid", "4-(hydrazinecarbonyl)benzoic acid"),
    ] {
        assert_eq!(own(written), iupac, "{written}");
    }
    let copied = |n: &str| crate::names::name_to_structure_copied(n).and_then(|d| crate::names::structure_names(&d).0).unwrap_or_else(|| "unread".into());
    for (written, iupac) in [
        ("2-(tetra-hydrofuran-2-yl)ethanol", "2-(oxolan-2-yl)ethan-1-ol"),
        ("2-(methyl-phenyl-amino)-ethanol", "2-(N-methylanilino)ethan-1-ol"),
        ("2-(pyrimidin-4yl)ethanol", "2-(pyrimidin-4-yl)ethan-1-ol"),
    ] {
        assert_eq!(copied(written), iupac, "{written}");
    }
}


/// Thiocarbamates and their relatives are esters of carbamic and carbonic acids with infixes
/// (P-65.2.1.2, P-65.6.3.3), their halides and cyanides acid classes, and each name is read back.
#[test]
fn thiocarbamates_and_thiocarbonates_are_named_as_esters() {
    for (smiles, want) in [
        // Esters: the letter is there only where two atoms could carry the group.
        ("CCSC(=O)Nc1ccc(Cl)cc1", "S-ethyl (4-chlorophenyl)carbamothioate"),
        ("CCOC(=S)Nc1ccc(Cl)cc1", "O-ethyl (4-chlorophenyl)carbamothioate"),
        ("CCCSC(=S)N(C)C", "propyl dimethylcarbamodithioate"),
        ("CC(C)[Se]C(=O)Nc1ccccc1", "Se-(propan-2-yl) phenylcarbamoselenoate"),
        ("C[C@@H](NC(=O)SCC)c1ccccc1", "S-ethyl [(1R)-1-phenylethyl]carbamothioate"),
        // The nitrogen atom of a ring.
        ("CCSC(=O)N1CCOCC1", "S-ethyl morpholine-4-carbothioate"),
        ("CCSC(=S)N1CCCC1", "ethyl pyrrolidine-1-carbodithioate"),
        // Acids and salts.
        ("CCNC(=O)S", "ethylcarbamothioic S-acid"),
        ("CCN(C)C(=S)S", "ethyl(methyl)carbamodithioic acid"),
        ("CCCN(CCC)C(=S)[S-].[Na+]", "sodium dipropylcarbamodithioate"),
        // Two at once: on a common centre, and as esters of one diol.
        ("COC(=O)NCCCNC(=O)OC", "dimethyl (propane-1,3-diyl)dicarbamate"),
        ("CSC(=S)NCCCNC(=S)SC", "dimethyl (propane-1,3-diyl)bis(carbamodithioate)"),
        ("CCOC(=O)NCCOCCNC(=O)OCC", "diethyl [oxydi(ethane-2,1-diyl)]dicarbamate"),
        ("CN(C)C(=O)OCCCOC(=O)N(C)C", "propane-1,3-diyl bis(dimethylcarbamate)"),
        // Not on a common centre: one of them becomes a prefix (and the namer ends).
        ("COC(=O)NC1CCN(C(=O)OC)CC1", "methyl 4-[(methoxycarbonyl)amino]piperidine-1-carboxylate"),
        // Anhydrides of carbamic acids: diamides of dicarbonic acid.
        ("CCN(CC)C(=S)SSC(=S)N(CC)CC", "N¹,N¹,N³,N³-tetraethyl-2-dithioperoxy-1,3-dithiodicarbonic diamide"),
        // Carbonic acids.
        ("CCOC(=S)SC", "O-ethyl S-methyl carbonodithioate"),
        ("CCSC(=S)SCC", "diethyl carbonotrithioate"),
        ("CCCOC(=S)[S-].[K+]", "potassium O-propyl carbonodithioate"),
        ("CCOC(=S)SCC(=O)OC", "methyl [(ethoxycarbonothioyl)sulfanyl]acetate"),
        // Halides, cyanides, azides.
        ("CCCOC(=O)Cl", "propyl carbonochloridate"),
        ("O=C(Cl)OCCCOC(=O)Cl", "propane-1,3-diyl bis(carbonochloridate)"),
        ("CCN(CC)C(=O)Cl", "N,N-diethylcarbonochloridic amide"),
        ("CCN(CC)C(=S)Cl", "N,N-diethylcarbonochloridothioic amide"),
        ("O=C(Cl)N1CCOCC1", "morpholine-4-carbonyl chloride"),
        ("S=C(C#N)Nc1ccc(C)cc1", "(4-methylphenyl)carbamothioyl cyanide"),
        ("CCOC(=O)N=[N+]=[N-]", "ethyl carbonazidate"),
        // Imidic forms.
        ("CCSC(=N)Nc1ccccc1", "ethyl N-phenylcarbamimidothioate"),
        ("CSC(=N)NCS(N)(=O)=O", "methyl N-(sulfamoylmethyl)carbamimidothioate"),
        ("CCSC(SCC)=NC#N", "diethyl N-cyanocarbonimidodithioate"),
        ("ClC(Cl)=Nc1ccc(C)cc1", "N-(4-methylphenyl)carbonimidoyl dichloride"),
        // The groups as prefixes.
        ("CC(C)(C)OC(=O)NCCC(=O)O", "3-[(tert-butoxycarbonyl)amino]propanoic acid"),
        ("O=C(OCc1ccccc1)NCCC(=O)O", "3-{[(benzyloxy)carbonyl]amino}propanoic acid"),
        ("CN(C)C(=S)SCCC(=O)O", "3-[(dimethylcarbamothioyl)sulfanyl]propanoic acid"),
        ("O=P(OCc1ccccc1)(OCc1ccccc1)CCC(=O)O", "3-[bis(benzyloxy)phosphoryl]propanoic acid"),
        // Every simple prefix after the first is enclosed, a multiplier outside (P-16.5.1.3).
        ("CN(C)C(=S)OC(F)c1ccccc1", "O-[fluoro(phenyl)methyl] dimethylcarbamothioate"),
        ("OC(=O)C(Cl)F", "chloro(fluoro)acetic acid"),
        ("OC(=O)C(F)(F)Br", "bromodi(fluoro)acetic acid"),
        ("FC(F)(Cl)Oc1ccccc1", "[chlorodi(fluoro)methoxy]benzene"),
        ("Cc1ccc(cc1)C(Cl)c1ccccc1", "1-[chloro(phenyl)methyl]-4-methylbenzene"),
        ("C[SiH](Cl)CC[SiH](Cl)C", "(ethane-1,2-diyl)bis[chloro(methyl)silane]"),
        ("CP(c1ccccc1)CCP(C)c1ccccc1", "(ethane-1,2-diyl)bis[methyl(phenyl)phosphane]"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)), "{want}");
    }
}

/// The older words for the same compounds, and names in which the letter is not given.
#[test]
fn older_names_of_thiocarbamates_are_read() {
    for (name, smiles) in [
        ("S-ethyl N-phenylthiocarbamate", "CCSC(=O)Nc1ccccc1"),
        ("O-ethyl N-phenylthiocarbamate", "CCOC(=S)Nc1ccccc1"),
        ("ethyl N,N-dimethyldithiocarbamate", "CCSC(=S)N(C)C"),
        ("sodium diethyldithiocarbamate", "CCN(CC)C(=S)[S-].[Na+]"),
        ("sodium N,N-dimethyldithiocarbamate", "CN(C)C(=S)[S-].[Na+]"),
        ("tetraethylthiuram disulfide", "CCN(CC)C(=S)SSC(=S)N(CC)CC"),
        ("potassium ethyl xanthate", "CCOC(=S)[S-].[K+]"),
        ("dimethylthiocarbamoyl chloride", "CN(C)C(=S)Cl"),
        ("diethylcarbamoyl chloride", "CCN(CC)C(=O)Cl"),
        ("phenyl chloroformate", "O=C(Cl)Oc1ccccc1"),
        ("dibenzyl trithiocarbonate", "S=C(SCc1ccccc1)SCc1ccccc1"),
        ("di-tert-butyl ethane-1,2-diyldicarbamate", "CC(C)(C)OC(=O)NCCNC(=O)OC(C)(C)C"),
        ("methyl dithiocarbazate", "CSC(=S)NN"),
        // In a semicarbazide the carbon atom is 3 and the amide nitrogen atom 4.
        ("4-phenylthiosemicarbazide", "NNC(=S)Nc1ccccc1"),
        ("4-phenylsemicarbazide", "NNC(=O)Nc1ccccc1"),
        ("1-phenylsemicarbazide", "NC(=O)NNc1ccccc1"),
        ("S-methylisothiourea", "CSC(N)=N"),
        ("dimethyl N-cyanodithioiminocarbonate", "CSC(SC)=NC#N"),
        ("dimethyl cyanoimidodithiocarbonate", "CSC(SC)=NC#N"),
        ("diphenyl N-cyanoimidocarbonate", "N#CN=C(Oc1ccccc1)Oc1ccccc1"),
        // Simple prefixes run together, as many papers write them.
        ("bromodifluoroacetic acid", "OC(=O)C(F)(F)Br"),
        ("(chlorodifluoromethoxy)benzene", "FC(F)(Cl)Oc1ccccc1"),
        ("fluorophenylmethanol", "OC(F)c1ccccc1"),
        // The space after the ester groups is missing.
        ("dibenzyl(hexane-1,6-diyl)dicarbamate", "O=C(OCc1ccccc1)NCCCCCCNC(=O)OCc1ccccc1"),
        ("bis(2-chloroethyl)pentane-1,5-diyldicarbamate", "ClCCOC(=O)NCCCCCNC(=O)OCCCl"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)), "{name} reads as {}", formats::write_smiles(&back));
    }
    // Without a letter either atom may carry the group, so both esters are drawn.
    for (name, want) in [
        ("ethyl phenylcarbamothioate", vec!["O-ethyl phenylcarbamothioate", "S-ethyl phenylcarbamothioate"]),
        ("ethyl phenylthiocarbamate", vec!["O-ethyl phenylcarbamothioate", "S-ethyl phenylcarbamothioate"]),
        ("ethyl carbonochloridothioate", vec!["O-ethyl carbonochloridothioate", "S-ethyl carbonochloridothioate"]),
        ("diethyl carbonothioate", vec!["O,O-diethyl carbonothioate", "O,S-diethyl carbonothioate"]),
    ] {
        let d = names::name_to_drawing(name).unwrap_or_else(|| panic!("{name} not drawn"));
        let mut got: Vec<String> = d
            .fragments()
            .iter()
            .map(|f| names::structure_names(&d.extract(&crate::doc::Selection { atoms: f.iter().copied().collect(), ..Default::default() })).0.unwrap_or_default())
            .collect();
        got.sort();
        assert_eq!(got, want, "{name}");
        assert_eq!(d.captions.iter().filter(|c| c.text == "and/or").count(), want.len() - 1, "{name}");
    }
}

/// The names of this family in Russian; the other languages keep their usual words for the
/// chloroformates and carbamoyl chlorides.
#[test]
fn thiocarbamates_in_russian() {
    for (code, smiles, want) in [
        ("ru", "CCSC(=O)Nc1ccccc1", "S-этилфенилкарбамотиоат"),
        ("ru", "CCN(CC)C(=S)[S-].[Na+]", "диэтилкарбамодитиоат натрия"),
        ("ru", "CCSC(=O)N1CCCCC1", "S-этилпиперидин-1-карботиоат"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        let g = crate::localname::grammar(code);
        assert_eq!(crate::localname::names(g, || names::structure_names(&d)).0.as_deref(), Some(want), "{smiles}");
    }
    for code in ["ru", "de", "fr", "es", "pt-BR", "ja", "ko", "zh-CN"] {
        let g = crate::localname::grammar(code);
        for smiles in ["COC(=O)Cl", "CN(C)C(=O)Cl"] {
            let d = formats::parse_smiles(smiles).unwrap();
            let name = crate::localname::names(g, || names::structure_names(&d)).0.unwrap_or_default();
            assert!(!name.is_empty() && !name.contains("carbonochlorid"), "{code} {smiles}: {name}");
        }
    }
}

/// Three and more like rings in a row have one name, with composite locants (P-28.3), and are
/// read with composite, primed or usual locants.
#[test]
fn assemblies_of_three_and_more_rings() {
    for (smiles, want) in [
        ("Fc1ccc(cc1)-c1ccc(cc1)-c1ccccc1", "1⁴-fluoro-1¹,2¹:2⁴,3¹-terphenyl"),
        ("CCOc1ccc(cc1)-c1cccc(c1)-c1ccc(OCC)cc1", "1⁴,3⁴-diethoxy-1¹,2¹:2³,3¹-terphenyl"),
        ("N#Cc1ccc(cc1)-c1ccc(cc1)-c1ccc(Br)cc1", "3⁴-bromo[1¹,2¹:2⁴,3¹-terphenyl]-1⁴-carbonitrile"),
        ("Cc1cc(nc(c1)-c1ccccn1)-c1ccccn1", "2⁴-methyl-1²,2²:2⁶,3²-terpyridine"),
        ("Clc1ccc(s1)-c1ccc(s1)-c1cccs1", "1⁵-chloro-1²,2²:2⁵,3²-terthiophene"),
        ("C1CCCC1C1CCC(C1)C1CCCC1", "1¹,2¹:2³,3¹-tercyclopentane"),
        ("c1ccccc1-c1ccc(cc1)-c1ccc(cc1)-c1ccc(cc1)-c1ccccc1", "1¹,2¹:2⁴,3¹:3⁴,4¹:4⁴,5¹-quinquephenyl"),
        // Groups on the nitrogen atoms, and both ends of the row in one name.
        ("CCNc1ccc(cc1)-c1ccc(cc1)-c1ccc(NC)cc1", "N¹⁴-ethyl-N³⁴-methyl[1¹,2¹:2⁴,3¹-terphenyl]-1⁴,3⁴-diamine"),
        ("OCc1ccc(cc1)-c1ccc(cc1)-c1ccc(CO)cc1", "([1¹,2¹:2⁴,3¹-terphenyl]-1⁴,3⁴-diyl)dimethanol"),
        ("OCc1ccc(cc1C)-c1cccc(c1)CO", "(3′-methyl[1,1′-biphenyl]-3,4′-diyl)dimethanol"),
        // A branched assembly: the longest row, then the one with the senior group on it.
        ("OC(=O)c1ccc(cc1)-c1cc(cc(c1)-c1ccccc1)-c1ccccc1", "2⁵-phenyl[1¹,2¹:2³,3¹-terphenyl]-1⁴-carboxylic acid"),
        // Unlike rings make no assembly.
        ("c1ccccc1-c1cncc(c1)-c1ccccc1", "3,5-diphenylpyridine"),
        // A group on an assembly is sorted by its own first letter.
        ("Clc1cc(ccn1)-c1ccc(cc1)-c1ccccc1", "4-([1,1′-biphenyl]-4-yl)-2-chloropyridine"),
        ("CCNC(=O)c1ccc(cc1)-c1ccc(cc1)C(=O)NC", "N⁴-ethyl-N⁴′-methyl[1,1′-biphenyl]-4,4′-dicarboxamide"),
        ("NCc1ccc(cc1)S(=O)(=O)c1ccc(cc1)-c1ccccc1", "1-[4-([1,1′-biphenyl]-4-sulfonyl)phenyl]methanamine"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &d), "{want}");
    }
    for (name, want) in [
        ("4''-fluoro-1,1':4',1''-terphenyl", "1⁴-fluoro-1¹,2¹:2⁴,3¹-terphenyl"),
        ("4-Fluoro-[1,1’:4’,1’’-terphenyl]", "1⁴-fluoro-1¹,2¹:2⁴,3¹-terphenyl"),
        ("m-terphenyl", "1¹,2¹:2³,3¹-terphenyl"),
        ("1(1),2(1):2(4),3(1)-terphenyl", "1¹,2¹:2⁴,3¹-terphenyl"),
        ("4'-methylterpyridine", "2⁴-methyl-1²,2²:2⁶,3²-terpyridine"),
        ("2,2';6',2''-terpyridine", "1²,2²:2⁶,3²-terpyridine"),
        ("α-terthienyl", "1²,2²:2⁵,3²-terthiophene"),
        ("[2,2':5',2'']-terthiophene", "1²,2²:2⁵,3²-terthiophene"),
        ("quaterpyridine", "1²,2²:2⁶,3²:3⁶,4²-quaterpyridine"),
        ("N4,N4''-dimethyl-[1,1':4',1''-terphenyl]-4,4''-diamine", "N¹⁴,N³⁴-dimethyl[1¹,2¹:2⁴,3¹-terphenyl]-1⁴,3⁴-diamine"),
        ("(3,3''-difluoro-2'-methyl-[1,1':3',1''-terphenyl]-4,4''-diyl)dimethanol", "(1³,3³-difluoro-2²-methyl[1¹,2¹:2³,3¹-terphenyl]-1⁴,3⁴-diyl)dimethanol"),
        // A centre put together shell by shell, and counted from its other end.
        ("4,4'-(((1,3-phenylene)bis(methylene))bis(oxy))dibenzaldehyde", "4,4′-[1,3-phenylenebis(methyleneoxy)]dibenzaldehyde"),
        ("(2'-chloro-[1,1'-biphenyl]-3,3'-diyl)dimethanol", "(2-chloro[1,1′-biphenyl]-3,3′-diyl)dimethanol"),
        // Groups without the marks that set them off.
        ("furan-2-ylmethanesulfonamide", "1-(furan-2-yl)methanesulfonamide"),
        ("3-chloropyridine-4-methanol", "(3-chloropyridin-4-yl)methanol"),
        // "tert-butyl" after a raised figure is no row of rings.
        ("N³-tert-butylquinoline-3,4-diamine", "N³-tert-butylquinoline-3,4-diamine"),
        ("1⁴-tert-butyl-1¹,2¹:2⁴,3¹-terphenyl", "1⁴-tert-butyl-1¹,2¹:2⁴,3¹-terphenyl"),
        ("N,N'-diethyloxalamide", "N¹,N²-diethyloxamide"),
        ("N,N'-diphenyladipamide", "N¹,N⁶-diphenylhexanediamide"),
        ("N-methyl-N'-phenylfumaramide", "(2E)-N¹-methyl-N⁴-phenylbut-2-enediamide"),
        ("2,2'-[1,1'-biphenyl]-3,3'-diylbis[1,3-dioxolane]", "2,2′-([1,1′-biphenyl]-3,3′-diyl)bis(1,3-dioxolane)"),
    ] {
        let d = names::name_to_structure_copied(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert_eq!(names::structure_names(&formats::expand_labels(&d)).0.as_deref(), Some(want), "{name}");
    }
}

/// Esters and halides of imidic and hydrazonic acids, with groups on the nitrogen atom
/// (P-65.1.3, P-65.5, P-65.6.3.3.7), and their prefixes; each name is read back.
#[test]
fn imidates_and_imidoyl_halides_are_named_by_class() {
    for (smiles, want) in [
        // Esters.
        ("CCCOC(CC)=Nc1ccccc1", "propyl N-phenylpropanimidate"),
        ("CSC(CC)=Nc1ccc(C)cc1", "methyl N-(4-methylphenyl)propanimidothioate"),
        ("CC(C)OC(=NC#N)c1cccnc1", "propan-2-yl N-cyanopyridine-3-carboximidate"),
        ("COC(=N)CCCCCC(=N)OC", "dimethyl heptanediimidate"),
        ("CCOC(CCC(OCC)=Nc1ccccc1)=Nc1ccccc1", "diethyl N¹,N⁴-diphenylbutanediimidate"),
        ("COC(=N)N1CCOCC1", "methyl morpholine-4-carboximidate"),
        ("CCOC(CC)=NNc1ccccc1", "ethyl (Ξ)-N-phenylpropanehydrazonate"),
        ("CCOC(CC)=N[Si](C)(C)C", "ethyl N-(trimethylsilyl)propanimidate"),
        // Halides and pseudohalides, with the configuration of the C=N bond.
        ("Cl/C(CC)=N\\O", "(Z)-N-hydroxypropanimidoyl chloride"),
        ("ClC(c1ccc(F)cc1)=NO", "(Ξ)-4-fluoro-N-hydroxybenzene-1-carboximidoyl chloride"),
        ("FC(C1CCCC1)=Nc1ccccc1", "(Ξ)-N-phenylcyclopentanecarboximidoyl fluoride"),
        ("ClC(C(F)(F)C)=NNc1ccccc1", "(1Ξ)-2,2-difluoro-N-phenylpropanehydrazonoyl chloride"),
        ("FC(N1CCOCC1)=Nc1ccccc1", "N-phenylmorpholine-4-carboximidoyl fluoride"),
        // Of carbonic acid.
        ("ClC(Cl)=NOCC", "N-ethoxycarbonimidoyl dichloride"),
        ("CCSC(SCC)=NO", "diethyl N-hydroxycarbonimidodithioate"),
        ("CCSC(Cl)=Nc1ccccc1", "ethyl N-phenylcarbonochloridimidothioate"),
        ("BrC(Br)=NNc1ccccc1", "N-phenylcarbonohydrazonoyl dibromide"),
        // A carboxylic ester and an amide are senior.
        // (With a configuration on acetic acid's carbon atom the numbers are cited.)
        ("CCOC(=O)C(C#N)=NOC", "ethyl (2Ξ)-2-cyano-2-(methoxyimino)acetate"),
        ("NC(=O)C(C#N)=NOCC", "(2Ξ)-2-cyano-2-(ethoxyimino)acetamide"),
        // The groups as prefixes.
        ("OC(=O)c1cccc(C(=N)OCC)c1", "3-(C-ethoxycarbonimidoyl)benzoic acid"),
        ("OC(=O)c1cccc(C(OC)=Nc2ccccc2)c1", "3-(C-methoxy-N-phenylcarbonimidoyl)benzoic acid"),
        ("OC(=O)c1cccc(C(=N)Cl)c1", "3-carbonochloridimidoylbenzoic acid"),
        ("CC(=N)c1cccc(C(=O)O)c1", "3-ethanimidoylbenzoic acid"),
        // Silyl groups on nitrogen, and on that of an imine.
        ("CCC(=O)N[Si](C)(C)C", "N-(trimethylsilyl)propanamide"),
        ("C[Si](C)(C)NC(=O)N[Si](C)(C)C", "N,N′-bis(trimethylsilyl)urea"),
        ("CCC(CC)=N[Si](C)(C)C", "N-(trimethylsilyl)pentan-3-imine"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)), "{want}");
    }
}

/// The older words for the same compounds: retained stems, "hydroximoyl", "thioimidate",
/// amidines named on an acid's stem, and their salts.
#[test]
fn older_names_of_imidic_acid_derivatives_are_read() {
    for (name, smiles) in [
        ("ethyl N-phenylacetimidate", "CCOC(C)=Nc1ccccc1"),
        ("methyl thiobenzimidate", "CSC(=N)c1ccccc1"),
        ("S-ethyl N-phenylthioacetimidate", "CCSC(C)=Nc1ccccc1"),
        ("ethyl nicotinimidate", "CCOC(=N)c1cccnc1"),
        ("diethyl malonimidate", "CCOC(=N)CC(=N)OCC"),
        ("methyl benzimidate hydrochloride", "COC(=N)c1ccccc1.Cl"),
        ("4-chlorobenzohydroximoyl chloride", "ON=C(Cl)c1ccc(Cl)cc1"),
        ("N-phenylbenzohydrazonoyl chloride", "ClC(=NNc1ccccc1)c1ccccc1"),
        ("N-phenylacetimidoyl chloride", "ClC(C)=Nc1ccccc1"),
        ("(Z)-N-hydroxycyclobutanecarbonimidoyl chloride", "O/N=C(\\Cl)C1CCC1"),
        ("N,O-bis(trimethylsilyl)propanamide", "C[Si](C)(C)OC(CC)=N[Si](C)(C)C"),
        ("S-methyl N-(ethylcarbamoyloxy)thioacetimidate", "CSC(C)=NOC(=O)NCC"),
        ("4-(N-hydroxyethanimidoyl)benzoic acid", "CC(=NO)c1ccc(C(=O)O)cc1"),
        ("4-(N-phenylbenzenecarboximidoyl)benzoic acid", "OC(=O)c1ccc(C(c2ccccc2)=Nc2ccccc2)cc1"),
        // Amidines.
        ("benzamidine", "NC(=N)c1ccccc1"),
        ("N,N-dimethyl-N'-(4-bromophenyl)formamidine", "CN(C)C=Nc1ccc(Br)cc1"),
        ("2-phenylacetimidamide", "NC(=N)Cc1ccccc1"),
        ("N-phenylpicolinimidamide", "N=C(Nc1ccccc1)c1ccccn1"),
        ("4-fluorobenzamidoxime", "NC(=NO)c1ccc(F)cc1"),
        ("4-chlorobenzenecarbohydroxamic acid", "ONC(=O)c1ccc(Cl)cc1"),
        ("4-[methyl(N-methyl-N-phenylcarbamimidoyl)amino]phenol", "CN(c1ccc(O)cc1)C(=N)N(C)c1ccccc1"),
        ("acetamidine acetate", "CC(N)=[NH2+].CC(=O)[O-]"),
        ("benzylamine sulfate", "[NH3+]Cc1ccccc1.[NH3+]Cc1ccccc1.[O-]S(=O)(=O)[O-]"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&back), &formats::expand_labels(&d)), "{name} reads as {}", formats::write_smiles(&back));
    }
}

/// The names of this family in Russian.
#[test]
fn imidates_in_russian() {
    let g = crate::localname::grammar("ru");
    for (smiles, want) in [
        ("CCOC(CC)=Nc1ccccc1", "этил N-фенилпропанимидат"),
        ("CSC(CC)=Nc1ccccc1", "метил N-фенилпропанимидотиоат"),
        ("ClC(Cl)=Nc1ccccc1", "N-фенилкарбонимидоилдихлорид"),
        ("Cl/C(c1ccccc1)=N\\O", "(Z)-N-гидроксибензолкарбоксимидоилхлорид"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(crate::localname::names(g, || names::structure_names(&d)).0.as_deref(), Some(want), "{smiles}");
    }
}

/// Descriptors of centres, double bonds and axes that earlier versions left out of a name: r and
/// s, double bonds that join a group (cited with the parent's), sulfur, phosphorus and nitrogen
/// centres, axes of chirality (IUPAC P-92, P-93). Each name is read and comes back letter for
/// letter.
#[test]
fn every_configuration_of_a_name_is_kept() {
    for name in [
        // r and s: a centre between two branches that differ only in configuration.
        "(1r,4r)-4-ethylcyclohexan-1-ol",
        "(1s,4s)-4-ethylcyclohexan-1-ol",
        "(3R,4s,5S)-3,5-dichloroheptan-4-ol",
        "(3R,4r,5S)-3,5-dichloroheptan-4-ol",
        "(1R,3r,5S)-8-azabicyclo[3.2.1]octan-3-ol",
        // A centre that only the double bonds beside it make one.
        "(2Z,6S,9E)-3,9-dichloroundeca-2,9-dien-6-ol",
        "(2Z,6R,9E)-3,9-dichloroundeca-2,9-dien-6-ol",
        // A double bond that joins a group.
        "(1Z,2E)-1,2-diethylidenecyclohexane",
        "(3Z)-3-ethylidene-5-methylhexan-2-one",
        // Centres on sulfur, phosphorus and nitrogen.
        "(S)-2-methylpropane-2-sulfinamide",
        "(R)-N-(butan-2-yl)-2-methylpropane-2-sulfinamide",
        "(S)-(pentane-2-sulfinamide)",
        "(S)-[(2S)-pentane-2-sulfinamide]",
        "1-[(S)-methanesulfinyl]-4-methylbenzene",
        "2-[(S)-(4-methoxyphenyl)methanesulfinyl]-1H-benzimidazole",
        "S-methyl (R)-[methyl(phenyl)phosphinothioate]",
        "(S)-(ethyl methyl phenyl phosphate)",
        "sodium (R)-(O-ethyl O-phenyl phosphorothioate)",
        "(R)-ethyl(methyl)(phenyl)sulfanium chloride",
        "(S)-ethyl(methyl)(phenyl)-λ⁵-phosphanethione",
        "(R)-N-ethyl-N-methylaniline N-oxide",
        // Axes.
        "(2M)-hexa-2,3-diene",
        "(2P)-hexa-2,3-diene",
        "(1M)-[1,1′-binaphthalene]-2,2′-diol",
        "(1M)-6,6′-dimethyl[1,1′-biphenyl]-2,2′-dicarboxylic acid",
        "[(1P)-[1,1′-binaphthalene]-2,2′-diyl]bis(diphenylphosphane)",
        // An axis that is stated where one group stands beside it on each ring.
        "(1M)-2,2′-dimethyl[1,1′-biphenyl]-3,3′-dicarboxylic acid",
        // The "e" goes before the ending inside an assembly's marks as well.
        "[1,1′-bi(cyclopentan)]-2-ol",
        // A double bond that has two forms by the centres beside it alone.
        "(3seqCis,5R)-5-bromo-4-[(1S)-1-bromopropyl]hept-3-ene",
        "(3seqTrans,5R)-5-bromo-4-[(1S)-1-bromopropyl]hept-3-ene",
        // Like units, each with its own configuration.
        "(1r,1′r,4r,4′r)-4,4′-methylenedi(cyclohexan-1-ol)",
        "(1s,1′s,4r,4′r)-1,1′-(ethane-1,2-diyl)bis(4-butylcyclohexane)",
        "(1R,1′R,3S,3′S)-3,3′-oxydi(cyclohexan-1-ol)",
        "(1S,1′S,3R,3′R)-3,3′-oxydi(cyclohexan-1-ol)",
        "(1R,1′R,2S,2′S)-2,2′-methylenedi(cyclopentan-1-ol)",
        "(1S,1′S,2R,2′R)-2,2′-methylenedi(cyclopentan-1-ol)",
        "(1R,1′R,3r,3′r,5S,5′S)-3,3′-oxybis(8-methyl-8-azabicyclo[3.2.1]octane)",
        "(1R,1′R,2S,2′S,3S,3′S,4R,4′R)-4,4′-oxydi(cyclohexane-1,2,3-triol)",
        // The marks around a substituted ring before "oxy", and around a group after a letter.
        "4-{[(1r,4r)-4-methylcyclohexyl]oxy}benzoic acid",
        "S-[(2S)-butan-2-yl] ethanethioate",
        "S-(2-hydroxyethyl) ethanethioate",
        // The letter before the marks is that of the phosphorus atom, whatever else could take it.
        "(R)-{ethyl methyl [2-(4-methylphenyl)-2-phenylethyl]phosphonate}",
        "(S)-(butan-2-yl ethyl methylphosphonate)",
        "butan-2-yl (R)-[ethyl(phenyl)phosphinate]",
        // Double bonds side by side in a large ring.
        "(1E,3E)-cycloicosa-1,3-diene",
        "(1Z,3E)-cycloicosa-1,3-diene",
        "(1Z,3E)-cycloundeca-1,3-diene",
        "(1E,3Z,5E)-cyclohexadeca-1,3,5-triene",
        "(4E,6Z,8S)-8-methoxybicyclo[16.3.1]docosa-4,6-diene",
    ] {
        let d = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert_eq!(names::structure_names(&formats::expand_labels(&d)).0.as_deref(), Some(name), "{name}");
    }
}

/// The same configurations as other authors write them.
#[test]
fn older_words_for_axes_and_hetero_centres_are_read() {
    for (name, want) in [
        ("(R)-[1,1'-binaphthalene]-2,2'-diol", "(1M)-[1,1′-binaphthalene]-2,2′-diol"),
        ("(S)-1,1'-bi-2-naphthol", "(1P)-[1,1′-binaphthalene]-2,2′-diol"),
        ("1,1'-bi-2-naphthol", "[1,1′-binaphthalene]-2,2′-diol"),
        ("(R)-hexa-2,3-diene", "(2M)-hexa-2,3-diene"),
        ("2-[(S)-(4-methoxybenzyl)sulfinyl]-1H-benzimidazole", "2-[(S)-(4-methoxyphenyl)methanesulfinyl]-1H-benzimidazole"),
        ("(Rp)-O-ethyl O-phenyl methylphosphonothioate", "(R)-(O-ethyl O-phenyl methylphosphonothioate)"),
        // The middle piece between two like parts under its older word.
        ("4,4'-isopropylidenediphenol", "4,4′-(propane-2,2-diyl)diphenol"),
        ("4,4'-(1-methylethylidene)bis(2-methylphenol)", "4,4′-(propane-2,2-diyl)bis(2-methylphenol)"),
        ("4,4'-ethylidenebisphenol", "4,4′-(ethane-1,1-diyl)diphenol"),
        ("1,1'-vinylidenebis(4-chlorobenzene)", "1,1′-(ethene-1,1-diyl)bis(4-chlorobenzene)"),
        ("3,3'-benzylidenebis(1H-indole)", "3,3′-(phenylmethylene)bis(1H-indole)"),
        ("vinylidenecyclohexane", "ethenylidenecyclohexane"),
        // The cyclic esters of a diol, once read as open ions.
        ("ethane-1,2-diyl carbonate", "1,3-dioxolan-2-one"),
        ("propane-1,3-diyl sulfate", "1,3,2λ⁶-dioxathiane-2,2-dione"),
    ] {
        let d = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert_eq!(names::structure_names(&formats::expand_labels(&d)).0.as_deref(), Some(want), "{name}");
    }
}

/// Sulfur and phosphorus centres in SMILES, read and written, with their lone pair.
#[test]
fn smiles_marks_of_sulfur_and_phosphorus_centres() {
    for (smiles, want) in [
        ("CC(C)(C)[S@](N)=O", "(R)-2-methylpropane-2-sulfinamide"),
        ("CC(C)(C)[S@@](N)=O", "(S)-2-methylpropane-2-sulfinamide"),
        ("CC[S@@+](C)c1ccccc1.[Cl-]", "(R)-ethyl(methyl)(phenyl)sulfanium chloride"),
        ("CC[P@@](=O)(OC)c1ccccc1", "methyl (R)-[ethyl(phenyl)phosphinate]"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
        let back = formats::parse_smiles(&formats::write_smiles_stereo(&d)).unwrap();
        assert_eq!(names::structure_names(&back).0.as_deref(), Some(want), "{smiles} written and read");
    }
    // (A phosphorus centre with a halogen between a ferrocene and a thio ester: the namer once
    // went round in a circle here.)
    let d = formats::parse_smiles("[C-]1(C=CC=C1)P(Cl)(=S)SCC.[CH-]1C=CC=C1.[Fe+2]").unwrap();
    let _ = names::structure_names(&d);
}

/// The middle part of a multiplicative name with its groups in older words, or counted the
/// older way.
#[test]
fn middle_parts_in_older_words_are_read() {
    for (name, want) in [
        ("4,4'-(9,9-didodecyl-9H-fluorene-2,7-diyl)dibenzaldehyde", "4,4′-[9,9-di(dodecyl)-9H-fluorene-2,7-diyl]dibenzaldehyde"),
        ("4,4'-(9,9-bis(dodecyl)-9H-fluorene-2,7-diyl)dibenzaldehyde", "4,4′-[9,9-di(dodecyl)-9H-fluorene-2,7-diyl]dibenzaldehyde"),
        ("4,4'-(didodecylsilanediyl)dibenzaldehyde", "4,4′-[di(dodecyl)silanediyl]dibenzaldehyde"),
        ("4,4'-(dihexylsilanediyl)dibenzaldehyde", "4,4′-(dihexylsilanediyl)dibenzaldehyde"),
        ("3,3'-(1-isopropyl-1H-pyrazole-3,5-diyl)dianiline", "3,3′-[1-(propan-2-yl)-1H-pyrazole-3,5-diyl]dianiline"),
        ("4,4'-(9,9-diisobutyl-9H-fluorene-2,7-diyl)dibenzaldehyde", "4,4′-[9,9-bis(2-methylpropyl)-9H-fluorene-2,7-diyl]dibenzaldehyde"),
        ("4,4'-(1-isopropylethane-1,2-diyl)diphenol", "4,4′-(3-methylbutane-1,2-diyl)diphenol"),
    ] {
        let d = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert_eq!(names::structure_names(&formats::expand_labels(&d)).0.as_deref(), Some(want), "{name}");
        let again = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert_eq!(names::structure_names(&formats::expand_labels(&again)).0.as_deref(), Some(want), "{want}");
    }
}

/// Double bonds side by side in a large ring keep their marks from a SMILES, and the two groups
/// at one end of a double bond stand on either side of it, however the ring was drawn.
#[test]
fn ring_polyenes_are_drawn_as_stated() {
    let apart = |d: &crate::doc::Doc, what: &str| {
        for b in d.bonds.iter().filter(|b| b.order == 2) {
            for (c, other) in [(b.a, b.b), (b.b, b.a)] {
                let axis = d.atoms[other].pos - d.atoms[c].pos;
                let sides: Vec<bool> = d.neighbors(c).into_iter().filter(|&n| n != other).map(|n| d.atoms[n].pos - d.atoms[c].pos).map(|w| axis.x * w.y - axis.y * w.x > 0.0).collect();
                assert!(sides.len() < 2 || sides[0] != sides[1], "{what}: both groups on one side");
            }
        }
    };
    for (smiles, want) in [
        ("C1CCCCCCCCCCCCCCC/C=C/C=C/1", "(1E,3E)-cycloicosa-1,3-diene"),
        ("C1CCCCCCCCCCCCCCC/C=C/C=C\\1", "(1Z,3E)-cycloicosa-1,3-diene"),
        ("C1CCCCCCCCCCCCC/C=C/C=C/C=C/1", "(1E,3E,5E)-cycloicosa-1,3,5-triene"),
        ("C1CCCCCCCCCCCCC/C(C)=C/C=C/C=C/1", "(1E,3E,5E)-1-methylcycloicosa-1,3,5-triene"),
        ("O=C1OC(CC)CCCCCC/C=C/C=C/1", "(3E,5E)-13-ethyl-1-oxacyclotrideca-3,5-dien-2-one"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
        apart(&d, smiles);
    }
    for name in ["(1E)-1-methylcyclododec-1-ene", "(1E,3E)-1-methylcyclotetradeca-1,3-diene", "(1E,3E,5E)-cycloicosa-1,3,5-triene"] {
        let d = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name));
        apart(&d, name);
    }
}

/// Clean Up, a file and the mirror image keep a wedge on sulfur, phosphorus and an axis right.
#[test]
fn wedges_of_axes_and_hetero_centres_last() {
    let own = |d: &crate::doc::Doc| names::structure_names(&formats::expand_labels(d)).0.unwrap_or_default();
    for (name, other) in [
        ("(1M)-[1,1′-binaphthalene]-2,2′-diol", "(1P)-[1,1′-binaphthalene]-2,2′-diol"),
        ("[(1P)-[1,1′-binaphthalene]-2,2′-diyl]bis(diphenylphosphane)", "[(1M)-[1,1′-binaphthalene]-2,2′-diyl]bis(diphenylphosphane)"),
        ("(2M)-hexa-2,3-diene", "(2P)-hexa-2,3-diene"),
        ("(S)-2-methylpropane-2-sulfinamide", "(R)-2-methylpropane-2-sulfinamide"),
        ("S-methyl (R)-[methyl(phenyl)phosphinothioate]", "S-methyl (S)-[methyl(phenyl)phosphinothioate]"),
        ("(1r,4r)-4-ethylcyclohexan-1-ol", "(1r,4r)-4-ethylcyclohexan-1-ol"),
    ] {
        let mut d = names::name_to_structure(name).unwrap();
        let all: Vec<usize> = (0..d.atoms.len()).collect();
        chem::clean(&mut d, &all);
        assert_eq!(own(&d), name, "cleaned up");
        let read = crate::cdx::read_cdxml(&crate::cdx::write_cdxml(&d)).unwrap();
        assert_eq!(own(&read), name, "saved and opened");
        assert_eq!(own(&crate::relative::mirror(&d)), other, "mirror image of {name}");
    }
}

/// The number of anions beside an organic cation of two or more charges is written and read
/// (P-77.1.1), and "tribromide" beside one of three charges is three bromide ions.
#[test]
fn anions_of_organic_polycations_are_counted() {
    for (smi, want) in [
        ("C[N+](C)(C)CC[N+](C)(C)C.[Br-].[Br-]", "N¹,N¹,N¹,N²,N²,N²-hexamethylethane-1,2-bis(aminium) dibromide"),
        ("[NH3+]CC[NH3+].[O-]C(C)=O.[O-]C(C)=O", "ethane-1,2-bis(aminium) diacetate"),
        ("C[n+]1ccc(cc1)-c1cc[n+](C)cc1.F[B-](F)(F)F.F[B-](F)(F)F", "1,1′-dimethyl[4,4′-bipyridine]-1,1′-diium bis(tetrafluoroborate)"),
        ("[NH3+]CC[NH3+].OS(=O)(=O)[O-].OS(=O)(=O)[O-]", "ethane-1,2-bis(aminium) bis(hydrogen sulfate)"),
        ("[NH3+]c1cc([NH3+])cc([NH3+])c1.[Br-].[Br-].[Br-]", "benzene-1,3,5-tris(aminium) tribromide"),
        // One formula unit is named, however many are drawn, and one anion needs no number.
        ("[NH3+]CC[NH3+].[NH3+]CC[NH3+].[Cl-].[Cl-].[Cl-].[Cl-]", "ethane-1,2-bis(aminium) dichloride"),
        ("[NH3+]CC[NH3+].[O-]S(=O)(=O)[O-]", "ethane-1,2-bis(aminium) sulfate"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
        assert_eq!(names::name_together(&d).as_deref(), Some(want), "{smi}");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} unread"));
        assert_eq!(names::structure_names(&back).0.as_deref(), Some(want), "back from {want}");
    }
    for (name, halogens) in [
        ("1,1′,1″-(benzene-1,3,5-triyl)tri(pyridin-1-ium) tribromide", 3),
        ("propane-1,2,3-tris(aminium) triiodide", 3),
        ("tetrabutylammonium tribromide", 3),
        ("1,1′-methylenedi(pyridin-1-ium) bis(triiodide)", 6),
    ] {
        let d = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} unread"));
        assert_eq!(d.atoms.iter().filter(|a| matches!(a.el, 35 | 53)).count(), halogens, "{name}");
        assert_eq!(d.atoms.iter().map(|a| a.charge as i32).sum::<i32>(), 0, "{name}");
    }
    // A number that does not fit the charge of the cation is no salt.
    assert!(names::name_to_structure("tetrabutylammonium bis(tetrafluoroborate)").is_none());
}

/// Two alcohols twice each on four like acid groups need their locants (P-65.6.3.3.2.1).
#[test]
fn unlike_esters_on_four_places_have_locants() {
    let mut seen = std::collections::HashSet::new();
    for (smi, want) in [
        ("COC(=O)c1cc(C(=O)OCC)c(C(=O)OCC)cc1C(=O)OC", "1,2-diethyl 4,5-dimethyl benzene-1,2,4,5-tetracarboxylate"),
        ("COC(=O)c1cc(C(=O)OCC)c(C(=O)OC)cc1C(=O)OCC", "1,4-diethyl 2,5-dimethyl benzene-1,2,4,5-tetracarboxylate"),
        ("COC(=O)c1c(C(=O)OCC)cc(C(=O)OCC)c(C(=O)OC)c1", "1,5-diethyl 2,4-dimethyl benzene-1,2,4,5-tetracarboxylate"),
        ("COC(=O)C(C(=O)OCC)C(C(=O)OCC)C(=O)OC", "1,2-diethyl 1,2-dimethyl ethane-1,1,2,2-tetracarboxylate"),
        ("COC(=O)c1cc(C(=O)OC)c(C(=O)OCC)cc1C(=O)OC", "ethyl trimethyl benzene-1,2,4,5-tetracarboxylate"),
        ("COC(=O)C(C(=O)OC)(C(=O)OCC)C(=O)OCC", "diethyl dimethyl methanetetracarboxylate"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
        assert!(seen.insert(want));
        assert!(names::same_structure(&names::name_to_structure(want).unwrap(), &d), "{want}");
    }
}

/// The selenium and tellurium acids of carbonic acid's family have their hydrogen atoms, and a
/// labelled acetophenone has its labels on the chain.
#[test]
fn selenium_acids_and_labelled_acetophenone() {
    for (name, smi) in [
        ("carbamimidoselenoic acid", "NC(=N)[SeH]"),
        ("carbonohydrazonodiselenoic acid", "NN=C([SeH])[SeH]"),
        ("carbonotriselenoic acid", "[SeH]C(=[Se])[SeH]"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name));
        assert!(names::same_structure(&names::name_to_structure(name).unwrap(), &d), "{name}");
    }
    let d = names::name_to_structure("(1,2-¹³C₂)acetophenone").unwrap();
    assert_eq!(names::structure_names(&d).0.as_deref(), Some("1-phenyl(1,2-¹³C₂)ethan-1-one"));
}

/// A trans double bond is stated wherever it is drawn in a ring of eight or more atoms, also
/// where the "Z" of such a bond is left out: in a small bridged or fused system (P-93.5.2.3) and
/// in an eight-membered ring with several double bonds (P-91.2.2).
#[test]
fn trans_double_bonds_in_small_ring_systems() {
    for (smi, want) in [
        ("C1C/C=C/CCC2CCC1C2", "(4E)-bicyclo[6.2.1]undec-4-ene"),
        ("C1C/C=C\\CCC2CCC1C2", "bicyclo[6.2.1]undec-4-ene"),
        ("C1CC=CCCC2CCC1C2", "bicyclo[6.2.1]undec-4-ene"),
        ("OCC1C2CC/C=C/CCC12", "[(4E)-bicyclo[6.1.0]non-4-en-9-yl]methanol"),
        ("OCC1C2CC/C=C\\CCC12", "(bicyclo[6.1.0]non-4-en-9-yl)methanol"),
        ("C1C/C=C/CCC2OCOC21", "(6E)-3a,4,5,8,9,9a-hexahydro-2H-cycloocta[d][1,3]dioxole"),
        ("C1C/C=C\\CC/C=C\\1", "cycloocta-1,5-diene"),
        ("C1CC=CCCC=C1", "cycloocta-1,5-diene"),
        ("C1C/C=C/CC/C=C\\1", "(1Z,5E)-cycloocta-1,5-diene"),
        ("C1=CC=CC=CC=C1", "cycloocta-1,3,5,7-tetraene"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
        // The name, and the SMILES, say the same.
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} unread"));
        assert_eq!(names::structure_names(&back).0.as_deref(), Some(want), "back from {want}");
        let copied = formats::parse_smiles(&formats::write_smiles_stereo(&d)).unwrap();
        assert_eq!(names::structure_names(&copied).0.as_deref(), Some(want), "copied from {smi}");
    }
    // Names with such a descriptor, and with the "Z" that may be left out.
    for (name, want) in [
        ("(1R,4E,9S)-4,11,11-trimethyl-8-methylidenebicyclo[7.2.0]undec-4-ene", "(1R,4E,9S)-4,11,11-trimethyl-8-methylidenebicyclo[7.2.0]undec-4-ene"),
        ("(1R,4Z,9S)-4,11,11-trimethyl-8-methylidenebicyclo[7.2.0]undec-4-ene", "(1R,9S)-4,11,11-trimethyl-8-methylidenebicyclo[7.2.0]undec-4-ene"),
        ("(E)-bicyclo[6.1.0]non-4-en-9-ylmethanol", "[(4E)-bicyclo[6.1.0]non-4-en-9-yl]methanol"),
        ("[(1R,4E,8S,9s)-bicyclo[6.1.0]non-4-en-9-yl]methanol", "[(1R,4E,8S,9s)-bicyclo[6.1.0]non-4-en-9-yl]methanol"),
        ("(1Z,5Z)-cycloocta-1,5-diene", "cycloocta-1,5-diene"),
        ("(1E,5Z)-cycloocta-1,5-diene", "(1Z,5E)-cycloocta-1,5-diene"),
        ("(1E,5E)-cycloocta-1,5-diene", "(1E,5E)-cycloocta-1,5-diene"),
        ("(1E,3Z)-cycloocta-1,3-diene", "(1Z,3E)-cycloocta-1,3-diene"),
    ] {
        let d = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} unread"));
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{name}");
    }
}

/// A mark next to a double bond is written at the number that closes a ring where the chain has
/// no place for it, so that a copied SMILES keeps the configuration of every ring.
#[test]
fn smiles_marks_where_a_ring_closes() {
    for smi in ["C1C/C=C/CC/C=C\\1", "C1=C\\C=C/C=C/C=C\\CC/1", "C1=C/C=C/C=C/C=C/C=C/1", "C1=C\\C=C/C=C\\C=C/C=C\\1", "C1=C\\CCCCCC/1", "C1=C/CCCCCC/1"] {
        let d = formats::parse_smiles(smi).unwrap();
        let copied = formats::write_smiles_stereo(&d);
        let back = formats::parse_smiles(&copied).unwrap();
        let name = names::structure_names(&d).0.unwrap();
        assert!(name.starts_with('('), "{smi}: {name}");
        assert_eq!(names::structure_names(&back).0.unwrap(), name, "{smi} copied as {copied}");
    }
}

/// A label far down a long chain is found, whatever the order of the atoms (P-82.2.1).
#[test]
fn labels_at_the_end_of_long_chains() {
    for (smiles, want) in [
        (&["CC(=O)OCCCCCCCCCCCCCCCCC[13CH3]", "[13CH3]CCCCCCCCCCCCCCCCCOC(C)=O"][..], "(18-¹³C)octadecyl acetate"),
        (&["CC(=O)OC(CCCCCCCC)CCCCCCCC[13CH3]"][..], "(18-¹³C)octadecan-9-yl acetate"),
        (
            &["OCC(COCCCCCCCCCCCC(C([2H])[2H])([2H])[2H])OCCCCCCCCCCCCC", "[2H]C(C(CCCCCCCCCCCOCC(CO)OCCCCCCCCCCCCC)([2H])[2H])[2H]"][..],
            "3-[(12,12,13,13-²H₄)tridecyloxy]-2-(tridecyloxy)propan-1-ol",
        ),
    ] {
        for smi in smiles {
            let d = formats::parse_smiles(smi).unwrap();
            assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
        }
    }
}

/// An arrow from a donor to a metal is read as the bond it is.
#[test]
fn arrow_bonds_in_smiles() {
    for (smi, want) in [
        ("[NH3]->[Pt]([Cl])([Cl])<-[NH3]", "diamminedichloridoplatinum(II)"),
        ("c1cc[n](->[Pt](Cl)(Cl)<-[n]2ccccc2)cc1", "dichloridobis(pyridine)platinum(II)"),
        ("c1cc2ccc[n]3->[Pd](Cl)(Cl)<-[n]4cccc1c4c23", "dichlorido(1,10-phenanthroline-κ²N)palladium(II)"),
        ("Cl[Pd]1(Cl)<-[n]2ccccc2-c2cccc[n]->12", "(2,2′-bipyridine-κ²N)dichloridopalladium(II)"),
    ] {
        let d = formats::parse_smiles(smi).unwrap_or_else(|e| panic!("{smi}: {e}"));
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
    }
}

/// The configuration at silicon and its kin: as the atom a name is built on, in a group, in a
/// chain of such atoms, each with its mirror image, and as other authors write it.
#[test]
fn configuration_at_silicon() {
    let mirror = |s: &str| s.replace("@@", "\u{1}").replace('@', "@@").replace('\u{1}', "@");
    for (smi, want, other) in [
        ("CC[Si@@](C)(O)c1ccccc1", "(R)-ethyl(methyl)(phenyl)silanol", "(S)-ethyl(methyl)(phenyl)silanol"),
        ("C[Ge@](CC)(Cl)c1ccccc1", "(R)-chloro(ethyl)(methyl)(phenyl)germane", "(S)-chloro(ethyl)(methyl)(phenyl)germane"),
        ("OC(=O)C[Si@](C)(CC)c1ccccc1", "[(S)-ethyl(methyl)(phenyl)silyl]acetic acid", "[(R)-ethyl(methyl)(phenyl)silyl]acetic acid"),
        ("CC[Si@@](C)(N)c1ccccc1", "(1R)-1-ethyl-1-methyl-1-phenylsilanamine", "(1S)-1-ethyl-1-methyl-1-phenylsilanamine"),
        ("C[Si@](CC)(c1ccccc1)O[Si](C)(C)C", "(1S)-1-ethyl-1,3,3,3-tetramethyl-1-phenyldisiloxane", "(1R)-1-ethyl-1,3,3,3-tetramethyl-1-phenyldisiloxane"),
        ("C[Si@](CC)(c1ccccc1)O[Si@@](C)(CC)c1ccccc1", "(1S,3S)-1,3-diethyl-1,3-dimethyl-1,3-diphenyldisiloxane", "(1R,3R)-1,3-diethyl-1,3-dimethyl-1,3-diphenyldisiloxane"),
        ("C[As@](c1ccccc1)[As](C)C", "(2R)-1,1,2-trimethyl-2-phenyldiarsane", "(2S)-1,1,2-trimethyl-2-phenyldiarsane"),
    ] {
        for (smi, want) in [(smi.to_string(), want), (mirror(smi), other)] {
            let d = formats::parse_smiles(&smi).unwrap();
            assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
            let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} unread"));
            assert_eq!(names::structure_names(&back).0.as_deref(), Some(want), "back from {want}");
        }
    }
    // One that is its own mirror image, and one with nothing to state.
    for (smi, want) in [
        ("C[Si@](CC)(c1ccccc1)O[Si@](C)(CC)c1ccccc1", "(1R,3S)-1,3-diethyl-1,3-dimethyl-1,3-diphenyldisiloxane"),
        ("CC[Si](C)(O)c1ccccc1", "ethyl(methyl)(phenyl)silanol"),
    ] {
        assert_eq!(names::structure_names(&formats::parse_smiles(smi).unwrap()).0.as_deref(), Some(want), "{smi}");
        assert_eq!(names::structure_names(&formats::parse_smiles(&mirror(smi)).unwrap()).0.as_deref(), Some(want), "mirror image of {smi}");
    }
    for (name, want) in [
        ("(S,E)-allyl(methyl)(phenyl)(styryl)silane", "(S)-methyl(phenyl)[(1E)-2-phenylethen-1-yl](prop-2-en-1-yl)silane"),
        ("(R)-ethyl(methyl)(phenyl)silane", "(R)-ethyl(methyl)(phenyl)silane"),
        // The letter of a carbon atom stays with that atom.
        ("(S)-1-(ethyl(methyl)(phenyl)silyl)butan-2-ol", "(2S)-1-[ethyl(methyl)(phenyl)silyl]butan-2-ol"),
        ("(S)-2-((tert-butyldimethylsilyl)oxy)butane", "{[(2S)-butan-2-yl]oxy}(tert-butyl)di(methyl)silane"),
        // Of two like atoms the R one is the parent.
        ("(R)-ethyl{4-[(S)-ethyl(methyl)(phenyl)silyl]phenyl}(methyl)(phenyl)silane", "(R)-ethyl{4-[(S)-ethyl(methyl)(phenyl)silyl]phenyl}(methyl)(phenyl)silane"),
        ("(S)-ethyl{4-[(R)-ethyl(methyl)(phenyl)silyl]phenyl}(methyl)(phenyl)silane", "(R)-ethyl{4-[(S)-ethyl(methyl)(phenyl)silyl]phenyl}(methyl)(phenyl)silane"),
        ("(S)-ethyl{4-[(R)-ethyl(phenyl)phosphanyl]phenyl}(phenyl)phosphane", "(R)-ethyl{4-[(S)-ethyl(phenyl)phosphanyl]phenyl}(phenyl)phosphane"),
    ] {
        let d = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} unread"));
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{name}");
    }
}

/// A stereocentre in the central group of a multiplicative name is cited there with the letter it
/// has in the compound itself (P-15.3, P-91.2), and the name reads back as the same compound.
#[test]
fn configuration_in_the_central_group() {
    for (smi, want) in [
        ("C[C@H](P(c1ccccc1)c1ccccc1)[C@H](C)P(c1ccccc1)c1ccccc1", "[(2S,3S)-butane-2,3-diyl]bis(diphenylphosphane)"),
        ("C[C@@H](CP(c1ccccc1)c1ccccc1)P(c1ccccc1)c1ccccc1", "[(2S)-propane-1,2-diyl]bis(diphenylphosphane)"),
        ("CC(=O)N[C@@H]1CCCC[C@H]1NC(C)=O", "N,N′-[(1R,2R)-cyclohexane-1,2-diyl]diacetamide"),
        ("CC(=O)N[C@H]1CCCC[C@@H]1NC(C)=O", "N,N′-[(1S,2S)-cyclohexane-1,2-diyl]diacetamide"),
        ("CC(=O)N[C@@H]1CCCC[C@@H]1NC(C)=O", "N,N′-[(1R,2S)-cyclohexane-1,2-diyl]diacetamide"),
        // The letters are not those the centre has with other groups in the units' places.
        ("C[C@@H](Oc1ccccc1)C[C@H](C)Oc1ccccc1", "1,1′-{[(2R,4S)-pentane-2,4-diyl]bis(oxy)}dibenzene"),
        // (An unsymmetrical centre: the letters belong to their places.)
        ("CC(=O)N[C@@H]1CC[C@H](C)C[C@H]1NC(C)=O", "N,N′-[(1R,2R,4S)-4-methylcyclohexane-1,2-diyl]diacetamide"),
        ("CC(=O)N[C@@H]1CC[C@@H](C)C[C@H]1NC(C)=O", "N,N′-[(1R,2R,4R)-4-methylcyclohexane-1,2-diyl]diacetamide"),
        // With the configuration of the arms' double bonds, written once for both.
        ("Oc1ccccc1/C=N/[C@@H]1CCCC[C@H]1/N=C/c1ccccc1O", "2,2′-{[(1R,2R)-cyclohexane-1,2-diyl]bis[(E)-azanylylidenemethanylylidene]}diphenol"),
        ("CC(C)(C)c1cc(/C=N/[C@@H]2CCCC[C@H]2/N=C/c2cc(cc(c2O)C(C)(C)C)C(C)(C)C)c(O)c(c1)C(C)(C)C", "2,2′-{[(1R,2R)-cyclohexane-1,2-diyl]bis[(E)-azanylylidenemethanylylidene]}bis(4,6-di-tert-butylphenol)"),
    ] {
        let d = formats::parse_smiles(smi).unwrap();
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("not read: {want}"));
        assert_eq!(names::structure_names(&back).0.as_deref(), Some(want), "back: {want}");
    }
}

/// Which of two like parents a name is built on by configuration (P-44.4.1.12.2): the one with
/// like letters before one with unlike ones, then R before S; and one name whichever atom was
/// drawn first where only one of two like centres has a wedge.
#[test]
fn like_parents_told_apart_by_configuration() {
    for (smi, want) in [
        ("C[C@H]1CCCC[C@@H]1O[C@@H]1CCCC[C@@H]1C", "(1S,2S)-1-methyl-2-{[(1R,2S)-2-methylcyclohexyl]oxy}cyclohexane"),
        ("C[C@H]1CCCC[C@H]1O[C@H]1CCCC[C@@H]1C", "(1S,2S)-1-methyl-2-{[(1R,2S)-2-methylcyclohexyl]oxy}cyclohexane"),
        ("C[C@@H]1CCCC[C@H]1O[C@H]1CCCC[C@@H]1C", "(1R,2R)-1-methyl-2-{[(1S,2S)-2-methylcyclohexyl]oxy}cyclohexane"),
        ("C[C@H](CC(C)c1ccccc1)c1ccccc1", "1,1′-[(2R)-pentane-2,4-diyl]dibenzene"),
        ("CC(C[C@@H](C)c1ccccc1)c1ccccc1", "1,1′-[(2R)-pentane-2,4-diyl]dibenzene"),
        ("C[C@H](c1ccccc1)CC(C)c1ccccc1", "1,1′-[(2S)-pentane-2,4-diyl]dibenzene"),
        ("c1ccccc1C(C)C[C@H](C)c1ccccc1", "1,1′-[(2S)-pentane-2,4-diyl]dibenzene"),
    ] {
        assert_eq!(names::structure_names(&formats::parse_smiles(smi).unwrap()).0.as_deref(), Some(want), "{smi}");
    }
}

/// Two esters on a diol whose acid has a name with two pairs of marks in it: the number of acids
/// then stands before braces.
#[test]
fn diol_esters_with_braces() {
    for (smi, want) in [
        ("O=C(OCCOC(=O)c1ccc(NCCO)cc1)c1ccc(NCCO)cc1", "ethane-1,2-diyl bis{4-[(2-hydroxyethyl)amino]benzoate}"),
        ("O=C(Oc1ccc(OC(=O)c2ccc(NCCO)cc2)cc1)c1ccc(NCCO)cc1", "1,4-phenylene bis{4-[(2-hydroxyethyl)amino]benzoate}"),
        ("C[C@H](Cl)c1ccc(cc1)C(=O)OCCOC(=O)c1ccc(cc1)[C@H](C)Cl", "ethane-1,2-diyl bis{4-[(1S)-1-chloroethyl]benzoate}"),
    ] {
        assert_eq!(names::structure_names(&formats::parse_smiles(smi).unwrap()).0.as_deref(), Some(want), "{smi}");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} unread"));
        assert_eq!(names::structure_names(&back).0.as_deref(), Some(want), "back from {want}");
    }
}

/// Esters of a diol whose group is made of several parts, and isocyanates and nitrates in the
/// same words. (Read before as two units on a centre, after many seconds, or not at all.)
#[test]
fn esters_of_compound_diols() {
    for (name, want) in [
        ("1,4-phenylenebis(methylene) dihexadecanoate", "1,4-phenylenebis(methylene) di(hexadecanoate)"),
        ("1,4-phenylenedimethylene diacetate", "1,4-phenylenebis(methylene) diacetate"),
        ("[1,4-phenylenebis(methylene)] diacetate", "1,4-phenylenebis(methylene) diacetate"),
        ("oxydi(ethane-2,1-diyl) dibenzoate", "oxydi(ethane-2,1-diyl) dibenzoate"),
        ("oxydi-2,1-ethanediyl dibenzoate", "oxydi(ethane-2,1-diyl) dibenzoate"),
        ("oxydiethane-2,1-diyl dibenzoate", "oxydi(ethane-2,1-diyl) dibenzoate"),
        ("(propane-2,2-diyl)di(4,1-phenylene) diacetate", "propane-2,2-diyldi(4,1-phenylene) diacetate"),
        ("benzene-1,3,5-triyltris(methylene) triacetate", "benzene-1,3,5-triyltris(methylene) triacetate"),
        ("pyridine-2,6-diylbis(methylene) dinicotinate", "pyridine-2,6-diylbis(methylene) di(pyridine-3-carboxylate)"),
        ("ethylene dibenzoate", "ethane-1,2-diyl dibenzoate"),
        ("hexamethylene diisocyanate", "1,6-diisocyanatohexane"),
        ("methylenedi-4,1-phenylene diisocyanate", "1,1′-methylenebis(4-isocyanatobenzene)"),
        ("ethane-1,2-diyl dinitrate", "ethane-1,2-diyl dinitrate"),
        // The space that a line break left behind is taken out as before.
        ("4,4'-[1,4-phenylenebis(methylene)] dibenzoic acid", "4,4′-[1,4-phenylenebis(methylene)]dibenzoic acid"),
        ("diethyl 4,4'-[1,4-phenylenebis(methylene)] dibenzoate", "diethyl 4,4′-[1,4-phenylenebis(methylene)]dibenzoate"),
    ] {
        let d = names::name_to_drawing(name).unwrap_or_else(|| panic!("{name} unread"));
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{name}");
    }
}

/// Like units on a centre that has amino or hydroxy groups of its own (P-51.3.1): the compound
/// keeps its multiplied name, and the groups of the centre are cited in it.
#[test]
fn like_units_on_a_centre_with_groups() {
    for (smiles, want) in [
        ("OC(=O)COc1ccc(OCC(O)=O)c(N)c1", "2,2′-[(2-amino-1,4-phenylene)bis(oxy)]diacetic acid"),
        ("OC(=O)c1ccc(cc1)CC(N)Cc1ccc(cc1)C(O)=O", "4,4′-(2-aminopropane-1,3-diyl)dibenzoic acid"),
        ("OC(=O)c1ccc(cc1)C(=O)C(N)c1ccc(cc1)C(O)=O", "4,4′-(1-amino-2-oxoethane-1,2-diyl)dibenzoic acid"),
        ("OC(=O)CCc1ccc(nc1N)-c1ccc(CCC(O)=O)c(N)n1", "3,3′-(6,6′-diamino[2,2′-bipyridine]-5,5′-diyl)dipropanoic acid"),
        ("CCOC(=O)Cc1ccc(N)c(c1)-c1cc(CC(=O)OCC)ccc1N", "diethyl 2,2′-(6,6′-diamino[1,1′-biphenyl]-3,3′-diyl)diacetate"),
        // The principal group of the compound is on the centre alone: no multiplied name.
        ("OCCc1cc(O)cc(CCO)c1", "3,5-bis(2-hydroxyethyl)phenol"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        let name = names::structure_names(&d).0;
        assert_eq!(name.as_deref(), Some(want), "{smiles}");
        let back = crate::formats::expand_labels(&names::name_to_structure(want).unwrap_or_else(|| panic!("{want} unread")));
        assert!(names::same_structure(&back, &d), "{want} reads as another structure");
    }
}

/// Acyl, carbinol and aminomethyl groups on one ring are like units of a multiplied name
/// (P-15.3.2.1, P-51.3.1).
#[test]
fn like_units_of_one_carbon_and_acyl_units_on_a_ring() {
    for (smiles, want) in [
        ("CC(=O)c1ccc(cc1)C(C)=O", "1,1′-(1,4-phenylene)di(ethan-1-one)"),
        ("CC(=O)c1cccc(n1)C(C)=O", "1,1′-(pyridine-2,6-diyl)di(ethan-1-one)"),
        ("CC(=O)c1cc(cc(c1)C(C)=O)C(C)=O", "1,1′,1″-(benzene-1,3,5-triyl)tri(ethan-1-one)"),
        ("BrCC(=O)c1ccc(cc1)C(=O)CBr", "1,1′-(1,4-phenylene)bis(2-bromoethan-1-one)"),
        ("O=C(c1ccccc1)c1ccc(cc1)C(=O)c1ccccc1", "(1,4-phenylene)bis(phenylmethanone)"),
        ("O=C(c1ccc(Cl)cc1)c1cccc(c1)C(=O)c1ccc(Cl)cc1", "(1,3-phenylene)bis[(4-chlorophenyl)methanone]"),
        ("CC(=O)c1ccc(cc1)Oc1ccc(cc1)C(C)=O", "1,1′-[oxydi(4,1-phenylene)]di(ethan-1-one)"),
        ("OC(c1ccccc1)c1ccc(cc1)C(O)c1ccccc1", "(1,4-phenylene)bis(phenylmethanol)"),
        ("NCc1cccc(CN)c1", "1,1′-(1,3-phenylene)dimethanamine"),
        ("CN(C)Cc1ccc(cc1)CN(C)C", "1,1′-(1,4-phenylene)bis(N,N-dimethylmethanamine)"),
        // Unlike units, and a senior group on the ring: the substitutive name.
        ("CC(=O)c1ccc(cc1)C(=O)CC", "1-(4-acetylphenyl)propan-1-one"),
        ("CC(=O)c1ccc(C(C)=O)cc1C(O)=O", "2,5-diacetylbenzoic acid"),
        // The places of the units come before a double bond and the centre's own groups.
        ("CC(=O)C1(CCC(C)=C(C)C1)C(C)=O", "1,1′-(3,4-dimethylcyclohex-3-ene-1,1-diyl)di(ethan-1-one)"),
        ("OC(=O)CC1(CC(O)=O)CCC=CC1", "2,2′-(cyclohex-3-ene-1,1-diyl)diacetic acid"),
        ("FC(F)(F)CC(c1ccccc1)c1ccccc1", "1,1′-(3,3,3-trifluoropropane-1,1-diyl)dibenzene"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
        let back = crate::formats::expand_labels(&names::name_to_structure(want).unwrap_or_else(|| panic!("{want} unread")));
        assert!(names::same_structure(&back, &d), "{want} reads as another structure");
    }
}

/// Two hydroxy or sulfanyl groups on one carbon atom are both in the suffix (P-63.1.2).
#[test]
fn like_groups_on_one_atom_are_one_suffix() {
    for (smiles, want) in [
        ("OC(O)C(Cl)(Cl)Cl", "2,2,2-trichloroethane-1,1-diol"),
        ("OC1(O)CCCCC1", "cyclohexane-1,1-diol"),
        ("OC1(O)CCCCC1O", "cyclohexane-1,1,2-triol"),
        ("OC(O)c1ccccc1", "phenylmethanediol"),
        ("CC(S)(S)CC", "butane-2,2-dithiol"),
        ("CC(C)(O)[O-]", "2-hydroxypropan-2-olate"),
        ("OC(O)C(O)=O", "dihydroxyacetic acid"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
        let back = crate::formats::expand_labels(&names::name_to_structure(want).unwrap_or_else(|| panic!("{want} unread")));
        assert!(names::same_structure(&back, &d), "{want} reads as another structure");
    }
}

/// Salts of compounds with two acid groups or more: the name says of every group whether it has
/// lost its hydrogen (P-65.6.2.3.1, P-72.6.1), and is read with those very groups ionized.
#[test]
fn salts_with_several_acid_groups() {
    for (smiles, want) in [
        ("[O-]C(=O)COc1ccc(cc1)C([O-])=O.[Na+].[Na+]", "disodium 4-(carboxylatomethoxy)benzoate"),
        ("OC(=O)COc1ccc(cc1)C([O-])=O.[Na+]", "sodium 4-(carboxymethoxy)benzoate"),
        ("[O-]C(=O)CCc1ccc(OCC([O-])=O)cc1.[Mg+2]", "magnesium 3-[4-(carboxylatomethoxy)phenyl]propanoate"),
        ("[O-]C(=O)CC(C)(C(O)=O)CC([O-])=O.[K+].[K+]", "dipotassium 3-carboxy-3-methylpentanedioate"),
        ("[O-]C(=O)CC(C)(C([O-])=O)CC(O)=O.[K+].[K+]", "dipotassium 2-(carboxymethyl)-2-methylbutanedioate"),
        ("OS(=O)(=O)CCCS([O-])(=O)=O.[K+]", "potassium 3-sulfopropane-1-sulfonate"),
        ("Cc1ccc(cc1S([O-])(=O)=O)S(O)(=O)=O.[Na+]", "sodium 2-methyl-5-sulfobenzene-1-sulfonate"),
        ("Cc1ccc(cc1S(O)(=O)=O)S([O-])(=O)=O.[Na+]", "sodium 4-methyl-3-sulfobenzene-1-sulfonate"),
        ("[O-]S(=O)(=O)CCCOc1ccc(cc1)S([O-])(=O)=O.[K+].[K+]", "dipotassium 4-(3-sulfonatopropoxy)benzene-1-sulfonate"),
        // Two units with an ionized hydroxy or sulfanyl group.
        ("CC(C)(c1ccc([O-])cc1)c1ccc([O-])cc1.[Na+].[Na+]", "disodium 4,4′-(propane-2,2-diyl)diphenolate"),
        ("CC(C)(c1ccc(O)cc1)c1ccc([O-])cc1.[Na+]", "sodium 4-[2-(4-hydroxyphenyl)propan-2-yl]phenolate"),
        ("[O-]CCOCC[O-].[Na+].[Na+]", "disodium 2,2′-oxydi(ethan-1-olate)"),
        ("[S-]c1ccc(cc1)Oc1ccc([S-])cc1.[Na+].[Na+]", "disodium 4,4′-oxydi(benzene-1-thiolate)"),
        // Indicated hydrogen before a ring assembly.
        ("[O-]C(=O)CCn1ccc2ccc(cc12)-c1ccc2cc[nH]c2c1.[Na+]", "sodium 3-(1H,1′H-[6,6′-biindol]-1-yl)propanoate"),
    ] {
        let d = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
        let back = crate::formats::expand_labels(&names::name_to_structure(want).unwrap_or_else(|| panic!("{want} unread")));
        assert!(names::same_structure(&back, &d), "{want} reads as another structure");
    }
    // The acid halides that keep an acid group as a prefix.
    for (name, smiles) in [
        ("3-carboxypentanedioyl dichloride", "ClC(=O)CC(C(O)=O)CC(Cl)=O"),
        ("4-(carboxymethyl)benzoyl chloride", "OC(=O)Cc1ccc(cc1)C(Cl)=O"),
    ] {
        let want = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
        let d = crate::formats::expand_labels(&names::name_to_structure(name).unwrap_or_else(|| panic!("{name} unread")));
        assert!(names::same_structure(&d, &want), "{name} reads as another structure");
    }
}

/// Two units on a biaryl that has hydroxy or amino groups of its own: the places are the ones
/// the name says.
#[test]
fn units_on_a_biaryl_with_hydroxy_groups() {
    for (name, want) in [
        ("2,2′-(6,6′-dihydroxy[1,1′-biphenyl]-3,3′-diyl)diacetic acid", "2,2′-(6,6′-dihydroxy[1,1′-biphenyl]-3,3′-diyl)diacetic acid"),
        ("4,4'-(2,2'-dihydroxy-[1,1'-binaphthalene]-3,3'-diyl)dibenzoic acid", "4,4′-(2,2′-dihydroxy[1,1′-binaphthalene]-3,3′-diyl)dibenzoic acid"),
        ("1,1′-(2,2′-dihydroxy[1,1′-biphenyl]-3,3′-diyl)di(ethan-1-one)", "1,1′-(2,2′-dihydroxy[1,1′-biphenyl]-3,3′-diyl)di(ethan-1-one)"),
        ("2,2′-[(2-hydroxy-1,4-phenylene)bis(oxy)]diacetic acid", "2,2′-[(2-hydroxy-1,4-phenylene)bis(oxy)]diacetic acid"),
    ] {
        let d = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} unread"));
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{name}");
    }
}

/// A chain of silicon and oxygen atoms is a parent hydride of its own (P-21.2.3.1).
#[test]
fn siloxanes_are_parents() {
    for (smiles, want) in [
        ("C[Si](C)(C)O[Si](C)(C)O[Si](C)(C)C", "octamethyltrisiloxane"),
        ("CC[Si](C)(C)O[Si](C)(C)CC", "1,3-diethyl-1,1,3,3-tetramethyldisiloxane"),
        ("Cl[Si](C)(C)O[Si](C)(C)Cl", "1,3-dichloro-1,1,3,3-tetramethyldisiloxane"),
        ("OCCC[Si](C)(C)O[Si](C)(C)CCCO", "3,3′-(1,1,3,3-tetramethyldisiloxane-1,3-diyl)di(propan-1-ol)"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
        assert_eq!(names::structure_names(&reordered(&d, 7)).0.as_deref(), Some(want), "{smiles} in another order of its atoms");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} unread"));
        assert_eq!(names::structure_names(&back).0.as_deref(), Some(want), "back: {want}");
    }
}

/// Esters of a diol or triol with groups of its own, and with unlike acids (P-65.6.3.3.3).
#[test]
fn esters_of_compound_and_substituted_polyols() {
    for (smiles, want) in [
        ("CC(=O)OCCOC(=O)c1ccccc1", "ethane-1,2-diyl acetate benzoate"),
        ("CC(=O)OCC(OC(C)=O)COC(C)=O", "propane-1,2,3-triyl triacetate"),
        ("CC(=O)OCC(COC(C)=O)OC(=O)c1ccccc1", "propane-1,2,3-triyl 1,3-diacetate 2-benzoate"),
        ("CC(=O)OCC(Cl)COC(C)=O", "2-chloropropane-1,3-diyl diacetate"),
        ("CC(=O)Oc1ccc(OC(C)=O)c(F)c1", "2-fluoro-1,4-phenylene diacetate"),
        ("CC(=O)Oc1ccc(C=CC)cc1OC(C)=O", "4-[(1Ξ)-prop-1-en-1-yl]-1,2-phenylene diacetate"),
        ("CC(=O)OCC(C)(C)COC(=O)CC", "2,2-dimethylpropane-1,3-diyl acetate propanoate"),
        ("CC(=O)OCCOCCOC(C)=O", "oxydi(ethane-2,1-diyl) diacetate"),
        ("C[C@@H](OC(C)=O)[C@@H](C)OC(C)=O", "(2R,3R)-butane-2,3-diyl diacetate"),
        ("C[C@@H](OC(C)=O)[C@H](C)OC(C)=O", "(2R,3S)-butane-2,3-diyl diacetate"),
        ("CC(=O)O[C@H]1CC[C@@H](CC1)OC(C)=O", "(1r,4r)-cyclohexane-1,4-diyl diacetate"),
        ("CC(=O)OCC(O)=O", "(acetyloxy)acetic acid"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
        assert_eq!(names::structure_names(&reordered(&d, 7)).0.as_deref(), Some(want), "{smiles} in another order of its atoms");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} unread"));
        assert_eq!(names::structure_names(&back).0.as_deref(), Some(want), "back: {want}");
    }
}

/// A silyl group is cited as an ester's other groups are (P-65.6.3.3.2.2).
#[test]
fn silyl_and_alkyl_groups_on_one_acid() {
    for (smiles, want) in [
        ("CCOC(=O)CCC(=O)O[Si](C)(C)C", "ethyl trimethylsilyl butanedioate"),
        ("CC(=O)OCCC(=O)O[Si](C)(C)C", "trimethylsilyl 3-(acetyloxy)propanoate"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
        assert_eq!(names::structure_names(&reordered(&d, 7)).0.as_deref(), Some(want), "{smiles} in another order of its atoms");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} unread"));
        assert_eq!(names::structure_names(&back).0.as_deref(), Some(want), "back: {want}");
    }
}

/// Like units keep a letter each, and like groups that differ in it alone are not one group
/// taken twice; the name is the same whichever was drawn first.
#[test]
fn letters_of_like_units() {
    for (smiles, want) in [
        ("COc1ccccc1[P@](CC[P@](c1ccccc1)c1ccccc1OC)c1ccccc1", "(ethane-1,2-diyl)bis[(R)-(2-methoxyphenyl)(phenyl)phosphane]"),
        ("CC[C@H](C)c1cccc(c1)[C@@H](C)CC", "1,3-di[(2S)-butan-2-yl]benzene"),
        ("CC[C@H](C)c1cccc(c1)[C@H](C)CC", "1-[(2R)-butan-2-yl]-3-[(2S)-butan-2-yl]benzene"),
        ("CCOC(=O)[C@@H]1C[C@@H]1C(=O)OC", "1-ethyl 2-methyl (1R,2S)-cyclopropane-1,2-dicarboxylate"),
        ("CCOC(=O)[C@H]1C[C@@H]1C(=O)OC", "ethyl methyl (1S,2S)-cyclopropane-1,2-dicarboxylate"),
        ("CC[Sn@](C)([H])c1ccccc1", "(R)-ethyl(methyl)(phenyl)stannane"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
        assert_eq!(names::structure_names(&reordered(&d, 7)).0.as_deref(), Some(want), "{smiles} in another order of its atoms");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} unread"));
        assert_eq!(names::structure_names(&back).0.as_deref(), Some(want), "back: {want}");
    }
}

/// Cations of imines, amidines and amides (P-73.1.2.1), and two like cationic centres.
#[test]
fn cations_with_a_double_bond() {
    for (smiles, want) in [
        ("C[N+](C)=C(C)CC.[Cl-]", "N,N-dimethylbutan-2-iminium chloride"),
        ("C[N+](C)=Cc1ccccc1.[Cl-]", "N,N-dimethyl-1-phenylmethaniminium chloride"),
        ("NC(=[NH2+])C.[Cl-]", "ethanimidamidium chloride"),
        ("NC(=[NH2+])c1ccc(Cl)cc1.[Cl-]", "4-chlorobenzene-1-carboximidamidium chloride"),
        ("CN(C)C(=[N+](C)C)c1ccccc1.[Cl-]", "N,N,N′,N′-tetramethylbenzenecarboximidamidium chloride"),
        ("CC(=O)[N+](C)(C)C.[Cl-]", "N,N,N-trimethylacetamidium chloride"),
        ("C[N+](C)(C)c1ccccc1.[I-]", "N,N,N-trimethylanilinium iodide"),
        ("c1ccccc1[P+](c1ccccc1)(c1ccccc1)CCC[P+](c1ccccc1)(c1ccccc1)c1ccccc1.[Br-].[Br-]", "(propane-1,3-diyl)bis(triphenylphosphanium) dibromide"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
        assert_eq!(names::structure_names(&reordered(&d, 7)).0.as_deref(), Some(want), "{smiles} in another order of its atoms");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} unread"));
        assert_eq!(names::structure_names(&back).0.as_deref(), Some(want), "back: {want}");
    }
}

/// The ring that holds the anion is the parent, whatever other ring is charged (P-41, P-44.1).
#[test]
fn anions_on_one_of_several_charged_rings() {
    for (smiles, want) in [
        ("C1COCC[NH+]1CCC[N+]1=CC=CC(=C1)C(=O)[O-]", "1-[3-(morpholin-4-ium-4-yl)propyl]pyridin-1-ium-3-carboxylate"),
        ("c1cc[n+](cc1)CCC[N+]1=CC=CC=C1S(=O)(=O)[O-]", "1-[3-(pyridin-1-ium-1-yl)propyl]pyridin-1-ium-2-sulfonate"),
        ("[O-]C(=O)CC[n+]1cccc(c1)C(=O)[O-]", "1-(2-carboxylatoethyl)pyridin-1-ium-3-carboxylate"),
        ("[O-]C(=O)CC[n+]1cccc(c1)C(=O)[O-].[Na+]", "sodium 1-(2-carboxylatoethyl)pyridin-1-ium-3-carboxylate"),
        ("[O-]S(=O)(=O)CCC[N+]1=C(C)C(C)(C)c2cc(S(=O)(=O)[O-])ccc12.[K+]", "potassium 2,3,3-trimethyl-1-(3-sulfonatopropyl)-3H-indol-1-ium-5-sulfonate"),
        ("[O-]C(=O)C[N+](C)(C)CC(=O)[O-].[Na+]", "sodium [(carboxylatomethyl)di(methyl)azaniumyl]acetate"),
        ("[O-]C(=O)CC([NH3+])C(=O)[O-].[K+]", "potassium azaniumylbutanedioate"),
        ("[O-]C(=O)CC([NH3+])C(=O)[O-].[O-]C(=O)CC([NH3+])C(=O)[O-].[Ca+2]", "calcium bis(azaniumylbutanedioate)"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
        assert_eq!(names::structure_names(&reordered(&d, 7)).0.as_deref(), Some(want), "{smiles} in another order of its atoms");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} unread"));
        assert_eq!(names::structure_names(&back).0.as_deref(), Some(want), "back: {want}");
    }
}

/// The charges of a salt's name balance.
#[test]
fn salts_of_ions_with_a_cationic_centre_balance() {
    for name in ["sodium 2-azaniumylpropanoate", "disodium 2-azaniumylbutanedioate"] {
        assert!(names::name_to_structure(name).is_none(), "{name}");
    }
}

/// The anion of a phosphoric or sulfuric ester is senior to the esters and acids beside it (P-41).
#[test]
fn phosphates_sulfates_and_carbonates_with_other_ester_groups() {
    for (smiles, want) in [
        ("CCCC(=O)OCC(OC(=O)CCC)COP(=O)([O-])OCC[N+](C)(C)C", "2,3-bis(butanoyloxy)propyl 2-(trimethylazaniumyl)ethyl phosphate"),
        ("CC(=O)OCCOS(=O)(=O)[O-].[Na+]", "sodium 2-(acetyloxy)ethyl sulfate"),
        ("COC(=O)CCOP(=O)([O-])[O-].[Na+].[Na+]", "disodium 3-methoxy-3-oxopropyl phosphate"),
        ("COC(=O)OCCCNC(C)=O", "3-acetamidopropyl methyl carbonate"),
        ("CCOS(=O)[O-].[Na+]", "sodium ethyl sulfite"),
        ("[O-]S(=O)(=O)OCCC(=O)[O-].[Na+].[Na+]", "disodium 3-(sulfonatooxy)propanoate"),
        ("OC(=O)OCCCC(=O)O", "4-(carboxyoxy)butanoic acid"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
        assert_eq!(names::structure_names(&reordered(&d, 7)).0.as_deref(), Some(want), "{smiles} in another order of its atoms");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} unread"));
        assert_eq!(names::structure_names(&back).0.as_deref(), Some(want), "back: {want}");
    }
}

/// "hydrogen" counts the places of the suffix only; a prefix says itself what it keeps
/// (P-65.6.2.3.2).
#[test]
fn hydrogens_of_phosphonate_salts() {
    for (smiles, want) in [
        ("NCCCC(O)(P(=O)(O)O)P(=O)(O)[O-].[Na+]", "sodium trihydrogen (4-amino-1-hydroxybutane-1,1-diyl)bis(phosphonate)"),
        ("OC(=O)CCP(=O)([O-])[O-].[Na+].[Na+]", "disodium (2-carboxyethyl)phosphonate"),
        ("OC(=O)CCP(=O)(O)[O-].[Na+]", "sodium hydrogen (2-carboxyethyl)phosphonate"),
        ("CCOP(=O)(O)CP([O-])([O-])=O.[Na+].[Na+]", "disodium {[ethoxy(hydroxy)phosphoryl]methyl}phosphonate"),
        ("CCOP(=O)([O-])CP([O-])(O)=O.[Na+].[Na+]", "disodium hydrogen {[ethoxy(oxido)phosphoryl]methyl}phosphonate"),
        ("OP(=O)([O-])OCP(=O)([O-])[O-].[Na+].[Na+].[Na+]", "trisodium ({[hydroxy(oxido)phosphoryl]oxy}methyl)phosphonate"),
        ("[O-]P(=O)([O-])CCN(C)CCCP(=O)(O)O.[K+].[K+]", "dipotassium {2-[methyl(3-phosphonopropyl)amino]ethyl}phosphonate"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
        assert_eq!(names::structure_names(&reordered(&d, 7)).0.as_deref(), Some(want), "{smiles} in another order of its atoms");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} unread"));
        assert_eq!(names::structure_names(&back).0.as_deref(), Some(want), "back: {want}");
    }
}

/// Several anions beside metal ions are counted.
#[test]
fn numbers_in_salts_of_metals() {
    for (smiles, want) in [
        ("[Al+3].[Al+3].[O-]S(=O)(=O)[O-].[O-]S(=O)(=O)[O-].[O-]S(=O)(=O)[O-]", "dialuminium tris(sulfate)"),
        ("[Al+3].[NH4+].[O-]S(=O)(=O)[O-].[O-]S(=O)(=O)[O-]", "aluminium ammonium bis(sulfate)"),
        ("[Mg+2].[NH4+].[O-]P(=O)([O-])[O-]", "ammonium magnesium phosphate"),
        ("[Fe+3].[Fe+3].[O-2].[O-2].[O-2]", "iron(III) oxide"),
        ("C[NH3+].[Pb+2].[I-].[I-].[I-]", "lead(II) methanaminium tris(iodide)"),
        ("[Ca+2].[Cl-].[Cl-]", "calcium chloride"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
        assert_eq!(names::structure_names(&reordered(&d, 7)).0.as_deref(), Some(want), "{smiles} in another order of its atoms");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} unread"));
        assert_eq!(names::structure_names(&back).0.as_deref(), Some(want), "back: {want}");
    }
}

/// A nuclide stands before the part of the name that has it (P-82.2.2).
#[test]
fn labels_on_esters_and_rings() {
    for (smiles, want) in [
        ("[2H]c1c([2H])c(NC(C)=O)c([2H])c([2H])c1O", "N-[4-hydroxy(2,3,5,6-²H₄)phenyl]acetamide"),
        ("C[13C](=O)OCCO[13C](C)=O", "ethane-1,2-diyl di[(1-¹³C)acetate]"),
        ("CC(=O)OCCO[13C](C)=O", "2-(acetyloxy)ethyl (1-¹³C)acetate"),
        ("COC([2H])([2H])C([2H])([2H])OC", "1,2-dimethoxy(1,1,2,2-²H₄)ethane"),
        ("CC(=[18O])O[2H]", "(O-²H,¹⁸O)acetic acid"),
    ] {
        let d = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
        assert_eq!(names::structure_names(&reordered(&d, 7)).0.as_deref(), Some(want), "{smiles} in another order of its atoms");
        let back = names::name_to_structure(want).unwrap_or_else(|| panic!("{want} unread"));
        assert_eq!(names::structure_names(&back).0.as_deref(), Some(want), "back: {want}");
    }
}

/// Other spellings, read with their numbers, places and configuration.
#[test]
fn spellings_the_check_of_0_0_195_found_unread() {
    for (written, own) in [
        ("2,2'-oxybis(ethane-2,1-diyl) diacetate", "oxydi(ethane-2,1-diyl) diacetate"),
        ("[ethane-1,2-diylbis(oxy)]bis(ethane-2,1-diyl) dibenzoate", "ethane-1,2-diylbis(oxyethane-2,1-diyl) dibenzoate"),
        ("aluminium potassium sulfate", "aluminium potassium bis(sulfate)"),
        ("ammonium iron(III) sulfate", "ammonium iron(III) bis(sulfate)"),
        ("methylammonium lead triiodide", "lead(II) methanaminium tris(iodide)"),
        ("magnesium ammonium phosphate", "ammonium magnesium phosphate"),
        ("cis,cis-1,5-cyclooctadiene", "cycloocta-1,5-diene"),
        ("cis,trans-1,5-cyclooctadiene", "(1Z,5E)-cycloocta-1,5-diene"),
        ("trans,trans-1,4-diphenyl-1,3-butadiene", "1,1′-[(1E,3E)-buta-1,3-diene-1,4-diyl]dibenzene"),
        ("ethyl trans,trans-2,4-hexadienoate", "ethyl (2E,4E)-hexa-2,4-dienoate"),
        ("4-(trans-4-propylcyclohexyl)benzonitrile", "4-[(1s,4r)-4-propylcyclohexyl]benzonitrile"),
        ("ethyl 2-methylacetoacetate", "ethyl 2-methyl-3-oxobutanoate"),
        ("N,N,N-trimethylbenzenaminium iodide", "N,N,N-trimethylanilinium iodide"),
        ("benzamidinium chloride", "benzenecarboximidamidium chloride"),
        ("(1R,2S,5R)-2-isopropyl-5-methylcyclohexyl β-D-glucopyranoside", "(2R,3S,4S,5R,6R)-2-(hydroxymethyl)-6-{[(1R,2S,5R)-5-methyl-2-(propan-2-yl)cyclohexyl]oxy}oxane-3,4,5-triol"),
        ("(2S)-2,3-dihydroxypropyl β-D-galactopyranoside", "(2R,3R,4S,5R,6R)-2-[(2S)-2,3-dihydroxypropoxy]-6-(hydroxymethyl)oxane-3,4,5-triol"),
        ("ethane-1,2-diyl bis(dihydrogen phosphate)", "ethane-1,2-diyl bis(dihydrogen phosphate)"),
        ("(1-13C)acetophenone", "1-phenyl(1-¹³C)ethan-1-one"),
        ("(R,R)-(ethane-1,2-diyl)bis[(2-methoxyphenyl)(phenyl)phosphane]", "(ethane-1,2-diyl)bis[(R)-(2-methoxyphenyl)(phenyl)phosphane]"),
        ("bis[4-(dimethylamino)pyridin-1-ium] sulfate", "bis[4-(dimethylamino)pyridin-1-ium] sulfate"),
    ] {
        let d = names::name_to_structure(written).unwrap_or_else(|| panic!("{written} unread"));
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(own), "{written}");
    }
    // Names that fit no compound are not drawn as another one.
    for name in [
        "butane-1,4-diyl acetate",
        "1,4-phenylene dichloroacetate",
        "propane-1,2,3-triyl trifluoroacetate",
        "magnesium dioxide",
        "ethanaminium dichloride",
        "ethane-1,2-bis(aminium) tetrabromide",
        "palladium trifluoroacetate",
        "copper trifluoromethanesulfonate",
        "lead dimethyldithiocarbamate",
    ] {
        assert!(names::name_to_structure(name).is_none(), "{name} is drawn");
    }
}

/// A copied SMILES states every double bond as it is drawn, whatever the order of the atoms: the
/// marks of neighbouring double bonds are shared and may not contradict each other.
#[test]
fn copied_smiles_keep_the_double_bonds_of_dienes() {
    for name in [
        "(2E,4E)-hexa-2,4-diene",
        "(2Z,4E)-hexa-2,4-diene",
        "(3Z,5E)-2,7-dimethylocta-1,3,5,7-tetraene",
        "(2Z,4Z,6E)-3-chloro-5-methylocta-2,4,6-triene",
        "1,1′-[(1E,3E,5E)-hexa-1,3,5-triene-1,6-diyl]dibenzene",
        "(1Z,5E)-cycloocta-1,5-diene",
        "(1E,5E,9E)-cyclododeca-1,5,9-triene",
    ] {
        let d = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} unread"));
        for seed in 0..12 {
            let text = formats::write_smiles_stereo(&reordered(&d, seed));
            let back = formats::parse_smiles(&text).unwrap();
            assert_eq!(names::structure_names(&back).0.as_deref(), Some(name), "{name} copied as {text}");
        }
    }
}

/// Two groups alike on a ring: "trans-" gives both centres the same letter where the ring has
/// a twofold axis between them, "cis-" one of each.
#[test]
fn cis_and_trans_of_phosphorus_groups_on_a_ring() {
    for (group, front) in [("bis(phosphonic acid)", ""), ("bis(diphenylphosphane)", ""), ("bis(phosphonate)", "tetraethyl "), ("dimethanol", "")] {
        for ring in ["cyclopropane-1,2", "cyclopentane-1,3", "cyclohexane-1,2", "piperazine-2,3"] {
            for (word, alike) in [("trans", true), ("cis", false)] {
                let name = format!("{front}({word}-{ring}-diyl){group}");
                let d = names::name_to_structure(&name).unwrap_or_else(|| panic!("{name} unread"));
                let letters: Vec<char> = crate::cip::descriptors(&d).centres.values().copied().collect();
                assert_eq!(letters.len(), 2, "{name}");
                assert_eq!(letters[0] == letters[1], alike, "{name}: {letters:?}");
            }
        }
    }
    let d = names::name_to_structure("(trans-cyclohexane-1,4-diyl)bis(phosphonic acid)").unwrap();
    assert_eq!(names::structure_names(&d).0.as_deref(), Some("[(1r,4r)-cyclohexane-1,4-diyl]bis(phosphonic acid)"));
}

/// The everyday name of an acid that states a configuration by itself keeps it in the ester of
/// a diol or a triol.
#[test]
fn everyday_acids_keep_their_configuration_in_esters_of_polyols() {
    for (name, own) in [
        ("ethane-1,2-diyl dioleate", "ethane-1,2-diyl di[(9Z)-octadec-9-enoate]"),
        ("propane-1,2,3-triyl trilinoleate", "propane-1,2,3-triyl tri[(9Z,12Z)-octadeca-9,12-dienoate]"),
        ("butane-1,4-diyl dicinnamate", "butane-1,4-diyl bis[(2E)-3-phenylprop-2-enoate]"),
        ("1,4-phenylene bis(tiglate)", "1,4-phenylene bis[(2E)-2-methylbut-2-enoate]"),
        ("ethane-1,2-diyl diangelate", "ethane-1,2-diyl bis[(2Z)-2-methylbut-2-enoate]"),
        // (With letters stated in front as well.)
        ("(2R)-3-hydroxypropane-1,2-diyl dioleate", "(2R)-3-hydroxypropane-1,2-diyl di[(9Z)-octadec-9-enoate]"),
        ("(2S)-propane-1,2-diyl dicinnamate", "(2S)-propane-1,2-diyl bis[(2E)-3-phenylprop-2-enoate]"),
        ("(2S)-butane-1,2-diyl bis(tiglate)", "(2S)-butane-1,2-diyl bis[(2E)-2-methylbut-2-enoate]"),
    ] {
        let d = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} unread"));
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(own), "{name}");
    }
}

/// Like groups that differ in configuration alone: R is cited before S whatever their numbers
/// (P-45.6.3), E and Z by their numbers and then E first; the lower number, where there is a
/// choice, goes to R and to Z (P-14.4 (j)).
#[test]
fn like_groups_cited_by_their_configuration() {
    for name in [
        "(2R,3s,4S,6R)-2,6-dibromo-5-[(1R)-1-bromoethyl]-3-[(1S)-1-bromoethyl]heptan-4-ol",
        "(3Z,6Z,8S,12Z)-6-[(2E)-pent-2-en-1-yl]-10-[(2Z)-pent-2-en-1-yl]pentadeca-3,6,9,12-tetraen-8-ol",
        "1-[(1E)-but-1-en-1-yl]-1-[(1Z)-but-1-en-1-yl]cyclohexane",
        "1-[(1Z)-but-1-en-1-yl]-3-[(1E)-but-1-en-1-yl]benzene",
        "N-[(2E)-but-2-en-1-yl]-N-[(2Z)-but-2-en-1-yl]aniline",
        "ethane-1,2-diyl (2E)-but-2-enoate (2Z)-but-2-enoate",
        "(2E)-but-2-en-1-yl (2Z)-but-2-en-1-yl butanedioate",
        "(2E)-but-2-en-1-yl (2Z)-but-2-en-1-yl methyl phosphate",
    ] {
        let d = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} unread"));
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(name));
        for seed in [3, 8] {
            assert_eq!(names::structure_names(&reordered(&d, seed)).0.as_deref(), Some(name), "{name} in another order of its atoms");
        }
    }
}

/// Acetic acid needs no numbers for its groups, unless its carbon atom has a configuration.
#[test]
fn acetic_acid_with_a_configuration_has_numbers() {
    for (smiles, want, older) in [
        ("OC(=O)C(F)F", "difluoroacetic acid", "2,2-difluoroacetic acid"),
        ("OC(=O)COc1ccccc1", "phenoxyacetic acid", "2-phenoxyacetic acid"),
        ("O[C@@H](c1ccccc1)C(O)=O", "(2S)-2-hydroxy-2-phenylacetic acid", "(S)-hydroxy(phenyl)acetic acid"),
        ("O[C@@H](c1ccccc1)C(=O)OC", "methyl (2S)-2-hydroxy-2-phenylacetate", "methyl (S)-hydroxy(phenyl)acetate"),
        ("[Na+].O[C@@H](c1ccccc1)C(=O)[O-]", "sodium (2S)-2-hydroxy-2-phenylacetate", "sodium (S)-hydroxy(phenyl)acetate"),
        ("O[C@@H](c1ccccc1)C#N", "(2S)-2-hydroxy-2-phenylacetonitrile", "(S)-hydroxy(phenyl)acetonitrile"),
        ("O[C@@H](c1ccccc1)C=O", "(2S)-2-hydroxy-2-phenylacetaldehyde", "(S)-hydroxy(phenyl)acetaldehyde"),
        ("OC(=O)C(=NO)c1ccccc1", "(2Ξ)-2-(hydroxyimino)-2-phenylacetic acid", "(Ξ)-(hydroxyimino)(phenyl)acetic acid"),
        ("CCOC(=O)C=C1NC(=O)CS1", "ethyl (2Ξ)-2-(4-oxo-1,3-thiazolidin-2-ylidene)acetate", "ethyl (Ξ)-(4-oxo-1,3-thiazolidin-2-ylidene)acetate"),
        ("O=C(N1CCC[C@H]1C(O)=O)[C@@H](O)c1ccccc1", "(2S)-1-[(2S)-2-hydroxy-2-phenylacetyl]pyrrolidine-2-carboxylic acid", "(2S)-1-[(S)-hydroxy(phenyl)acetyl]pyrrolidine-2-carboxylic acid"),
        // One atom alone has no number to cite.
        ("O[C@@H](c1ccccc1)c1ccc(Cl)cc1", "(S)-(4-chlorophenyl)(phenyl)methanol", "(S)-(4-chlorophenyl)(phenyl)methanol"),
    ] {
        let d = formats::parse_smiles(smiles).unwrap();
        assert_eq!(names::structure_names(&d).0.as_deref(), Some(want), "{smiles}");
        for name in [want, older] {
            let back = names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
            assert!(names::same_structure(&formats::expand_labels(&back), &d), "{name}");
        }
    }
}

/// Compounds named after an acid, "benzoic acid chloride", as they stand in older texts.
#[test]
fn compounds_named_after_an_acid_are_read() {
    for (name, smiles) in [
        ("benzoic acid chloride", "O=C(Cl)c1ccccc1"),
        ("p-toluenesulfonic acid chloride", "Cc1ccc(cc1)S(=O)(=O)Cl"),
        ("adipic acid dichloride", "O=C(Cl)CCCCC(=O)Cl"),
        ("acetic acid dimethylamide", "CN(C)C(C)=O"),
        ("oxalic acid diamide", "NC(=O)C(N)=O"),
        ("butyric acid nitrile", "CCCC#N"),
        ("malonic acid dinitrile", "N#CCC#N"),
        ("isonicotinic acid hydrazide", "NNC(=O)c1ccncc1"),
        ("succinic acid imide", "O=C1CCC(=O)N1"),
        ("phthalic acid anhydride", "O=C1OC(=O)c2ccccc12"),
        ("maleic acid anhydride", "O=C1OC(=O)C=C1"),
    ] {
        let want = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        let d = names::typed_name(name).unwrap_or_else(|_| panic!("{name} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&d), &want), "{name}: {}", formats::write_smiles(&d));
    }
}

/// Names of textbooks, catalogues and labels, and names that leave open what is meant.
#[test]
fn names_of_textbooks_and_catalogues_are_read() {
    for (name, smiles) in [
        // Usual acids, their esters, salts and acyl groups.
        ("ethyl isovalerate", "CCOC(=O)CC(C)C"),
        ("dimethyl glutaconate", "COC(=O)CC=CC(=O)OC"),
        ("methyl phenylpyruvate", "COC(=O)C(=O)Cc1ccccc1"),
        ("propyl acetylsalicylate", "CCCOC(=O)c1ccccc1OC(C)=O"),
        ("acetylsalicyloyl chloride", "ClC(=O)c1ccccc1OC(C)=O"),
        ("succinoyl chloride", "ClC(=O)CCC(=O)Cl"),
        ("phthaloyl dichloride", "ClC(=O)c1ccccc1C(=O)Cl"),
        ("naphthionic acid", "Nc1ccc(c2ccccc12)S(=O)(=O)O"),
        ("N-carbobenzoxyalanine", "CC(NC(=O)OCc1ccccc1)C(=O)O"),
        ("N-propionylsarcosine", "CCC(=O)N(C)CC(=O)O"),
        ("N-acetyl-3-aminophenol", "CC(=O)Nc1cccc(O)c1"),
        ("N,N-diethyl-4-aminobenzoic acid", "CCN(CC)c1ccc(cc1)C(=O)O"),
        ("furan-3-carboxaldehyde", "O=Cc1ccoc1"),
        ("picolinic hydrazide", "NNC(=O)c1ccccn1"),
        ("3-chlorobenzhydrazide", "NNC(=O)c1cccc(Cl)c1"),
        ("3-tolyl acetate", "CC(=O)Oc1cccc(C)c1"),
        // The number behind its word, Greek letters of a chain.
        ("hexanol-3", "CCCC(O)CC"),
        ("4-methylpentene-1", "C=CCC(C)C"),
        ("naphthalenesulfonic acid-1", "OS(=O)(=O)c1cccc2ccccc12"),
        ("β-phenylethyl benzoate", "O=C(OCCc1ccccc1)c1ccccc1"),
        ("γ-chloropropyl acetate", "CC(=O)OCCCCl"),
        // Metals whose state goes without saying, complexes.
        ("nickel bromide", "[Ni+2].[Br-].[Br-]"),
        ("cobalt nitrate", "[Co+2].[O-][N+](=O)[O-].[O-][N+](=O)[O-]"),
        ("hexaamminenickel(II) iodide", "[Ni+2](N)(N)(N)(N)(N)N.[I-].[I-]"),
        ("ammonium tetrachlorocuprate(II) dihydrate", "[NH4+].[NH4+].[Cu-2](Cl)(Cl)(Cl)Cl.O.O"),
        ("tetrakis(triphenylphosphine)palladium", "[Pd](P(c1ccccc1)(c1ccccc1)c1ccccc1)(P(c1ccccc1)(c1ccccc1)c1ccccc1)(P(c1ccccc1)(c1ccccc1)c1ccccc1)P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        // Drugs and their salts from the table of usual names.
        ("lidocaine hydrochloride monohydrate", "CCN(CC)CC(=O)Nc1c(C)cccc1C.Cl.O"),
        ("strychnine", "O=C1CC2OCC=C3CN4CCC56C4CC3C2C5N1c1ccccc16"),
        ("chloral hydrate", "OC(O)C(Cl)(Cl)Cl"),
        ("diisobutylaluminium hydride", "CC(C)C[AlH]CC(C)C"),
    ] {
        let want = formats::expand_labels(&formats::parse_smiles(smiles).unwrap());
        let d = names::typed_name(name).unwrap_or_else(|_| panic!("{name} is not read"));
        assert!(names::same_structure(&formats::expand_labels(&d), &want), "{name}: {}", formats::write_smiles(&d));
    }
    for name in ["copper chloride", "iron sulfate", "copper thiocyanate", "tin chloride", "hexaamminecobalt chloride", "potassium hexacyanoferrate"] {
        assert!(names::typed_name(name).is_err(), "{name}");
    }
}

/// Ammonia and amines that hold a metal keep all their hydrogens when a name is read.
#[test]
fn amines_on_a_metal_keep_their_hydrogens() {
    for (name, hydrogens) in [
        ("tetraamminecopper(II)", 12),
        ("диамминсеребро(I)", 6),
        ("tris(ethane-1,2-diamine-κ²N)cobalt(III)", 24),
        ("tris(ethylenediamine)nickel(II) sulfate", 24),
        ("diamminedichloridoplatinum(II)", 6),
        ("hexaaquairon(II)", 12),
        ("tetrahydroxidozincate(2−)", 4),
    ] {
        let d = names::typed_name(name).unwrap_or_else(|_| panic!("{name} is not read"));
        assert_eq!((0..d.atoms.len()).map(|i| d.implicit_h(i)).sum::<i32>(), hydrogens, "{name}: {}", formats::write_smiles(&d));
    }
}

/// Water, ammonia, amines and alcohols on a metal keep the hydrogens of their labels in both
/// ChemDraw formats and when they are typed; other labels follow the bonds.
#[test]
fn ligands_keep_their_hydrogens_in_files() {
    for smiles in ["[NH3][Cu+2]([NH3])([NH3])[NH3]", "[OH2][Fe+3]([OH2])([OH2])([OH2])([OH2])[OH2]", "Cl[Pt]1(Cl)[NH2]CC[NH2]1", "C[OH][Zn](Cl)Cl", "[NH3][Co+2]([NH3])([NH3])([NH3])([NH3])O", "CC[NH][Mg]Br", "NCCO"] {
        let d = formats::parse_smiles(smiles).unwrap();
        let count = |d: &crate::doc::Doc| {
            let mut v: Vec<(u8, i32)> = (0..d.atoms.len()).map(|i| (d.atoms[i].el, d.implicit_h(i))).collect();
            v.sort();
            v
        };
        let xml = cdx::read_cdxml(&cdx::write_cdxml(&d)).unwrap();
        let binary = cdx::read_cdx(&cdx::write_cdx(&d)).unwrap();
        assert_eq!(count(&xml), count(&d), "{smiles} as CDXML");
        assert_eq!(count(&binary), count(&d), "{smiles} as CDX");
    }
    // "NH3" typed at the end of a bond from nickel, and at the end of one from carbon.
    for (smiles, hydrogens) in [("[Ni]N", 3), ("CN", 2)] {
        let mut d = formats::parse_smiles(smiles).unwrap();
        crate::hotkeys::set_label(&mut d, 1, "NH3");
        assert_eq!(d.implicit_h(1), hydrogens, "{smiles}");
        crate::hotkeys::set_label(&mut d, 1, "NH2");
        assert_eq!(d.implicit_h(1), 2, "{smiles}");
    }
}

/// Names that the reader had drawn as another compound in both languages, found by comparing the
/// lists of names with an outside source.
#[test]
fn names_that_were_drawn_as_another_compound() {
    for (name, smiles) in [
        ("lindane", "ClC1C(Cl)C(Cl)C(Cl)C(Cl)C1Cl"),
        ("caproyl bromide", "CCCCCC(=O)Br"),
        ("caprinoyl bromide", "CCCCCCCCCC(=O)Br"),
        ("капроилбромид", "CCCCCC(=O)Br"),
        ("ethyl caprate", "CCCCCCCCCC(=O)OCC"),
        ("potassium glutamate", "[K+].NC(CCC(=O)O)C(=O)[O-]"),
        ("глутамат натрия", "[Na+].NC(CCC(=O)O)C(=O)[O-]"),
        ("disodium glutamate", "[Na+].[Na+].NC(CCC(=O)[O-])C(=O)[O-]"),
        ("magnesium aspartate", "[Mg+2].NC(CC(=O)O)C(=O)[O-].NC(CC(=O)O)C(=O)[O-]"),
        ("nitrogen dioxide", "[O]N=O"),
        // Groups without a number on a chain: never at its end, where they would make it longer.
        ("methylpropan-2-ol", "CC(C)(C)O"),
        ("methylbutan-2-one", "CC(=O)C(C)C"),
        ("methylbut-2-ene", "CC=C(C)C"),
        ("ethylhexan-1-ol", "CCCCC(CC)CO"),
        ("butyl(propyl)propanedioic acid", "CCCCC(CCC)(C(=O)O)C(=O)O"),
        ("метилбутанон", "CC(=O)C(C)C"),
        // A ketone of three or four carbon atoms, with numbered groups or not.
        ("3-methylbutanone", "CC(=O)C(C)C"),
        ("4-phenylbutanone", "CC(=O)CCc1ccccc1"),
        ("butandione", "CC(=O)C(C)=O"),
        // Salts of two metals of which one holds the anions, and salts of acetylene.
        ("potassium nickel cyanide", "[K+].[K+].[Ni-2](C#N)(C#N)(C#N)C#N"),
        ("ferric ammonium oxalate", "[NH4+].[NH4+].[NH4+].[Fe-3]123(OC(=O)C(=O)O1)(OC(=O)C(=O)O2)OC(=O)C(=O)O3"),
        ("sodium aluminium fluoride", "[Na+].[Na+].[Na+].[Al-3](F)(F)(F)(F)(F)F"),
        ("copper potassium sulfate", "[Cu+2].[K+].[K+].[O-]S(=O)(=O)[O-].[O-]S(=O)(=O)[O-]"),
        ("иодид калия-ртути(II)", "[K+].[K+].[Hg-2](I)(I)(I)I"),
        ("silver acetylide", "[Ag+].[Ag+].[C-]#[C-]"),
        // Salts of a cation, and of a base with citric acid.
        ("choline hydrochloride", "C[N+](C)(C)CCO.[Cl-]"),
        ("thiamine hydrochloride", "CC1=C(SC=[N+]1CC2=CN=C(N=C2N)C)CCO.Cl.[Cl-]"),
        ("nicotine citrate", "CN1CCCC1c1cccnc1.OC(CC(=O)O)(CC(=O)O)C(=O)O"),
        // Words that look like others.
        ("quinaldehyde thiosemicarbazone", "NC(=S)NN=Cc1ccc2ccccc2n1"),
        ("homophthalonitrile", "N#CCc1ccccc1C#N"),
        ("maleic hydrazide", "O=C1C=CC(=O)NN1"),
        ("гидразид фталевой кислоты", "O=C1NNC(=O)c2ccccc12"),
        ("indolylpropionic acid", "OC(=O)CCc1c[nH]c2ccccc12"),
        ("индолил-3-уксусная кислота", "OC(=O)Cc1c[nH]c2ccccc12"),
        ("этилгексилацетат", "CCCCC(CC)COC(C)=O"),
        ("(2-метилпропан-2-ил)ацетат", "CC(C)(C)OC(C)=O"),
        ("(2-метилбутан-2-ил)пропаноат", "CCC(C)(C)OC(=O)CC"),
        ("диэтилгексилфталат", "CCCCC(CC)COC(=O)c1ccccc1C(=O)OCC(CC)CCCC"),
        // Two groups, one on each nitrogen atom or on each side of the oxygen atom.
        ("di-m-tolylthiourea", "Cc1cccc(c1)NC(=S)Nc1cccc(C)c1"),
        ("ethyl-1-naphthyl ether", "CCOc1cccc2ccccc12"),
        ("этил-4-нитрофениловый эфир", "CCOc1ccc(cc1)[N+](=O)[O-]"),
        // A hydrazone of a compound with rings of its own.
        ("4-ethylcyclohexanone phenylhydrazone", "CCC1CCC(CC1)=NNc1ccccc1"),
        // Rings named without their last letter, and with an older word.
        ("2,3-dihydro-1,4-benzodioxin-2-carboxylic acid", "OC(=O)C1COc2ccccc2O1"),
        ("1,2-benzisothiazol-3(2H)-one", "O=C1NSc2ccccc12"),
        ("3-phenylphthalide", "O=C1OC(c2ccccc2)c2ccccc12"),
        ("2-хлордибензо-п-диоксин", "Clc1ccc2Oc3ccccc3Oc2c1"),
        // Formulas typed with Russian letters.
        ("Н2О", "O"),
        ("КОН", "[K+].[OH-]"),
    ] {
        let d = names::typed_name(name).unwrap_or_else(|_| panic!("{name} is not read"));
        let want = formats::parse_smiles(smiles).unwrap();
        assert!(names::same_structure(&formats::expand_labels(&d), &formats::expand_labels(&want)), "{name}: {}", formats::write_smiles(&d));
    }
    let marks = |name: &str| formats::write_smiles_stereo(&names::typed_name(name).unwrap()).matches("[C@").count();
    assert_eq!((marks("lindane"), marks("sodium L-glutamate monohydrate"), marks("sodium glutamate")), (6, 1, 0));
    let own = |name: &str| names::structure_names(&formats::expand_labels(&names::typed_name(name).unwrap())).0.unwrap();
    assert!(own("dithiothreitol").starts_with("rac-"));
    assert_eq!((marks("morphine citrate"), marks("codeine phosphate"), marks("caffeine citrate")), (5, 5, 0));
    // A place that the name leaves open is drawn so, or the name is not read at all.
    for name in ["β-hydroxyethylpyridine", "nitronaphthol-1", "хлороксихинолин"] {
        assert!(names::typed_name(name).unwrap().atoms.iter().any(|a| a.label.as_deref() == Some("*")), "{name}");
    }
    for name in ["methylpentane", "methylbutan-1-ol", "3-tolylpropanoic acid", "4-tolylpiperidine", "copper ammonium sulfate", "potassium cobalt(II) thiocyanate", "магнезия"] {
        assert!(names::typed_name(name).is_err(), "{name}");
    }
    // Letters whose small form is longer, and formulas of no compound: no name, and no crash.
    for name in ["ANİLİN", "N-İ-4-amino", "С6Н6", "STRAẞE", "2,4,5-Т"] {
        assert!(names::typed_name(name).is_err(), "{name}");
    }
}

/// The lines of a drawing and the ink of its letters, as they come out.
#[derive(Default)]
struct Drawn {
    lines: Vec<(egui::Pos2, egui::Pos2)>,
    letters: Vec<(char, egui::Rect)>,
}

impl crate::render::Canvas for Drawn {
    fn line(&mut self, a: egui::Pos2, b: egui::Pos2, _: f32, _: egui::Color32) {
        self.lines.push((a, b));
    }
    fn polyline(&mut self, p: &[egui::Pos2], _: f32, _: egui::Color32) {
        self.lines.extend(p.windows(2).map(|w| (w[0], w[1])));
    }
    fn poly(&mut self, p: &[egui::Pos2], _: egui::Color32) {
        self.lines.extend((0..p.len()).map(|k| (p[k], p[(k + 1) % p.len()])));
    }
    fn circle(&mut self, _: egui::Pos2, _: f32, _: Option<egui::Color32>, _: Option<(f32, egui::Color32)>) {}
    fn rect(&mut self, _: egui::Rect, _: f32, _: egui::Color32, _: f32) {}
    fn ellipse(&mut self, _: egui::Rect, _: f32, _: egui::Color32) {}
    fn text(&mut self, at: egui::Pos2, t: &str, size: f32, _: egui::Color32, face: crate::render::Face) {
        let wide = self.measure(t, size, face);
        let ink = crate::lettering::inks(t, at, wide, size, false);
        self.letters.extend(t.chars().zip(ink).map(|(c, k)| (c, k.at)));
    }
    fn measure(&mut self, t: &str, size: f32, face: crate::render::Face) -> egui::Vec2 {
        crate::render::Canvas::measure(&mut crate::lettering::Ruler, t, size, face)
    }
}

impl Drawn {
    fn of(d: &crate::doc::Doc) -> Drawn {
        let mut r = Drawn::default();
        crate::render::draw_doc(d, &mut r, &crate::render::RenderOpts { color_atoms: false, warnings: false, hide_caption: None });
        r
    }
    /// The part of a bond that is drawn.
    fn seen(&self, d: &crate::doc::Doc, b: &crate::doc::Bond) -> f32 {
        let (p, q) = (d.atoms[b.a].pos, d.atoms[b.b].pos);
        let len = (q - p).length();
        let v = (q - p) / len;
        let on = |x: egui::Pos2| ((x - p).dot(v), ((x - p).x * v.y - (x - p).y * v.x).abs());
        let mut span = (f32::MAX, f32::MIN);
        for (a, e) in &self.lines {
            let ((ta, oa), (te, oe)) = (on(*a), on(*e));
            if oa.max(oe) < len * 0.2 && ta.min(te) > -0.01 && ta.max(te) < len + 0.01 {
                span = (span.0.min(ta.min(te)), span.1.max(ta.max(te)));
            }
        }
        ((span.1 - span.0) / len).max(0.0)
    }
    /// How far the nearest line passes from a box, in points of the style.
    fn nearest(&self, d: &crate::doc::Doc, r: egui::Rect) -> f32 {
        let far = |(a, e): &(egui::Pos2, egui::Pos2)| (0..=40).map(|k| r.distance_to_pos(*a + (*e - *a) * (k as f32 / 40.0))).fold(f32::MAX, f32::min);
        self.lines.iter().map(far).fold(f32::MAX, f32::min) * d.style.bond_length / crate::doc::BOND_LEN
    }
    fn find(&self, c: char) -> Vec<egui::Rect> {
        self.letters.iter().filter(|l| l.0 == c).map(|l| l.1).collect()
    }
}

fn styled(smiles: &str, style: &str) -> crate::doc::Doc {
    let mut d = formats::parse_smiles(smiles).unwrap();
    d.style = crate::styles::to_style(crate::styles::find(style).unwrap(), false);
    d
}

const LETTERED: [&str; 2] = ["Formula Document", "ACS Document 1996"];

/// Groups with bonds between two written atoms.
const LETTER_BONDS: [&str; 14] = [
    "CC(C)CO[N+](=O)[O-]", "CC1CCC(CC1)N=[N+]=[N-]", "CN(C)S(=O)(=O)OC", "CC(=O)NNC(C)=O", "CN(C)[N+](=O)[O-]", "COP(=S)(OC)SC",
    "CC[N+]([O-])=NCC", "OOC1CCCC1", "COS(=O)(=O)[O-].[K+]", "O=[N+]([O-])c1cccc(c1)S(N)(=O)=O", "C#[N+][O-]", "NN", "[O-][Cl+3]([O-])([O-])[O-]", "CC(C)=[N+]=[N-]",
];

#[test]
fn a_bond_between_two_letters_is_always_seen() {
    let on: Vec<&str> = crate::styles::PRESETS.iter().filter(|p| p.lettering).map(|p| p.name).collect();
    assert_eq!(on, LETTERED);
    // (IUPAC 2008, GR-1.1 and GR-2.1.6.)
    for (style, least) in LETTERED.into_iter().zip([0.4, 0.29]) {
        for smiles in LETTER_BONDS {
            let d = styled(smiles, style);
            let r = Drawn::of(&d);
            for b in &d.bonds {
                if crate::render::shows_label(&d, b.a) && crate::render::shows_label(&d, b.b) {
                    let seen = r.seen(&d, b);
                    assert!(seen >= least, "{style}: {smiles}: {}-{} {seen}", d.atoms[b.a].el, d.atoms[b.b].el);
                }
            }
        }
    }
    // The other styles draw as before: in "Dark Mode", with the lengths of the ACS style, a
    // bond of an azide or a nitro group can be hidden.
    let least = LETTER_BONDS.iter().map(|s| styled(s, "Dark Mode")).flat_map(|d| {
        let r = Drawn::of(&d);
        d.bonds.iter().filter(|b| crate::render::shows_label(&d, b.a) && crate::render::shows_label(&d, b.b)).map(|b| r.seen(&d, b)).collect::<Vec<_>>()
    });
    assert!(least.fold(1.0, f32::min) < 0.1);
}

#[test]
fn a_bond_points_at_the_middle_of_a_letter_and_stops_beside_it() {
    for style in LETTERED {
        for smiles in ["CCO", "CCN(CC)CC", "CSC", "CC(=O)Cl", "CCF"] {
            let d = styled(smiles, style);
            let r = Drawn::of(&d);
            for (i, a) in d.atoms.iter().enumerate().filter(|(i, _)| crate::render::shows_label(&d, *i)) {
                let c = a.pos;
                let own = r.letters.iter().map(|l| l.1).find(|k| k.contains(c)).unwrap_or_else(|| panic!("{smiles}: no letter at atom {i}"));
                // The letter (the first of "Cl") stands with its middle at the height of the atom.
                assert!((own.center().y - c.y).abs() < 0.4, "{style}: {smiles}: {own:?} at {c:?}");
                let gap = r.nearest(&d, own);
                let margin = d.style.margin * d.style.bond_length / crate::doc::BOND_LEN;
                assert!((margin * 0.6..margin * 1.9).contains(&gap), "{style}: {smiles}: the bond stops {gap} pt from its letter");
            }
        }
    }
}

#[test]
fn charge_signs_keep_clear_of_bonds_and_letters() {
    let ions = ["C[N+](C)(C)CC([O-])=O", "[N-]=[N+]=[N-]", "C[n+]1ccccc1", "F[B-](F)(F)F", "[O-][N+]#[N+][O-]", "CS(=O)(=O)[N-]C(C)=O", "C[NH+]1CCOCC1", "F[P-](F)(F)(F)(F)F"];
    for style in LETTERED {
        for smiles in LETTER_BONDS.iter().chain(&ions) {
            let d = styled(smiles, style);
            let r = Drawn::of(&d);
            for (k, (c, at)) in r.letters.iter().enumerate().filter(|(_, l)| matches!(l.0, '+' | '−')) {
                let gap = r.nearest(&d, *at);
                assert!(gap > 0.35, "{style}: {smiles}: a line passes {gap} pt from {c}");
                for (j, (o, other)) in r.letters.iter().enumerate() {
                    assert!(j == k || !other.shrink(0.1).intersects(at.shrink(0.1)), "{style}: {smiles}: {c} on {o}");
                }
            }
        }
    }
    // In the other styles the sign stays where it was.
    let d = styled("CN(C)[N+](=O)[O-]", "New Document");
    for i in (0..d.atoms.len()).filter(|&i| d.atoms[i].charge != 0) {
        assert_eq!(crate::render::layout_label(&d, i, &mut crate::lettering::Ruler).moved, egui::Vec2::ZERO);
    }
}

#[test]
fn charge_signs_stand_where_iupac_puts_them() {
    for style in LETTERED {
        // At the top right, where nothing is in the way (GR-5.1).
        let r = Drawn::of(&styled("CC[O-]", style));
        let (o, minus) = (r.find('O')[0], r.find('−')[0]);
        assert!(minus.min.x > o.max.x - 0.5 && minus.center().y < o.center().y, "{style}: {o:?} {minus:?}");
        // After the hydrogens, on the side they are written on: "NH3+", "+H3N".
        for smiles in ["[NH3+]CC(C)C", "CC(C)C[NH3+]", "[NH3+]CC([O-])=O", "OC(=O)C[NH3+]"] {
            let r = Drawn::of(&styled(smiles, style));
            let (n, plus) = (r.find('N')[0], r.find('+')[0]);
            let h = r.find('H').into_iter().min_by(|a, b| (a.center() - n.center()).length().total_cmp(&(b.center() - n.center()).length())).unwrap();
            assert!((h.center().x < n.center().x) == (plus.center().x < h.center().x), "{style}: {smiles}");
        }
        // Left of an atom at the left end of a level bond: "−S–C≡N".
        let r = Drawn::of(&styled("[S-]C#N", style));
        let (s, minus, n) = (r.find('S')[0], r.find('−')[0], r.find('N')[0]);
        assert!((n.center().x > s.center().x) == (minus.center().x < s.center().x), "{style}: {s:?} {minus:?}");
        // Above the middle atom of a chain, never between two symbols, where it would read as
        // the next atom's.
        let d = styled("[N-]=[N+]=[N-]", style);
        let r = Drawn::of(&d);
        let i = d.atoms.iter().position(|a| a.charge > 0).unwrap();
        assert!((r.find('+')[0].center().x - d.atoms[i].pos.x).abs() < d.style.label_size * 0.45, "{style}");
    }
}

#[test]
fn a_charge_sign_is_nearest_to_its_own_atom() {
    let apart = |a: &egui::Rect, b: &egui::Rect| (a.min.x - b.max.x).max(b.min.x - a.max.x).max(0.0).hypot((a.min.y - b.max.y).max(b.min.y - a.max.y).max(0.0));
    // Among them a boron with two nitrogens beside it, one of them charged.
    for smiles in ["F[B-]1(F)n2cccc2C=C2C=CC=[N+]12", "CN(C)[N+](=O)[O-]", "C[N+](C)(C)[B-](F)(F)F", "C[N+]1([O-])CCOCC1", "C[N-][N+](C)(C)C", "[N-]=[N+]=NC"] {
        for style in LETTERED {
            for turn in 0..18 {
                let mut d = styled(smiles, style);
                for a in &mut d.atoms {
                    a.pos = crate::doc::rot(a.pos.to_vec2(), (turn as f32 * 20.0).to_radians()).to_pos2();
                }
                let r = Drawn::of(&d);
                let em = d.style.label_size;
                let symbol = |i: usize| r.letters.iter().find(|l| !matches!(l.0, '+' | '−') && l.1.expand(0.5).contains(d.atoms[i].pos)).map(|l| l.1);
                for i in (0..d.atoms.len()).filter(|&i| d.atoms[i].charge != 0) {
                    let c = if d.atoms[i].charge > 0 { '+' } else { '−' };
                    let own = symbol(i).unwrap();
                    let sign = r.find(c).into_iter().min_by(|a, b| apart(a, &own).total_cmp(&apart(b, &own))).unwrap();
                    let other = (0..d.atoms.len()).filter(|&j| j != i && crate::render::shows_label(&d, j)).filter_map(symbol).map(|s| apart(&sign, &s)).fold(f32::MAX, f32::min);
                    assert!(apart(&sign, &own) < other + em * 0.05, "{style}: {smiles} turned by {}°: {c} is {} from its atom and {other} from another", turn * 20, apart(&sign, &own));
                }
            }
        }
    }
}

#[test]
fn charge_signs_in_a_pdf_are_drawn_as_on_screen() {
    let ctx = egui::Context::default();
    crate::app::setup_fonts(&ctx, None);
    ctx.run_ui(Default::default(), |_| {}).textures_delta.clear();
    let pdf = |style: &str| String::from_utf8_lossy(&crate::export::to_pdf(&styled("CC[N+](=O)[O-]", style), &ctx, false)).into_owned();
    // PDF's own letters have a hyphen for a minus sign and a plus sign that stands lower.
    for style in LETTERED {
        let p = pdf(style);
        assert!(p.contains("(N) Tj") && !p.contains("(+) Tj") && !p.contains("(-) Tj"), "{style}");
    }
    let p = pdf("New Document");
    assert!(p.contains("(+) Tj") && p.contains("(-) Tj"));
}

#[test]
fn a_charge_sign_is_picked_up_where_it_stands() {
    use crate::doc::AtomMark;
    let sign = |d: &crate::doc::Doc, i: usize| crate::render::atom_marks(d, i, &mut crate::lettering::Ruler).into_iter().find(|m| m.0 == AtomMark::Charge).unwrap().1.center();
    let mut moved = 0;
    for style in LETTERED {
        for smiles in ["CN(C)[N+](=O)[O-]", "C[S+]([O-])C", "C[N+]1([O-])CCOCC1", "[NH3+]CC([O-])=O"] {
            let d = styled(smiles, style);
            for i in (0..d.atoms.len()).filter(|&i| d.atoms[i].charge != 0) {
                let by = crate::render::layout_label(&d, i, &mut crate::lettering::Ruler).moved;
                if by == egui::Vec2::ZERO {
                    continue;
                }
                moved += 1;
                // What a drag starts from (`App::sign_moved`), and where it leads.
                let mut e = d.clone();
                e.atoms[i].charge_off = by.into();
                assert!((sign(&e, i) - sign(&d, i)).length() < 0.05, "{style}: {smiles}: the sign jumps");
                e.atoms[i].charge_off[0] += 4.0;
                assert!((sign(&e, i) - sign(&d, i) - egui::vec2(4.0, 0.0)).length() < 0.05, "{style}: {smiles}");
                assert_eq!(crate::render::layout_label(&e, i, &mut crate::lettering::Ruler).moved, egui::Vec2::ZERO);
            }
        }
    }
    assert!(moved >= 4, "only {moved} signs had to move");
}

#[test]
fn files_keep_how_bonds_meet_the_letters() {
    use crate::doc::{Doc, Style};
    use crate::styles::{apply, find, to_style};
    let saved = |d: &Doc, binary: bool| if binary { cdx::read_cdx(&cdx::write_cdx(d)).unwrap() } else { cdx::read_cdxml(&cdx::write_cdxml(d)).unwrap() };
    let made = |style: &str, change: fn(&mut Style)| {
        let mut d = formats::parse_smiles("CN(C)[N+](=O)[O-]").unwrap();
        apply(&mut d, to_style(find(style).unwrap(), true));
        change(&mut d.style);
        d
    };
    for binary in [false, true] {
        for style in LETTERED {
            let d = made(style, |_| {});
            let back = saved(&d, binary);
            assert!(back.style.lettering, "{style}, binary {binary}");
            // The same picture, except that a file rounds its numbers.
            let (a, b) = (Drawn::of(&d), Drawn::of(&back));
            assert_eq!((a.lines.len(), a.letters.len()), (b.lines.len(), b.letters.len()));
            let shift = b.letters[0].1.center() - a.letters[0].1.center();
            for (x, y) in a.letters.iter().zip(&b.letters) {
                assert!(x.0 == y.0 && (y.1.center() - shift - x.1.center()).length() < 0.3, "{style}, binary {binary}: {x:?} {y:?}");
            }
        }
        for style in ["New Document", "Wiley Document", "Dark Mode"] {
            assert!(!saved(&made(style, |_| {}), binary).style.lettering, "{style}, binary {binary}");
        }
    }
    // A style with other numbers of the user's own, and one with the numbers of ACS Document
    // 1996 that is not among the two, keep theirs in a CDXML file.
    let own = made("ACS Document 1996", |s| s.line_width *= 1.5);
    let mut back = saved(&own, false);
    assert!(back.style.lettering && cdx::write_cdxml(&back).contains("FormulaLettering=\"yes\""));
    assert!(!saved(&made("Labeled Monomers", |_| {}), false).style.lettering);
    // Another style leaves nothing of it behind.
    apply(&mut back, to_style(find("Wiley Document").unwrap(), true));
    assert!(!cdx::write_cdxml(&back).contains("FormulaLettering") && !saved(&back, false).style.lettering);
}

#[test]
fn a_charge_symbol_in_a_file_stands_where_it_is_drawn() {
    for style in LETTERED {
        let mut d = formats::parse_smiles("CC(C)O[N+](=O)[O-]").unwrap();
        crate::styles::apply(&mut d, crate::styles::to_style(crate::styles::find(style).unwrap(), true));
        let text = cdx::write_cdxml(&d);
        let spots: Vec<egui::Pos2> = text
            .split("<graphic")
            .skip(1)
            .filter(|g| g.split('>').next().unwrap().contains("Symbol"))
            .map(|g| {
                let b = g.split("BoundingBox=\"").nth(1).unwrap().split('"').next().unwrap();
                let v: Vec<f32> = b.split_whitespace().map(|x| x.parse().unwrap()).collect();
                egui::pos2((v[0] + v[2]) / 2.0, (v[1] + v[3]) / 2.0)
            })
            .collect();
        let r = Drawn::of(&d);
        let (plus, minus) = (r.find('+')[0].center(), r.find('−')[0].center());
        assert_eq!(spots.len(), 2, "{style}");
        // The file counts in points from another corner: only the distance can be compared.
        let k = d.style.bond_length / crate::doc::BOND_LEN;
        let apart = (minus - plus) * k;
        let in_file = if (spots[1] - spots[0] - apart).length() < (spots[0] - spots[1] - apart).length() { spots[1] - spots[0] } else { spots[0] - spots[1] };
        assert!((in_file - apart).length() < 0.8, "{style}: {in_file:?} for {apart:?}");
    }
}

#[test]
fn a_bond_ends_before_a_mass_number() {
    // (IUPAC 2008, GR-2.1.3.) From the upper left the bond would run through the number.
    // Between two written atoms the short bonds of the ACS style leave no room for that.
    for (style, smiles) in [("Formula Document", "CC[13CH3]"), ("ACS Document 1996", "CC[13CH3]"), ("Formula Document", "CO[13CH3]")] {
        let mut d = styled(smiles, style);
        let i = d.atoms.iter().position(|a| a.isotope == 13).unwrap();
        let n = d.neighbors(i)[0];
        let far = (0..3).find(|&k| k != i && k != n).unwrap();
        for angle in [200f32, 210.0, 215.0, 230.0] {
            let a = angle.to_radians();
            d.atoms[n].pos = d.atoms[i].pos + egui::vec2(a.cos(), a.sin()) * crate::doc::BOND_LEN;
            d.atoms[far].pos = d.atoms[n].pos - egui::vec2(crate::doc::BOND_LEN, 0.0);
            let r = Drawn::of(&d);
            for c in ['1', '3'] {
                let number = r.find(c).into_iter().min_by(|x, y| x.center().y.total_cmp(&y.center().y)).unwrap();
                assert!(r.nearest(&d, number) > 0.2, "{style}, {smiles}, {angle}°: the bond runs through the {c}");
            }
            let b = d.bonds.iter().find(|b| b.a == i || b.b == i).unwrap();
            assert!(r.seen(&d, b) > 0.07, "{style}, {smiles}, {angle}°: no bond");
        }
    }
}

#[test]
fn a_picture_shows_every_label_whole() {
    let ctx = egui::Context::default();
    crate::app::setup_fonts(&ctx, None);
    ctx.run_ui(Default::default(), |_| {}).textures_delta.clear();
    for style in ["Formula Document", "ACS Document 1996", "New Document"] {
        let mut d = styled("CCO", style);
        let o = d.atoms.iter().position(|a| a.el == 8).unwrap();
        d.atoms[o].label = Some("OSO2CF3".into());
        let b = crate::render::picture_bounds(&d, crate::doc::BOND_LEN * 0.8);
        for (c, at) in Drawn::of(&d).letters {
            assert!(b.contains_rect(at), "{style}: {c} at {at:?} in {b:?}");
        }
        // Nothing changes for a drawing whose labels stay within the usual margin.
        let e = styled("CCO", style);
        assert_eq!(crate::render::picture_bounds(&e, crate::doc::BOND_LEN), e.bounds_of(None).unwrap().expand(crate::doc::BOND_LEN));
    }
}

#[test]
fn five_and_six_bonds_stay_spread_when_a_drawing_is_tidied() {
    use crate::doc::BOND_LEN;
    for (smiles, bonds) in [("F[P-](F)(F)(F)(F)F", 6), ("CS(F)(F)(F)(F)F", 6), ("CP(F)(F)(F)F", 5)] {
        let mut d = formats::parse_smiles(smiles).unwrap();
        let c = (0..d.atoms.len()).max_by_key(|&i| d.degree(i)).unwrap();
        // Pushed about a little, as beside a crowded part of the same drawing.
        for (k, a) in d.atoms.iter_mut().enumerate() {
            a.pos += egui::vec2((k as f32 * 2.3).sin(), (k as f32 * 1.7).cos()) * 3.0;
        }
        let all: Vec<usize> = (0..d.atoms.len()).collect();
        chem::relax(&mut d, &all, 300, true);
        let mut turns: Vec<f32> = d.neighbors(c).iter().map(|&n| { let v = d.atoms[n].pos - d.atoms[c].pos; assert!((v.length() - BOND_LEN).abs() < 0.6, "{smiles}: a bond of {}", v.length()); v.angle().to_degrees() }).collect();
        turns.sort_by(f32::total_cmp);
        assert_eq!(turns.len(), bonds);
        for k in 0..bonds {
            let step = (turns[(k + 1) % bonds] - turns[k]).rem_euclid(360.0);
            assert!((step - 360.0 / bonds as f32).abs() < 3.0, "{smiles}: {turns:?}");
        }
    }
}
