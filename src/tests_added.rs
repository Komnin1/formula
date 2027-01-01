//! Hydrogen that goes with a suffix or a free valence of a ring: indicated, added and hydro
//! (P-31.1.4.3.4, P-58.2). Suffixes on the nitrogen, boron and other hetero atoms of a ring, and
//! rings with several free valences or charges.

use crate::names::{name_to_drawing, name_to_structure, same_structure, structure_names};

fn drawn(smiles: &str) -> crate::doc::Doc {
    crate::formats::parse_smiles(smiles).unwrap_or_else(|e| panic!("{smiles}: {e}"))
}

/// Each structure has the name beside it, and the name is read as the structure.
fn named(rows: &[(&str, &str)]) {
    let mut wrong = Vec::new();
    for (smiles, name) in rows {
        let d = drawn(smiles);
        let got = structure_names(&d).0.unwrap_or_default();
        if got != *name {
            wrong.push(format!("{smiles}: {got}, not {name}"));
        }
        match name_to_structure(name) {
            Some(back) if same_structure(&back, &d) && structure_names(&back).0.as_deref() == Some(*name) => {}
            _ => wrong.push(format!("{name} is not read as {smiles}")),
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Each name is read as the structure beside it.
fn read(rows: &[(&str, &str)]) {
    let mut wrong = Vec::new();
    for (name, smiles) in rows {
        match name_to_drawing(name) {
            Some(back) if same_structure(&back, &drawn(smiles)) => {}
            Some(back) => wrong.push(format!("{name}: {}, not {smiles}", crate::formats::write_smiles(&back))),
            None => wrong.push(format!("{name} is not read")),
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The ring's own indicated hydrogen goes to the groups where it can, what they need besides is
/// added behind their numbers, and the rest is hydro.
#[test]
fn hydrogen_that_goes_with_the_suffixes() {
    named(&[
        ("O=c1cc(Br)[nH]c(=O)[nH]1", "6-bromopyrimidine-2,4(1H,3H)-dione"),
        ("O=c1[nH]c(=O)c2cc(Cl)ccc2[nH]1", "6-chloroquinazoline-2,4(1H,3H)-dione"),
        ("CCN1C(=O)c2ccccc2C1=O", "2-ethyl-1H-isoindole-1,3(2H)-dione"),
        ("O=C1CC(=O)c2cc(Br)ccc12", "5-bromo-1H-indene-1,3(2H)-dione"),
        ("O=C1CCCc2cc(Br)ccc12", "6-bromo-3,4-dihydronaphthalen-1(2H)-one"),
        ("O=C1CCC(=O)c2cc(Br)ccc12", "6-bromo-2,3-dihydronaphthalene-1,4-dione"),
        ("O=C1CC(=O)c2ccccc2N1C", "1-methylquinoline-2,4(1H,3H)-dione"),
        ("O=C1NC(=O)c2ccccc2C1(C)C", "4,4-dimethylisoquinoline-1,3(2H,4H)-dione"),
        ("O=C1Nc2ccc(Br)cc2C1(C)C", "5-bromo-3,3-dimethyl-1,3-dihydro-2H-indol-2-one"),
        ("CCn1cnc2c1c(=O)[nH]c(=O)[nH]2", "7-ethyl-3,7-dihydro-1H-purine-2,6-dione"),
        ("CC12CCC(=O)C=C1CCC2=O", "7a-methyl-2,3,7,7a-tetrahydro-1H-indene-1,5(6H)-dione"),
        ("O=c1c2ccccc2[nH]c2cc(Cl)ccc12", "3-chloroacridin-9(10H)-one"),
        ("CC(C)(C)OC(=O)N1CCc2cc(Br)ccc2C1", "tert-butyl 6-bromo-3,4-dihydroisoquinoline-2(1H)-carboxylate"),
        ("OC(=O)N1c2ccccc2CC1", "2,3-dihydro-1H-indole-1-carboxylic acid"),
        ("N#CN1CCCc2ccccc12", "3,4-dihydroquinoline-1(2H)-carbonitrile"),
        ("NS(=O)(=O)N1CCc2ccccc2C1", "3,4-dihydroisoquinoline-2(1H)-sulfonamide"),
        ("OC(=O)C12CC=CC=C1C=CC=C2", "naphthalene-4a(4H)-carboxylic acid"),
    ]);
}

/// The same with a free valence; the numbering gives added hydrogen the lowest number left
/// after the free valence, whichever way round the ring is drawn.
#[test]
fn hydrogen_that_goes_with_a_free_valence() {
    named(&[
        ("CCC(=O)N1CCCc2ccccc12", "1-(3,4-dihydroquinolin-1(2H)-yl)propan-1-one"),
        ("OC(=O)CCN1C=CC=CC1", "3-(pyridin-1(2H)-yl)propanoic acid"),
        ("OC(=O)CCN1CC=CC=C1", "3-(pyridin-1(2H)-yl)propanoic acid"),
        ("OC(=O)CCN1C=CCC=C1", "3-(pyridin-1(4H)-yl)propanoic acid"),
        ("OC(=O)CCN1CCC=CC1", "3-(3,6-dihydropyridin-1(2H)-yl)propanoic acid"),
        ("OC(=O)CCN1C=CC(=O)NC1=O", "3-(2,4-dioxo-3,4-dihydropyrimidin-1(2H)-yl)propanoic acid"),
        ("OC(=O)CCN1C(=O)c2ccccc2C1=O", "3-(1,3-dioxo-1,3-dihydro-2H-isoindol-2-yl)propanoic acid"),
        ("OC(=O)c1ccccc1N1c2ccccc2Cc2ccccc12", "2-(acridin-10(9H)-yl)benzoic acid"),
        // Two of them.
        ("OC(=O)CCN1C=CN(CCC(=O)O)C=C1", "3,3′-(pyrazine-1,4-diyl)dipropanoic acid"),
        ("OC(=O)CCN1CCN(CCC(=O)O)c2ccccc12", "3,3′-(2,3-dihydroquinoxaline-1,4-diyl)dipropanoic acid"),
        ("OC(=O)CCC1(CCC(=O)O)Cc2ccccc2C1", "3,3′-(1,3-dihydro-2H-indene-2,2-diyl)dipropanoic acid"),
        ("OC(=O)CCN1CN(CCC(=O)O)Cc2ccccc12", "3,3′-(quinazoline-1,3(2H,4H)-diyl)dipropanoic acid"),
        ("OC(=O)CCN1C(=O)N(CCC(=O)O)c2ccccc12", "3,3′-(2-oxo-1H-benzimidazole-1,3(2H)-diyl)dipropanoic acid"),
        ("O=C(c1ccccc1)N1C[C@H](CO)N(C(=O)c2ccccc2)c2ccccc12", "[(2R)-2-(hydroxymethyl)-2,3-dihydroquinoxaline-1,4-diyl]bis(phenylmethanone)"),
        ("O=C1c2ccccc2C(=O)N1CCCN1C(=O)c2ccccc2C1=O", "2,2′-(propane-1,3-diyl)bis(1H-isoindole-1,3(2H)-dione)"),
    ]);
}

/// Hydroxy, amino and sulfanyl groups on a hetero atom of a ring are suffixes as on carbon, and
/// a formyl group there is a carbaldehyde; beside a senior group they are prefixes
/// (P-62.2.1.3, P-63.1.3, P-66.6.1.1.3).
#[test]
fn suffixes_on_the_hetero_atoms_of_a_ring() {
    named(&[
        ("NN1CCCC1", "pyrrolidin-1-amine"),
        ("ON1CCCC1", "pyrrolidin-1-ol"),
        ("SN1CCCC1", "pyrrolidine-1-thiol"),
        ("NN1CCSCC1", "thiomorpholin-4-amine"),
        ("Cc1ccc2nnn(O)c2c1", "6-methyl-1H-benzotriazol-1-ol"),
        ("CC1CCCCN1N(C)C", "N,N,2-trimethylpiperidin-1-amine"),
        ("O=C(NN1CCOCC1)c1ccccc1", "N-(morpholin-4-yl)benzamide"),
        ("NN1CCc2ccccc12", "2,3-dihydro-1H-indol-1-amine"),
        ("ON1CCc2ccccc2C1", "3,4-dihydroisoquinolin-2(1H)-ol"),
        ("OB1OCc2ccccc12", "2,1-benzoxaborol-1(3H)-ol"),
        ("OC1CCN(O)CC1", "piperidine-1,4-diol"),
        ("ON1CCC(CC1)C#N", "1-hydroxypiperidine-4-carbonitrile"),
        ("ON1C(=O)c2ccccc2C1=O", "2-hydroxy-1H-isoindole-1,3(2H)-dione"),
        ("NN1C(=O)CCC1=O", "1-aminopyrrolidine-2,5-dione"),
        ("COC1CCN(C)C1", "3-methoxy-1-methylpyrrolidine"),
        ("O=CN1CCCC1", "pyrrolidine-1-carbaldehyde"),
        ("O=CN1CCCc2ccccc12", "3,4-dihydroquinoline-1(2H)-carbaldehyde"),
        ("OC(=O)C1CCN(C=O)CC1", "1-formylpiperidine-4-carboxylic acid"),
    ]);
}

/// Ions and radicals of rings (P-71.2, P-72.2.2.1.1, P-73.2).
#[test]
fn hydrogen_that_goes_with_a_charge() {
    named(&[
        ("[N-]1C=CC=CC1", "pyridin-1(2H)-ide"),
        ("[N-]1CC=CC=C1", "pyridin-1(2H)-ide"),
        ("[N-]1CCCc2ccccc12", "3,4-dihydroquinolin-1(2H)-ide"),
        ("[Na+].[N-]1CCCc2ccccc12", "sodium 3,4-dihydroquinolin-1(2H)-ide"),
        ("[N-]1CC[N-]c2ccccc12", "2,3-dihydroquinoxaline-1,4-diide"),
        ("[N-]1C(=O)[N-]c2ccccc12", "2-oxo-1H-benzimidazole-1,3(2H)-diide"),
        ("O=c1cc[n-]c(=O)[n-]1", "2,4-dioxopyrimidine-1,3(2H,4H)-diide"),
        ("[N]1CC[N]c2ccccc12", "2,3-dihydroquinoxaline-1,4-diyl"),
    ]);
}

/// Names that put this hydrogen elsewhere, as Formula did itself and as papers do.
#[test]
fn other_places_for_the_hydrogen_are_read() {
    read(&[
        ("6-bromo-1,2,3,4-tetrahydropyrimidine-2,4-dione", "O=c1cc(Br)[nH]c(=O)[nH]1"),
        ("6-bromo-1,3-dihydropyrimidine-2,4-dione", "O=c1cc(Br)[nH]c(=O)[nH]1"),
        ("2-ethyl-2H-isoindole-1,3-dione", "CCN1C(=O)c2ccccc2C1=O"),
        ("2-ethyl-2,3-dihydro-1H-isoindole-1,3-dione", "CCN1C(=O)c2ccccc2C1=O"),
        ("2-ethylisoindoline-1,3-dione", "CCN1C(=O)c2ccccc2C1=O"),
        ("6-bromo-1,2,3,4-tetrahydronaphthalen-1-one", "O=C1CCCc2cc(Br)ccc12"),
        ("6-bromo-1-tetralone", "O=C1CCCc2cc(Br)ccc12"),
        ("1,2,3,4-tetrahydroquinoline-1-carbonitrile", "N#CN1CCCc2ccccc12"),
        ("1-(1,2,3,4-tetrahydroquinolin-1-yl)propan-1-one", "CCC(=O)N1CCCc2ccccc12"),
        ("3-(1,2-dihydropyridin-1-yl)propanoic acid", "OC(=O)CCN1C=CC=CC1"),
        ("3-(2,3-dihydro-1H-isoindol-2-yl)propanoic acid", "OC(=O)CCN1Cc2ccccc2C1"),
        ("3-(isoindolin-2-yl)propanoic acid", "OC(=O)CCN1Cc2ccccc2C1"),
        ("3,3'-(1,4-dihydropyrazine-1,4-diyl)dipropanoic acid", "OC(=O)CCN1C=CN(CCC(=O)O)C=C1"),
        ("3,3'-(1,2,3,4-tetrahydroquinoxaline-1,4-diyl)dipropanoic acid", "OC(=O)CCN1CCN(CCC(=O)O)c2ccccc12"),
        ("3,3'-(2,3-dihydro-1H-indene-2,2-diyl)dipropanoic acid", "OC(=O)CCC1(CCC(=O)O)Cc2ccccc2C1"),
        ("3,3'-(1H-indene-2,2(3H)-diyl)dipropanoic acid", "OC(=O)CCC1(CCC(=O)O)Cc2ccccc2C1"),
        ("3,3'-(2-oxo-1,3-dihydro-2H-benzimidazole-1,3-diyl)dipropanoic acid", "OC(=O)CCN1C(=O)N(CCC(=O)O)c2ccccc12"),
        ("3,3'-(6-oxo-1,6-dihydropyridine-1,3-diyl)dipropanoic acid", "OC(=O)CCn1cc(CCC(=O)O)ccc1=O"),
        ("3,3'-(2-oxopyridine-1(2H),5-diyl)dipropanoic acid", "OC(=O)CCn1cc(CCC(=O)O)ccc1=O"),
        ("3,3'-(1,6-dihydropyridine-1,3-diyl)dipropanoic acid", "OC(=O)CCN1C=C(CCC(=O)O)C=CC1"),
        ("3,3'-(1,2-dihydropyridine-1,3-diyl)dipropanoic acid", "OC(=O)CCN1CC(CCC(=O)O)=CC=C1"),
        ("1-aminopyrrolidine", "NN1CCCC1"),
        ("N-hydroxypyrrolidine", "ON1CCCC1"),
        ("4-aminothiomorpholine", "NN1CCSCC1"),
        ("1-formylpyrrolidine", "O=CN1CCCC1"),
        ("N-formylpyrrolidine", "O=CN1CCCC1"),
        ("(pyrrolidin-1-yl)methanone", "O=CN1CCCC1"),
        ("1-hydroxy-6-methylbenzotriazole", "Cc1ccc2nnn(O)c2c1"),
        ("1,2,3,4-tetrahydroquinolin-1-ide", "[N-]1CCCc2ccccc12"),
        ("sodium 1,2,3,4-tetrahydroquinolin-1-ide", "[Na+].[N-]1CCCc2ccccc12"),
        ("1,2,3,4-tetrahydroquinoxaline-1,4-diide", "[N-]1CC[N-]c2ccccc12"),
    ]);
}

/// Letters stay where the name puts them: in a middle group with added hydrogen, beside units
/// with letters of their own, and in an amide group with a group on its nitrogen.
#[test]
fn configurations_beside_these_groups_are_read() {
    for (name, wanted) in [
        ("[(2R)-2-(hydroxymethyl)-1,2,3,4-tetrahydroquinoxaline-1,4-diyl]bis(phenylmethanone)", "[(2R)-2-(hydroxymethyl)-2,3-dihydroquinoxaline-1,4-diyl]bis(phenylmethanone)"),
        ("dimethyl (2E,2'E)-4,4'-{[(1R,2S)-cyclopentane-1,2-diyl]bis(oxy)}bis(but-2-enoate)", "dimethyl (2E,2′E)-4,4′-{[(1R,2S)-cyclopentane-1,2-diyl]bis(oxy)}di(but-2-enoate)"),
        // (The places of the groups and those of the letters counted by one numbering.)
        ("((1R,2S,4S)-bicyclo[2.2.1]heptane-2,3-diyl)bis(methylene) diacetate", "[(1R,2S,4S)-bicyclo[2.2.1]heptane-2,3-diyl]bis(methylene) diacetate"),
        ("[(1R,2S,3R,4S)-bicyclo[2.2.1]heptane-2,3-diyl]bis(methylene) diacetate", "[(1R,2S,3R,4S)-bicyclo[2.2.1]heptane-2,3-diyl]bis(methylene) diacetate"),
        // (A group of the middle group with a configuration of its own.)
        ("(2-((1S,2R)-2-ethylcyclopropyl)ethane-1,1-diyl)dibenzene", "1,1′-{2-[(1S,2R)-2-ethylcyclopropyl]ethane-1,1-diyl}dibenzene"),
        ("2,2'-(2-((1S,2R)-2-ethylcyclopropyl)ethane-1,1-diyl)dipyridine", "2,2′-{2-[(1S,2R)-2-ethylcyclopropyl]ethane-1,1-diyl}dipyridine"),
        ("4,4'-((2R,3S)-2,3-diethylbutane-1,4-diyl)diphenol", "4,4′-[(2R,3S)-2,3-diethylbutane-1,4-diyl]diphenol"),
        ("(2S)-2-[(2R)-N,2-dimethylbutanamido]propanoic acid", "(2S)-2-[(2R)-N,2-dimethylbutanamido]propanoic acid"),
        ("(2S)-2-[(2R)-N-methyl-2-hydroxybutanamido]propanoic acid", "(2S)-2-[(2R)-2-hydroxy-N-methylbutanamido]propanoic acid"),
        ("(2S)-2-[(6R)-N,6-dimethyl-4-oxo-3-oxa-5-azaheptan-7-amido]propanoic acid", "(2S)-2-{(2R)-2-[(ethoxycarbonyl)amino]-N-methylpropanamido}propanoic acid"),
    ] {
        let d = name_to_drawing(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert_eq!(structure_names(&d).0.as_deref(), Some(wanted), "{name}");
    }
}

/// These names are translated whole: none falls back to English.
#[test]
fn every_language_takes_the_hydrogen_along() {
    for code in ["ru", "de", "fr", "es", "pt-BR", "ja", "ko", "zh-CN"] {
        let g = crate::localname::grammar(code);
        for smiles in [
            "CCc1cc(=O)[nH]c(=O)[nH]1",
            "CCN1C(=O)c2ccccc2C1=O",
            "O=C1CCCc2cc(Br)ccc12",
            "CCC(=O)N1CCCc2ccccc12",
            "OC(=O)CCN1CN(CCC(=O)O)Cc2ccccc12",
            "O=CN1CCCc2ccccc12",
            "NN1CCCCC1CC",
            "ON1CCCCC1CC",
        ] {
            let d = drawn(smiles);
            let english = structure_names(&d).0;
            let local = crate::localname::names(g, || structure_names(&d)).0;
            assert!(english.is_some() && local.is_some() && local != english, "{code}: {local:?}");
            let kept = |t: &Option<String>| t.as_deref().unwrap_or_default().matches("H)").count();
            assert_eq!(kept(&local), kept(&english), "{code}: {local:?}");
        }
    }
}

/// Halogen atoms with oxygen atoms or further bonds of their own (P-61.3.2.3, P-68.5).
#[test]
fn halogen_groups_and_iodanes() {
    for (smiles, name) in [
        ("O=Ic1ccc(F)cc1", "1-fluoro-4-iodosylbenzene"),
        ("O=I(=O)c1cccnc1", "3-iodylpyridine"),
        ("Cc1ccccc1Cl(=O)(=O)=O", "1-methyl-2-perchlorylbenzene"),
        ("CC(=O)OI(OC(C)=O)c1ccc(F)cc1", "bis(acetyloxy)(4-fluorophenyl)-λ³-iodane"),
        ("OI(O)c1ccc(C)cc1", "(4-methylphenyl)-λ³-iodanediol"),
        ("OC(=O)c1ccc(cc1)I(Cl)Cl", "4-(dichloro-λ³-iodanyl)benzoic acid"),
        ("CCCN(Cl)CC", "ethyl(propyl)hypochlorous amide"),
        ("CCN(C)Br(=O)=O", "ethyl(methyl)bromic amide"),
        ("CC(=O)N(C)Cl", "N-chloro-N-methylacetamide"),
        ("OI1(=O)OC(=O)c2cc(F)ccc12", "5-fluoro-1-hydroxy-1λ⁵,2-benziodoxole-1,3-dione"),
    ] {
        let d = drawn(smiles);
        assert_eq!(structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = name_to_drawing(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // The older words for the same groups.
    for (written, name) in [
        ("(diacetoxyiodo)benzene", "bis(acetyloxy)(phenyl)-λ³-iodane"),
        ("4-iodosotoluene", "1-iodosyl-4-methylbenzene"),
        ("2-iodoxybenzoic acid", "2-iodylbenzoic acid"),
        ("N-chloroethanamine", "ethylhypochlorous amide"),
    ] {
        let d = name_to_drawing(written).unwrap_or_else(|| panic!("{written} is not read"));
        assert_eq!(structure_names(&d).0.as_deref(), Some(name), "{written}");
    }
}

/// Chalcone, the ketone with a retained name: groups on its rings only, and only the E isomer
/// (P-64.2.1.1).
#[test]
fn chalcones() {
    for (smiles, name) in [
        ("O=C(/C=C/c1ccccc1)c1ccccc1", "chalcone"),
        ("O=C(/C=C/c1ccc(N(C)C)cc1)c1ccccc1O", "4-(dimethylamino)-2′-hydroxychalcone"),
        ("COc1cc(OC)cc(/C=C/C(=O)c2ccc(F)cc2)c1", "4′-fluoro-3,5-dimethoxychalcone"),
        ("O=C(/C=C/c1ccccc1Cl)c1ccc(cc1)-c1ccncc1", "2-chloro-4′-(pyridin-4-yl)chalcone"),
        // With another ketone, a senior group or another configuration it is no chalcone.
        ("O=C(/C=C\\c1ccccc1)c1ccccc1", "(2Z)-1,3-diphenylprop-2-en-1-one"),
        ("O=C(C=Cc1ccccc1)c1ccccc1", "(2Ξ)-1,3-diphenylprop-2-en-1-one"),
        ("CC(=O)c1ccc(/C=C/C(=O)c2ccccc2)cc1", "(2E)-3-(4-acetylphenyl)-1-phenylprop-2-en-1-one"),
        ("O=C(/C(C)=C/c1ccccc1)c1ccccc1", "(2E)-2-methyl-1,3-diphenylprop-2-en-1-one"),
        ("OC(=O)c1ccc(cc1)/C=C/C(=O)c1ccccc1", "4-[(1E)-3-oxo-3-phenylprop-1-en-1-yl]benzoic acid"),
    ] {
        let d = drawn(smiles);
        assert_eq!(structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = name_to_drawing(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
}

/// Bridges over fused rings: benzo heterocycles keep their numbers, a bridge of more than one
/// element is a composite one, and the fused rings have as few heteroatoms as they can
/// (P-25.4.2.3, P-25.4.3.4.2).
#[test]
fn bridged_heterocycles_and_composite_bridges() {
    for (smiles, name) in [
        ("C1NC2CC(C1)c1ccc(F)cc1C2", "9-fluoro-1,2,3,4,5,6-hexahydro-2,6-methano-3-benzazocine"),
        ("CN1CC2CC(C1)c1ccccc12", "3-methyl-2,3,4,5-tetrahydro-1H-1,5-methano-3-benzazepine"),
        ("C1CCC23CCNC(C2C1)Cc1ccccc13", "1,3,4,9,10,10a-hexahydro-2H-10,4a-(azanoethano)phenanthrene"),
        ("C1CCC23NCCC(C2C1)Cc1ccccc13", "1,3,4,9,10,10a-hexahydro-2H-4a,10-(azanoethano)phenanthrene"),
        ("C1OC2C=CC1c1ccccc12", "1,4-dihydro-1,4-(epoxymethano)naphthalene"),
        ("C1=CC2OOC1c1ccccc12", "1,4-dihydro-1,4-epidioxynaphthalene"),
        ("C1=CC2N=NC1c1ccccc12", "1,4-dihydro-1,4-diazenonaphthalene"),
    ] {
        let d = drawn(smiles);
        assert_eq!(structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = name_to_drawing(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
}

/// Hydrazides of the acids of phosphorus, arsenic and sulfur: their nitrogens are 1 and 2
/// (P-67.1.2.6.1), and beside an ester, a halide or an amide they are an infix.
#[test]
fn hydrazides_of_phosphorus_acids() {
    for (smiles, name) in [
        ("CCN(N)P(=O)(N(CC)N)N(CC)N", "1,1′,1′′-triethylphosphoric trihydrazide"),
        ("CN(C)NP(=O)(c1ccccc1)c1ccccc1", "2,2-dimethyl-P,P-diphenylphosphinic hydrazide"),
        ("NNP(c1ccccc1)c1ccccc1", "diphenylphosphinous hydrazide"),
        ("CP(=S)(NN)NN", "methylphosphonothioic dihydrazide"),
        ("CCOP(=O)(NN)OCC", "diethyl phosphorohydrazidate"),
        ("CCOP(=S)(OCC)NN(C)C", "O,O-diethyl 2,2-dimethylphosphorohydrazidothioate"),
        ("NNP(=O)(Cl)Cl", "phosphorohydrazidic dichloride"),
        ("CN(C)P(=O)(N(C)C)NN", "N,N,N′,N′-tetramethylphosphorohydrazidic diamide"),
        ("NNS(=O)(=O)NN", "sulfuric dihydrazide"),
        // The hydrazide of a carboxylic acid is senior.
        ("CC(=O)NNP(=O)(c1ccccc1)c1ccccc1", "N′-(diphenylphosphinoyl)acetohydrazide"),
    ] {
        let d = drawn(smiles);
        assert_eq!(structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = name_to_drawing(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
}

/// Names with groups on both ends of a carbothiohydrazide, and sulfamates with an anilino group:
/// what is written is read.
#[test]
fn names_of_carbothiohydrazides_and_sulfamates_read_back() {
    let name = |s: &str| {
        let (d, _) = crate::formats::parse_smiles(s).map(|d| (d, ())).unwrap();
        crate::names::structure_names(&d).0.unwrap_or_default()
    };
    for (smi, want) in [
        ("CNS(=O)(=O)OCC(=O)Nc1cccc(C(N)=O)c1", "2-(3-carbamoylanilino)-2-oxoethyl N-methylsulfamate"),
        ("Cc1cccc(NCCOS(N)(=O)=O)c1", "2-(3-methylanilino)ethyl sulfamate"),
        ("c1ccccc1NNC(=S)N=Nc1ccccc1", "(1Ξ)-N′,2-diphenyldiazenecarbothiohydrazide"),
        ("CC(C)=NNC(=S)NNc1ccccc1", "N′-phenyl-2-(propan-2-ylidene)hydrazine-1-carbothiohydrazide"),
        ("c1ccccc1/C=N/NC(=S)N/N=C/c1ccco1", "(2E)-N′-[(E)-benzylidene]-2-[(furan-2-yl)methylidene]hydrazine-1-carbothiohydrazide"),
    ] {
        assert_eq!(name(smi), want, "{smi}");
        let back = crate::names::name_to_drawing(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert_eq!(crate::names::structure_names(&back).0.as_deref(), Some(want), "{want} read back");
    }
}

/// Two amidines in one name number the marks of their nitrogen atoms, "N′¹" and "N′⁴"; a group
/// there is never left out. "Didehydro" on a saturated ring is a double bond, and a salt whose
/// cation is not counted is that of the suffix alone.
#[test]
fn marks_of_two_amidines_and_other_small_readings() {
    let same = |name: &str, smiles: &str| {
        let back = name_to_drawing(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &drawn(smiles)), "{name} reads as another structure");
    };
    for (smiles, name) in [
        ("ON=C(N)c1ccc(C(N)=NO)cc1", "N′¹,N′⁴-dihydroxybenzene-1,4-dicarboximidamide"),
        ("ON=C(N)CCC(N)=NO", "N′¹,N′⁴-dihydroxybutanediimidamide"),
        ("c1ccc(-c2ccc(OP(Oc3ccc(-c4ccccc4)cc3)Oc3ccc(-c4ccccc4)cc3)cc2)cc1", "tri([1,1′-biphenyl]-4-yl) phosphite"),
        ("c1ccc(-c2ccc(OP(C)C)cc2)cc1", "[1,1′-biphenyl]-4-yl dimethylphosphinite"),
    ] {
        assert_eq!(structure_names(&drawn(smiles)).0.as_deref(), Some(name), "{smiles}");
        same(name, smiles);
    }
    same("N'1,N'3-dimethylisophthalimidamide", "CN=C(N)c1cccc(C(N)=NC)c1");
    same("N¹-ethyl-N′⁴-hydroxybenzene-1,4-dicarboximidamide", "CCNC(=N)c1ccc(C(N)=NO)cc1");
    same("N′¹,N′⁴-dimethylbenzene-1,4-dicarbohydrazonamide", "CNN=C(N)c1ccc(C(N)=NNC)cc1");
    same("3,4-didehydropiperidine", "C1NCC=CC1");
    same("2,3-didehydrooxolane", "C1=COCC1");
    same("sodium 2-phosphonoacetate", "[Na+].[O-]C(=O)CP(=O)(O)O");
    same("trisodium 2-phosphonoacetate", "[Na+].[Na+].[Na+].[O-]C(=O)CP(=O)([O-])[O-]");
    same("sodium 2-(phosphonooxy)acrylate", "[Na+].[O-]C(=O)C(=C)OP(=O)(O)O");
}

/// Names copied from a PDF, with one sign for "fi" and "fl"; "tert-butane" with a suffix; and
/// the oxides of nitrogen and phosphorus by the Russian names Formula writes.
#[test]
fn letters_of_a_pdf_and_russian_oxides() {
    for (name, smiles) in [
        ("tri\u{fb02}uoroacetic acid", "FC(F)(F)C(=O)O"),
        ("4-\u{fb02}uorobenzaldehyde", "Fc1ccc(C=O)cc1"),
        ("diethyl ketomalonate", "CCOC(=O)C(=O)C(=O)OCC"),
        ("tert-butanethiol", "CC(C)(C)S"),
        ("(R)-tert-butanesulfinamide", "CC(C)(C)[S@@](=O)N"),
        ("N-benzylidene-tert-butanesulfinamide", "CC(C)(C)S(=O)N=Cc1ccccc1"),
        ("t-butylsulfonamide", "CC(C)(C)S(N)(=O)=O"),
        ("N-tert-butylbenzenesulfonamide", "CC(C)(C)NS(=O)(=O)c1ccccc1"),
        ("пентаоксид диазота", "O=[N+]([O-])O[N+](=O)[O-]"),
        ("тетраоксид диазота", "O=[N+]([O-])[N+](=O)[O-]"),
        ("триоксид диазота", "O=N[N+](=O)[O-]"),
        ("декаоксид тетрафосфора", "O=P12OP3(=O)OP(=O)(O1)OP(=O)(O3)O2"),
        ("гексаоксид тетрафосфора", "P12OP3OP(O1)OP(O3)O2"),
    ] {
        let back = name_to_drawing(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &drawn(smiles)), "{name} reads as another structure");
    }
}

/// Iminium ions with the same group on nitrogen and on carbon, with branched groups, with two
/// unlike groups and with a second double bond (P-73.1.2.1).
#[test]
fn iminium_ions_with_merged_and_unlike_groups() {
    for (smi, want) in [
        ("C[N+](C)=C1CCC(C)CC1", "N,N,4-trimethylcyclohexan-1-iminium"),
        ("C[N+](C)=CC=C(C)C", "N,N,3-trimethylbut-2-en-1-iminium"),
        ("CC[N+](CC)=C1CCC(CC)CC1", "N,N,4-triethylcyclohexan-1-iminium"),
        ("CN(C)c1ccc2c(c1)[Si](C)(C)c1cc(ccc1=C2c1ccccc1)=[N+](C)C", "7-(dimethylamino)-N,N,5,5-tetramethyl-10-phenyldibenzo[b,e]silin-3(5H)-iminium"),
        ("CC(C)[N+](C(C)C)=C", "N,N-di(propan-2-yl)methaniminium"),
        ("ClCC[N+](CCCl)=C", "N,N-bis(2-chloroethyl)methaniminium"),
        ("CC[N+](C)=C1CCCCC1", "N-ethyl-N-methylcyclohexaniminium"),
        ("CC[N+](C)=C1CCC(CC)CC1", "N,4-diethyl-N-methylcyclohexan-1-iminium"),
        ("C/[N+](c1ccccc1)=C/C", "(Z)-N-methyl-N-phenylethaniminium"),
        ("C[N+](OC)=C", "N-methoxy-N-methylmethaniminium"),
        ("C=[N+](C)CCOC(=O)c1ccc(OC)cc1", "N-{2-[(4-methoxybenzoyl)oxy]ethyl}-N-methylmethaniminium"),
        ("C=[N+](CCOC(C)=O)CCOC(C)=O", "N,N-bis[2-(acetyloxy)ethyl]methaniminium"),
        ("C[N+](C)=C/C=C/N(C)C", "(2E)-3-(dimethylamino)-N,N-dimethylprop-2-en-1-iminium"),
        ("C[N+](C)=CC=CN(C)C", "(2Ξ)-3-(dimethylamino)-N,N-dimethylprop-2-en-1-iminium"),
        ("C[N+](C)(C)C(=O)c1ccc(C)cc1", "N,N,N,4-tetramethylbenzamidium"),
        ("C[N+](C)=C(c1ccc(C)cc1)N(C)C", "N,N,N′,N′,4-pentamethylbenzene-1-carboximidamidium"),
        // (A group whose ring has a letter with a prime.)
        ("C1=CCOc2cc3OCC=Cc3c(CCSC(N)=[NH2+])c12", "S-[2-(2H,8H-benzo[1,2-b:5,4-b′]dipyran-5-yl)ethyl]thiouronium"),
        ("[CH2]c1c2ccoc2cc2occc12", "(benzo[1,2-b:5,4-b′]difuran-4-yl)methyl"),
        // (With oxygen on the carbon atom it is no imine's ion.)
        ("CC[N+](CC)=C(C)O", "diethyl(1-hydroxyethylidene)azanium"),
    ] {
        let d = crate::formats::parse_smiles(smi).unwrap();
        assert_eq!(crate::iupac::structure_to_name(&d).as_deref(), Some(want), "{smi}");
        let back = crate::names::name_to_structure(want).unwrap_or_else(|| panic!("{want} is not read"));
        assert_eq!(crate::iupac::structure_to_name(&back).as_deref(), Some(want), "{want} does not read back");
    }
}

/// Morpholine with selenium or tellurium for its oxygen (P-22.2.1), the anilide of oxalic acid
/// (P-65.1.6.2), and an ester group on a hydrazinyl group, which makes no "…hydrazido".
#[test]
fn selenomorpholine_anilides_and_ester_groups_on_hydrazine() {
    for (smiles, name) in [
        ("C1CNCC[Se]1", "selenomorpholine"),
        ("CCN1CC[Te]CC1", "4-ethyltelluromorpholine"),
        ("OC(=O)CCN1CC[Se]CC1", "3-(selenomorpholin-4-yl)propanoic acid"),
        ("CCOC(=O)C(=O)Nc1ccccc1", "ethyl anilino(oxo)acetate"),
        ("CCOC(=O)C(=O)NC1CCCCC1", "ethyl cyclohexyloxamate"),
        ("CCOC(=O)NNCCC(=O)O", "3-[2-(ethoxycarbonyl)hydrazin-1-yl]propanoic acid"),
        ("CC(C)(C)OC(=O)NN(C)CCC(=O)O", "3-[2-(tert-butoxycarbonyl)-1-methylhydrazin-1-yl]propanoic acid"),
        ("CC(=O)NNCCC(=O)O", "3-acetohydrazidopropanoic acid"),
        ("c1ccc2c(c1)Oc1ccccc1[SbH]2", "10H-phenoxastibinine"),
    ] {
        let d = drawn(smiles);
        assert_eq!(structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = name_to_drawing(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
    // A double-bonded group takes two of the bonds that the mark counts.
    for (name, smiles) in [
        ("oxo-λ⁵-phosphane", "O=[PH3]"),
        ("(oxo-λ⁵-phosphanyl)benzene", "O=[PH2]c1ccccc1"),
        ("[methyl(oxo)-λ⁵-phosphanyl]benzene", "C[PH](=O)c1ccccc1"),
        ("dimethyl(oxo)-λ⁶-sulfane", "C[SH2](C)=O"),
        ("(dioxo-λ⁵-iodanyl)benzene", "O=I(=O)c1ccccc1"),
        ("3-[2-(oxo-λ⁵-azanyl)ethyl]benzoic acid", "O=[NH2]CCc1cccc(c1)C(=O)O"),
        ("trimethyl(methylidene)-λ⁵-phosphane", "C=P(C)(C)C"),
    ] {
        let back = name_to_drawing(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &drawn(smiles)), "{name} reads as another structure");
    }
    let bare = name_to_drawing("phenoxastibinine").expect("the name without its hydrogen");
    assert_eq!(structure_names(&bare).0.as_deref(), Some("10H-phenoxastibinine"));
}

/// Like rings with nitrogen on one atom of phosphorus, silicon, boron or the like are named
/// together (P-41, P-51.3.1); rings of a lower class are groups on that atom.
#[test]
fn like_rings_on_one_phosphorus_or_silicon_atom() {
    for (smiles, name) in [
        ("P(c1cccnc1)(c1cccnc1)c1cccnc1", "3,3′,3″-phosphanetriyltripyridine"),
        ("CCP(c1ccncc1)c1ccncc1", "4,4′-(ethylphosphanediyl)dipyridine"),
        ("c1ccncc1P(c1ccccc1)c1cccnc1", "3,3′-(phenylphosphanediyl)dipyridine"),
        ("P(N1CCCC1)(N1CCCC1)N1CCCC1", "1,1′,1″-phosphanetriyltripyrrolidine"),
        ("C[As](c1ccccn1)c1ccccn1", "2,2′-(methylarsanediyl)dipyridine"),
        ("B(c1ccncc1)(c1ccncc1)c1ccncc1", "4,4′,4″-boranetriyltripyridine"),
        ("[SiH2](c1ccccn1)c1ccccn1", "2,2′-silanediyldipyridine"),
        ("C[Si](c1cccnc1)(c1cccnc1)c1cccnc1", "3,3′,3″-(methylsilanetriyl)tripyridine"),
        ("C(P(c1ccccn1)c1ccccn1)CP(c1ccccn1)c1ccccn1", "2,2′,2″,2‴-[ethane-1,2-diylbis(phosphanetriyl)]tetrapyridine"),
        ("P(c1ccoc1)(c1ccoc1)c1ccoc1", "tri(furan-3-yl)phosphane"),
        ("P(c1ccccc1)(c1ccccc1)c1ccccn1", "2-(diphenylphosphanyl)pyridine"),
    ] {
        let d = drawn(smiles);
        assert_eq!(structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = name_to_drawing(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
}

/// Small names: an imine whose groups are all on its centre writes no letters, a triple bond
/// counts with the double ones in a bridged ring, groups on hydrazine and nitramide.
#[test]
fn small_names_of_imines_and_hydrazines() {
    for (smiles, name) in [
        ("CS(=N)(=N)CC", "ethyl(methyl)-λ⁶-sulfanediimine"),
        ("CS(=N)(=NC)C", "N,S,S-trimethyl-λ⁶-sulfanediimine"),
        ("CCP(CC)(CC)=N", "P,P,P-triethyl-λ⁵-phosphanimine"),
        ("CCP(CC)(CC)=[N-]", "triethyl-λ⁵-phosphaniminide"),
        ("CCP(CC)(CC)=[N]", "triethyl-λ⁵-phosphaniminyl"),
        ("C12C#CCCCCCCCCCCCC(CCC1)C2", "bicyclo[13.3.1]nonadec-2-yne"),
        ("FNN=[SiH2]", "fluoro(silylidene)hydrazine"),
        ("O=C=NN(C)[N+](=O)[O-]", "isocyanato(methyl)nitramide"),
        ("N#CO[Si](O)(O)O", "cyanatosilicic acid"),
        ("N=NC(=O)NNCC(=O)O", "[(Ξ)-diazenecarbohydrazido]acetic acid"),
    ] {
        let d = drawn(smiles);
        assert_eq!(structure_names(&d).0.as_deref(), Some(name), "{smiles}");
        let back = name_to_drawing(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
}

/// A metallocene is one ring system with its metal (P-69.2.7): suffixes and prefixes on it, a
/// group of it, two of them, and larger names with it. The drawing shows the ions.
#[test]
fn metallocenes_are_ring_systems() {
    const CP: &str = "[CH-]1C=CC=C1";
    for (smiles, name) in [
        (format!("{CP}.{CP}.[Fe+2]"), "ferrocene"),
        (format!("{CP}.{CP}.[Os+2]"), "osmocene"),
        (format!("C[C-]1C=CC=C1.{CP}.[Fe+2]"), "methylferrocene"),
        ("C[C-]1C=CC=C1.C[C-]1C=CC=C1.[Ru+2]".to_string(), "1,1′-dimethylruthenocene"),
        ("C[C-]1C=CC(C)=C1.C[C-]1C=CC=C1.[Fe+2]".to_string(), "1,1′,3-trimethylferrocene"),
        ("Br[C-]1C=CC=C1.C[C-]1C=CC=C1.[Fe+2]".to_string(), "1-bromo-1′-methylferrocene"),
        (format!("OC(=O)[C-]1C=CC=C1.{CP}.[Fe+2]"), "ferrocenecarboxylic acid"),
        ("OC(=O)[C-]1C=CC=C1.OC(=O)[C-]1C=CC=C1.[Fe+2]".to_string(), "ferrocene-1,1′-dicarboxylic acid"),
        ("OC(=O)[C-]1C=CC=C1.N[C-]1C=CC=C1.[Fe+2]".to_string(), "1′-aminoferrocene-1-carboxylic acid"),
        ("COC(=O)[C-]1C=CC=C1.COC(=O)[C-]1C=CC=C1.[Fe+2]".to_string(), "dimethyl ferrocene-1,1′-dicarboxylate"),
        ("OC[C-]1C=CC=C1.OC[C-]1C=CC=C1.[Fe+2]".to_string(), "(ferrocene-1,1′-diyl)dimethanol"),
        (format!("OCC[C-]1C=CC=C1.{CP}.[Os+2]"), "2-osmocenylethan-1-ol"),
        (format!("c1ccccc1C(=O)c1ccccc1C(=O)[C-]1C=CC=C1.{CP}.[Fe+2]"), "(2-benzoylphenyl)(ferrocenyl)methanone"),
        (format!("OC(=O)c1ccccc1C(=O)[C-]1C=CC=C1.{CP}.[Fe+2]"), "2-(ferrocenecarbonyl)benzoic acid"),
        (format!("C([C-]1C=CC=C1)(=O)[C-]1C=CC=C1.{CP}.[Fe+2].{CP}.[Fe+2]"), "diferrocenylmethanone"),
        (format!("C(C[C-]1C=CC=C1)[C-]1C=CC=C1.{CP}.[Ru+2].{CP}.[Ru+2]"), "1,1″-(ethane-1,2-diyl)diruthenocene"),
        (format!("[C-]1(C=CC=C1)[C-]1C=CC=C1.{CP}.[Fe+2].{CP}.[Fe+2]"), "1,1″-biferrocene"),
        ("[C-]1(C=CC=C1)[C-]1C=CC=C1.C[C-]1C=CC=C1.[Fe+2].C[C-]1C=CC=C1.[Fe+2]".to_string(), "1′,1‴-dimethyl-1,1″-biferrocene"),
        ("C([C-]1C=CC=C1)[C-]1C=CC=C1.C([C-]1C=CC=C1)[C-]1C=CC=C1.[Fe+2].[Fe+2]".to_string(), "1,3(1,1′)-diferrocenacyclotetraphane"),
        ("[C-]1(CCC[C-]2C=CC=C2)C=CC=C1.[Fe+2]".to_string(), "1(1,1′)-ferrocenacyclotetraphane"),
        ("[C-]1([Si](C)(C)[C-]2C=CC=C2)C=CC=C1.[Fe+2]".to_string(), "(ferrocene-1,1′-diyl)di(methyl)silane"),
        ("[C-]1(C(CCC(=O)O)CC[C-]2C=CC=C2)C=CC=C1.[Fe+2]".to_string(), "4,6-(ferrocene-1,1′-diyl)hexanoic acid"),
        ("[CH-]1C=CC2=CC=CC=C12.[CH-]1C=CC=C1.[Ru+2]".to_string(), "benzoruthenocene"),
        (format!("C[N+](C)(C)C[C-]1C=CC=C1.{CP}.[Fe+2].[I-]"), "1-ferrocenyl-N,N,N-trimethylmethanaminium iodide"),
    ] {
        let d = drawn(&smiles);
        assert_eq!(crate::names::name_together(&d).as_deref(), Some(name), "{smiles}");
        let back = name_to_drawing(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(crate::names::same_structure(&crate::formats::expand_labels(&back), &d), "{name} reads as another structure");
    }
}

/// Older names of such compounds, and names that leave out a number they need.
#[test]
fn older_names_of_metallocenes() {
    for (older, now) in [
        ("bis(cyclopentadienyl)iron", "ferrocene"),
        ("dicyclopentadienylruthenium(II)", "ruthenocene"),
        ("bis(pentamethylcyclopentadienyl)iron", "decamethylferrocene"),
        ("1,1'-ferrocenedicarboxylic acid", "ferrocene-1,1′-dicarboxylic acid"),
        ("1,1'-ferrocenedimethanol", "(ferrocene-1,1′-diyl)dimethanol"),
        ("ferroceneboronic acid", "ferrocenylboronic acid"),
        ("ferrocenoyl chloride", "ferrocenecarbonyl chloride"),
        ("ferrocenecarboxaldehyde", "ferrocenecarbaldehyde"),
        ("1,1'-diacetylferrocene", "1,1′-(ferrocene-1,1′-diyl)di(ethan-1-one)"),
        ("biferrocene", "1,1″-biferrocene"),
        ("[3]ferrocenophane", "1(1,1′)-ferrocenacyclotetraphane"),
        ("[3]ferrocenophan-1-one", "1(1,1′)-ferrocenacyclotetraphan-2-one"),
        ("[1.1]ferrocenophane", "1,3(1,1′)-diferrocenacyclotetraphane"),
        ("1,1'-trimethyleneferrocene", "1(1,1′)-ferrocenacyclotetraphane"),
        ("1,1′-(4-carboxybutane-1,3-diyl)ferrocene", "3,5-(ferrocene-1,1′-diyl)pentanoic acid"),
    ] {
        let d = name_to_drawing(older).unwrap_or_else(|| panic!("{older} is not read"));
        assert_eq!(crate::names::name_together(&d).as_deref(), Some(now), "{older}");
    }
    for unclear in ["dimethylferrocene", "(methylferrocenyl)methanol", "4-(bromoferrocenyl)benzoic acid"] {
        assert!(name_to_drawing(unclear).is_none(), "{unclear}");
    }
    assert!(name_to_drawing("ferrocenium hexafluorophosphate").is_some_and(|d| d.fragments().len() == 4));
}
