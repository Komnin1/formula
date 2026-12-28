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
        ("dimethyl (2E,2'E)-4,4'-{[(1R,2S)-cyclopentane-1,2-diyl]bis(oxy)}bis(but-2-enoate)", "methyl (2E)-4-{[(1R,2S)-2-{[(2E)-4-methoxy-4-oxobut-2-en-1-yl]oxy}cyclopentyl]oxy}but-2-enoate"),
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
