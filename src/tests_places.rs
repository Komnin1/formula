//! Numbers in names: left out where no other place is possible, and kept where they are needed.
//! Groups on the nitrogen of an amide prefix, and the acyl groups of acid halides.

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

/// P-14.3.3 to P-14.3.4.6: all the numbers of a name or none, and none where every place is like
/// the others or every place is taken by the same group.
#[test]
fn numbers_only_where_there_is_a_choice() {
    named(&[
        ("C1OC1CI", "(iodomethyl)oxirane"),
        ("C1SC1CC", "ethylthiirane"),
        ("C1OC1C(=O)O", "oxiranecarboxylic acid"),
        ("C1[Se]C1c1ccccc1", "phenylselenirane"),
        ("Brc1cnccn1", "bromopyrazine"),
        ("N#Cc1cnccn1", "pyrazinecarbonitrile"),
        ("CCNc1cnccn1", "N-ethylpyrazinamine"),
        ("Oc1cnccn1", "pyrazinol"),
        ("COc1cnccn1", "methoxypyrazine"),
        ("Ic1cc2ccc3ccc4ccc5ccc6ccc1c1c2c3c4c5c61", "iodocoronene"),
        ("Sc1c(S)c(S)c(S)c(S)c1S", "benzenehexathiol"),
        ("NC(N)=C(N)N", "ethenetetramine"),
        ("OC(=O)C(C(O)=O)=C(C(O)=O)C(O)=O", "ethenetetracarboxylic acid"),
        ("O=C1C(=O)C1=O", "cyclopropanetrione"),
        ("O=C1C(=O)C(=O)C(=O)C1=O", "cyclopentanepentone"),
        ("C1SSSSS1", "pentathiane"),
        ("BrC1SSS1", "bromotrithietane"),
        ("CCC1OOO1", "ethyltrioxetane"),
        ("C1CCCCCCCCCCCCO1", "oxacyclotetradecane"),
        ("O=C1CCCCCCCCCCCO1", "1-oxacyclotridecan-2-one"),
        ("OC(=O)c1cccc(c1)C(=O)CBr", "3-(bromoacetyl)benzoic acid"),
        ("OC(=O)c1cccc(c1)C(=O)C(Cl)(Cl)Cl", "3-(trichloroacetyl)benzoic acid"),
        ("OC(=O)c1cccc(c1)NC(=O)CBr", "3-(2-bromoacetamido)benzoic acid"),
        ("OC(=O)c1cccc(c1)C#CCl", "3-(chloroethynyl)benzoic acid"),
        ("OC(=O)c1cccc(c1)C#Cc1ccccn1", "3-[(pyridin-2-yl)ethynyl]benzoic acid"),
        ("OC(=O)c1cccc(c1)/C=C/Br", "3-[(1E)-2-bromoethen-1-yl]benzoic acid"),
        ("OC(=O)c1cccc(c1)C(Cl)=C(Cl)Cl", "3-(trichloroethenyl)benzoic acid"),
        ("OC(=O)c1cccc(c1)C=C=O", "3-(oxoethenyl)benzoic acid"),
        ("IC#CCl", "chloro(iodo)ethyne"),
        ("CC(=O)/N=C(\\C)CCC", "N-[(2E)-pentan-2-ylidene]acetamide"),
        ("NCc1ccc(Cl)cc1", "1-(4-chlorophenyl)methanamine"),
        ("NC(c1ccccc1)C1CC1", "1-cyclopropyl-1-phenylmethanamine"),
        ("N=C(C1CCCC1)c1ccccc1", "1-cyclopentyl-1-phenylmethanimine"),
        ("NS(=O)(=O)CC1CCCC1", "1-cyclopentylmethanesulfonamide"),
        ("NS(=O)(=O)C(Cl)(Cl)Cl", "1,1,1-trichloromethanesulfonamide"),
        ("O=S(=O)(NCCC(=O)O)CC1CCCC1", "3-(1-cyclopentylmethanesulfonamido)propanoic acid"),
        ("NCc1ccc(CN)cc1", "1,1′-(1,4-phenylene)dimethanamine"),
        ("OC(=O)c1cccc(c1)-c1c(Cl)c(Cl)nc(Cl)c1Cl", "3-(tetrachloropyridin-4-yl)benzoic acid"),
        ("Clc1nc(Cl)nc(Cl)n1", "2,4,6-trichloro-1,3,5-triazine"),
        ("CC1(C)OCCO1", "2,2-dimethyl-1,3-dioxolane"),
        ("OC(=O)c1cccc(c1)c1cnccn1", "3-pyrazinylbenzoic acid"),
        ("OC(=O)c1cccc(c1)OCC1CS1", "3-(thiiranylmethoxy)benzoic acid"),
        ("C1CCCCCCCCCCCN1CC", "1-ethyl-1-azacyclotridecane"),
        ("FC1=C(F)C(F)(F)C(F)(F)C1(F)F", "octafluorocyclopentene"),
        ("BrC1=C(Br)C1(Br)Br", "tetrabromocyclopropene"),
        ("CC(=O)c1cnccn1", "1-pyrazinylethan-1-one"),
        ("O=C(c1cnccn1)c1ccccc1", "phenyl(pyrazinyl)methanone"),
        ("OC(=O)c1cccc(c1)S(=O)(=O)c1cnccn1", "3-(pyrazinesulfonyl)benzoic acid"),
        ("CCCCCCCCC[C@@H]1CO1", "(R)-nonyloxirane"),
        ("C1OC1COc1ccccc1", "(phenoxymethyl)oxirane"),
    ]);
}

/// P-66.1.1.4.3: the group on the nitrogen stands among the other prefixes, in one alphabetical
/// order. P-65.2.1.5, P-67.1.4.4: the acyl groups of the halides of carbonic, sulfuric and
/// sulfurous acid.
#[test]
fn prefixes_of_amides_and_acid_halides() {
    named(&[
        ("OC(=O)c1cccc(c1)N(CC)C(=O)CBr", "3-(2-bromo-N-ethylacetamido)benzoic acid"),
        ("OC(=O)c1cccc(c1)N(C)C(=O)CC", "3-(N-methylpropanamido)benzoic acid"),
        ("OC(=O)c1cccc(c1)N(CC)C=O", "3-(N-ethylformamido)benzoic acid"),
        ("OC(=O)c1cccc(c1)N(CC)C(=O)c1ccccc1", "3-(N-ethylbenzamido)benzoic acid"),
        ("OC(=O)c1cccc(c1)N(CC)C(=O)c1ccc(Br)cc1", "3-(4-bromo-N-ethylbenzamido)benzoic acid"),
        ("OC(=O)c1cccc(c1)N(CC)C(=O)C1CCC1", "3-(N-ethylcyclobutanecarboxamido)benzoic acid"),
        ("OC(=O)c1cccc(c1)N(C)C(=O)C1CCCC(C)C1", "3-(N,3-dimethylcyclohexane-1-carboxamido)benzoic acid"),
        ("OC(=O)c1cccc(c1)N(CC)C(=O)c1ccncc1", "3-(N-ethylpyridine-4-carboxamido)benzoic acid"),
        ("OC(=O)c1cccc(c1)N(CC)S(=O)(=O)CC", "3-(N-ethylethanesulfonamido)benzoic acid"),
        ("OC(=O)c1cccc(c1)N(CC)S(=O)(=O)c1ccccc1", "3-(N-ethylbenzenesulfonamido)benzoic acid"),
        ("OC(=O)c1cccc(c1)N(C)S(=O)(=O)c1cccc(C)c1", "3-(N,3-dimethylbenzene-1-sulfonamido)benzoic acid"),
        ("OC(=O)c1cccc(c1)N(CC)S(=O)CC", "3-(N-ethylethanesulfinamido)benzoic acid"),
        ("OC(=O)c1cccc(c1)N(CC)C(=S)CC", "3-(N-ethylpropanethioamido)benzoic acid"),
        ("OC(=O)c1cccc(c1)N(O)C(=O)CC", "3-(N-hydroxypropanamido)benzoic acid"),
        ("OC(=O)c1cccc(c1)N(OCC)C(=O)CC", "3-(N-ethoxypropanamido)benzoic acid"),
        ("OC(=O)c1cccc(c1)N(CCCl)C(=O)CC", "3-[N-(2-chloroethyl)propanamido]benzoic acid"),
        ("OC(=O)c1cccc(c1)N(C(=O)CC)C(=O)CC", "3-(N-propanoylpropanamido)benzoic acid"),
        ("OC(=O)c1cccc(c1)N(C(=O)C)C(=O)CC", "3-(N-acetylpropanamido)benzoic acid"),
        ("OC(=O)c1cccc(c1)N(C(=O)C)C(=O)C1CCCCC1", "3-(N-acetylcyclohexanecarboxamido)benzoic acid"),
        ("OC(=O)c1cccc(c1)N(C)C(=O)C(C)(C)Cl", "3-(2-chloro-N,2-dimethylpropanamido)benzoic acid"),
        ("OC(=O)c1cccc(c1)N(CC)C(=O)[C@@H](C)Cl", "3-[(2R)-2-chloro-N-ethylpropanamido]benzoic acid"),
        ("OC(=O)c1cccc(c1)N(CC)C(=O)OCC", "3-[(ethoxycarbonyl)(ethyl)amino]benzoic acid"),
        ("OC(=O)c1cccc(c1)N(CC)C(=O)N", "3-[carbamoyl(ethyl)amino]benzoic acid"),
        ("OC(=O)c1cccc(c1)N(CC)C(=O)Cl", "3-[carbonochloridoyl(ethyl)amino]benzoic acid"),
        ("OC(=O)c1cccc(c1)NC(=O)F", "3-(carbonofluoridoylamino)benzoic acid"),
        ("OC(=O)c1cccc(c1)C(=O)Cl", "3-carbonochloridoylbenzoic acid"),
        ("OC(=O)c1cccc(c1)C(=O)C#N", "3-carbonocyanidoylbenzoic acid"),
        ("OC(=O)c1cccc(c1)C(=O)N=[N+]=[N-]", "3-carbonazidoylbenzoic acid"),
        ("OC(=O)c1cccc(c1)C(=S)Cl", "3-carbonochloridothioylbenzoic acid"),
        ("OC(=O)c1cccc(c1)OC(=O)Br", "3-(carbonobromidoyloxy)benzoic acid"),
        ("OC(=O)c1cc(C(=O)F)cc(C(=O)F)c1", "3,5-bis(carbonofluoridoyl)benzoic acid"),
        ("OC(=O)c1cccc(c1)S(=O)Cl", "3-(chlorosulfinyl)benzoic acid"),
        ("OC(=O)c1cccc(c1)S(=O)(=O)N=[N+]=[N-]", "3-(azidosulfonyl)benzoic acid"),
        ("OC(=O)c1cccc(c1)NS(=O)(=O)OCC", "3-[(ethoxysulfonyl)amino]benzoic acid"),
        ("OC(=O)c1cccc(c1)NS(=O)Cl", "3-[(chlorosulfinyl)amino]benzoic acid"),
        ("OC(=O)c1cccc(c1)S(=O)N1CCOCC1", "3-(morpholine-4-sulfinyl)benzoic acid"),
        ("CCN=S(=O)(c1ccc(Cl)cc1)c1cccc(c1)C(=O)O", "3-(4-chloro-N-ethylbenzene-1-sulfonimidoyl)benzoic acid"),
        ("CCN=S(=O)(C)c1cccc(c1)C(=O)O", "3-(N-ethylmethanesulfonimidoyl)benzoic acid"),
        ("CCN=S(c1ccc(C)cc1)c1cccc(c1)C(=O)O", "3-(N-ethyl-4-methylbenzene-1-sulfinimidoyl)benzoic acid"),
        ("FC(F)=C(Cl)Oc1cccc(c1)C(=O)O", "3-[(1-chloro-2,2-difluoroethen-1-yl)oxy]benzoic acid"),
        ("C(#CC)Oc1cccc(c1)C(=O)O", "3-[(prop-1-yn-1-yl)oxy]benzoic acid"),
        ("ClC(Cl)=C(Cl)Oc1cccc(c1)C(=O)O", "3-[(trichloroethenyl)oxy]benzoic acid"),
        ("OC(=O)c1cccc(c1)N(CC(=O)OC)C(C)=O", "3-[N-(2-methoxy-2-oxoethyl)acetamido]benzoic acid"),
        ("OC(=O)c1cccc(c1)N(CC)C(=O)NN", "3-[ethyl(hydrazinecarbonyl)amino]benzoic acid"),
        ("OC(=O)c1cccc(c1)C=C=C1CCCCC1", "3-(cyclohexylideneethenyl)benzoic acid"),
        ("OC(=O)c1cccc(c1)C(Br)=C=C(C)C", "3-(1-bromo-3-methylbuta-1,2-dien-1-yl)benzoic acid"),
        ("CC(=O)N=C1C(Cl)=C1Cl", "N-(dichlorocycloprop-2-en-1-ylidene)acetamide"),
        ("OC(=O)C(C)N(C)C(=O)C(CC)N(C)C(=O)C(Cl)CC", "2-[2-(2-chloro-N-methylbutanamido)-N-methylbutanamido]propanoic acid"),
        ("CCN=S(=O)(c1ccc(NC(C)=O)cc1)c1cccc(c1)C(=O)O", "3-(4-acetamido-N-ethylbenzene-1-sulfonimidoyl)benzoic acid"),
    ]);
}

/// The spellings with more numbers, or with the groups apart on the nitrogen, are still read.
#[test]
fn the_longer_spellings_are_still_read() {
    let mut wrong = Vec::new();
    for (typed, smiles) in [
        ("2-(iodomethyl)oxirane", "C1OC1CI"),
        ("2-ethylthiirane", "C1SC1CC"),
        ("2-bromopyrazine", "Brc1cnccn1"),
        ("pyrazine-2-carbonitrile", "N#Cc1cnccn1"),
        ("pyrazin-2-ol", "Oc1cnccn1"),
        ("benzene-1,2,3,4,5,6-hexathiol", "Sc1c(S)c(S)c(S)c(S)c1S"),
        ("cyclopropane-1,2,3-trione", "O=C1C(=O)C1=O"),
        ("4-bromo-1,2,3-trithietane", "BrC1SSS1"),
        ("oxacyclotridecan-2-one", "O=C1CCCCCCCCCCCO1"),
        ("3-(2-bromoacetyl)benzoic acid", "OC(=O)c1cccc(c1)C(=O)CBr"),
        ("3-[(E)-2-bromoethenyl]benzoic acid", "OC(=O)c1cccc(c1)/C=C/Br"),
        ("3-[2-(pyridin-2-yl)ethynyl]benzoic acid", "OC(=O)c1cccc(c1)C#Cc1ccccn1"),
        ("(4-chlorophenyl)methanamine", "NCc1ccc(Cl)cc1"),
        ("cyclopentylmethanesulfonamide", "NS(=O)(=O)CC1CCCC1"),
        ("trichloromethanesulfonamide", "NS(=O)(=O)C(Cl)(Cl)Cl"),
        ("(1,4-phenylene)dimethanamine", "NCc1ccc(CN)cc1"),
        ("octafluorocyclopent-1-ene", "FC1=C(F)C(F)(F)C(F)(F)C1(F)F"),
        ("3-[(2-bromoacetyl)(ethyl)amino]benzoic acid", "OC(=O)c1cccc(c1)N(CC)C(=O)CBr"),
        ("3-[(benzenesulfonyl)(ethyl)amino]benzoic acid", "OC(=O)c1cccc(c1)N(CC)S(=O)(=O)c1ccccc1"),
        ("3-(N-methyl-3-methylbenzene-1-sulfonamido)benzoic acid", "OC(=O)c1cccc(c1)N(C)S(=O)(=O)c1cccc(C)c1"),
        ("3-(dipropanoylamino)benzoic acid", "OC(=O)c1cccc(c1)N(C(=O)CC)C(=O)CC"),
        ("3-(chlorocarbonyl)benzoic acid", "OC(=O)c1cccc(c1)C(=O)Cl"),
        ("3-[(bromocarbonyl)oxy]benzoic acid", "OC(=O)c1cccc(c1)OC(=O)Br"),
    ] {
        if !name_to_drawing(typed).is_some_and(|d| same_structure(&d, &drawn(smiles))) {
            wrong.push(typed);
        }
    }
    assert!(wrong.is_empty(), "not read: {}", wrong.join("; "));
}

/// The words of these prefixes stand in every language's table: no name falls back to English.
#[test]
fn every_language_has_the_words_of_these_prefixes() {
    for code in ["ru", "de", "fr", "es", "pt-BR", "ja", "ko", "zh-CN"] {
        let g = crate::localname::grammar(code);
        for smiles in [
            "OC(=O)c1cccc(c1)N(CC)S(=O)(=O)CC",
            "OC(=O)c1cccc(c1)N(CC)S(=O)CC",
            "OC(=O)c1cccc(c1)NC(=O)C1CCCCC1",
            "OC(=O)c1cccc(c1)N(CC)C(=O)c1ccncc1",
            "OC(=O)c1cccc(c1)N(CC)C(=S)CC",
            "OC(=O)c1cccc(c1)C(=O)Cl",
            "OC(=O)c1cccc(c1)NC(=O)C#N",
            "OC(=O)c1cccc(c1)C(=S)Cl",
        ] {
            let d = drawn(smiles);
            let english = structure_names(&d).0;
            let local = crate::localname::names(g, || structure_names(&d)).0;
            assert!(english.is_some() && local.is_some() && local != english, "{code}: {local:?}");
        }
    }
}
