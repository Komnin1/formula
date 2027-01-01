//! Names of compounds with several acid groups, like or unlike, and of their esters, ions, amides and
//! halides, each from its structure and read back.

use crate::tests_acids::{both, read_as};

/// Esters of one diol with two unlike acids: the group of the diol, then the acids in alphabetical
/// order, with numbers where the two places differ (P-65.6.3.3.3).
#[test]
fn unlike_acids_on_one_diol() {
    both(&[
        ("CC(=O)OCCOCCOC(=O)CC", "oxydi(ethane-2,1-diyl) acetate propanoate"),
        ("CC(=O)Oc1ccc(cc1)-c1cccc(OC(=O)CC)c1", "[1,1′-biphenyl]-3,4′-diyl 4′-acetate 3-propanoate"),
        ("CC(=O)OCCOS(C)(=O)=O", "ethane-1,2-diyl acetate methanesulfonate"),
        ("CC(=O)OCCOC(=O)CC", "ethane-1,2-diyl acetate propanoate"),
        ("CC(=O)Oc1ccc(cc1)C(C)(C)c1ccc(OC(=O)CC)cc1", "propane-2,2-diyldi(4,1-phenylene) acetate propanoate"),
        ("CC(=S)OCCOC(=S)NC", "O,O′-(ethane-1,2-diyl) ethanethioate methylcarbamothioate"),
        ("CC(=O)SCCSC(=O)NC", "S,S′-(ethane-1,2-diyl) ethanethioate methylcarbamothioate"),
        ("CC(=S)SCCSC(=S)NC", "ethane-1,2-diyl ethane(dithioate) methylcarbamodithioate"),
        ("CC(=O)Oc1ccc(cc1)-c1ccc(OC(=O)CC)cc1", "[1,1′-biphenyl]-4,4′-diyl acetate propanoate"),
        ("CCC(=O)OCC(C)OC(C)=O", "propane-1,2-diyl 2-acetate 1-propanoate"),
    ]);
}

/// Of unlike esters the one of the senior acid names the compound: carbon, sulfur, then carbamic,
/// carbonic and the halogen acids of carbon (P-41, P-42, P-65.2.1.4).
#[test]
fn order_of_unlike_esters() {
    both(&[
        ("CC(C)(C)OC(=O)NCCOS(C)(=O)=O", "2-[(tert-butoxycarbonyl)amino]ethyl methanesulfonate"),
        ("CC(C)(C)OC(=O)NCCSC(C)=O", "S-{2-[(tert-butoxycarbonyl)amino]ethyl} ethanethioate"),
        ("CC(C)(C)OC(=O)NCCSC(C)=S", "2-[(tert-butoxycarbonyl)amino]ethyl ethane(dithioate)"),
        ("ClC(=O)OCCOS(C)(=O)=O", "2-(carbonochloridoyloxy)ethyl methanesulfonate"),
        ("ClC(=O)OCCSC(C)=O", "S-[2-(carbonochloridoyloxy)ethyl] ethanethioate"),
        ("CC(=S)OCCCP(=O)(OCC)OCC", "O-[3-(diethoxyphosphoryl)propyl] ethanethioate"),
        ("CC(=S)SCCCS(=O)(=O)OC", "3-(methoxysulfonyl)propyl ethane(dithioate)"),
        ("COC(=S)C(C)CC(=O)SC", "O-methyl 2-methyl-4-(methylsulfanyl)-4-oxobutanethioate"),
        ("CC(C)(C)OC(=O)NCCCCCCOS(C)(=O)=O", "6-[(tert-butoxycarbonyl)amino]hexyl methanesulfonate"),
        ("CC(C)(C)OC(=O)NCCC(=O)OOC(C)(C)C", "tert-butyl 3-[(tert-butoxycarbonyl)amino]propaneperoxoate"),
        ("CC(C)(C)OC(=O)N[C@@H](Cc1ccccc1)C(=O)SC(c1ccccc1)(c1ccccc1)c1ccccc1", "S-(triphenylmethyl) (2S)-2-[(tert-butoxycarbonyl)amino]-3-phenylpropanethioate"),
    ]);
}

/// Half esters of carbonic acid beside other acids and esters, their ions, and xanthates.
#[test]
fn half_esters_of_carbonic_acid() {
    both(&[
        ("OC(=O)OCCOC(C)=O", "2-(carboxyoxy)ethyl acetate"),
        ("[Na+].[O-]C(=O)OCCOC(C)=O", "sodium 2-(acetyloxy)ethyl carbonate"),
        ("[Na+].[O-]C(=O)OCCC(=O)O", "sodium 2-carboxyethyl carbonate"),
        ("[K+].COC(=O)CCOC(=S)[S-]", "potassium O-(3-methoxy-3-oxopropyl) carbonodithioate"),
        ("[K+].[K+].[S-]C(=S)OCCOC(=S)[S-]", "dipotassium O,O′-(ethane-1,2-diyl) bis(carbonodithioate)"),
        ("OC(=O)OCCOC(=O)O", "ethane-1,2-diyl bis(hydrogen carbonate)"),
        ("CCOOC(=O)OOCC", "diethyl carbonodiperoxoate"),
    ]);
}

/// Imines, amidines and amides with a group of silicon or boron on nitrogen.
#[test]
fn silyl_and_boranyl_groups_on_nitrogen() {
    both(&[
        ("CC(C)=N[Si](C)(C)C", "N-(trimethylsilyl)propan-2-imine"),
        ("CC(N)=N[Si](C)(C)C", "N′-(trimethylsilyl)ethanimidamide"),
        ("C[Si](C)(C)N=C(c1ccccc1)N([Si](C)(C)C)[Si](C)(C)C", "N,N,N′-tris(trimethylsilyl)benzenecarboximidamide"),
        ("CC(C)=N[Si](C)(C)N=C(C)C", "N,N′-(dimethylsilanediyl)di(propan-2-imine)"),
        ("OC(=O)CP(C)(C)=N[Si](C)(C)C", "[P,P-dimethyl-N-(trimethylsilyl)phosphinimidoyl]acetic acid"),
        ("CC(=O)NB(C)C", "N-(dimethylboranyl)acetamide"),
        ("CC(=O)N[Si](C)(C)C", "N-(trimethylsilyl)acetamide"),
    ]);
}

/// Nitramines as groups (P-67.1.4.3.2), two groups of oxygen or halogen on one nitrogen atom, and
/// the amides of carbonochloridic acid.
#[test]
fn nitramido_and_two_groups_on_nitrogen() {
    both(&[
        ("OC(=O)CCN[N+](=O)[O-]", "3-nitramidopropanoic acid"),
        ("OC(=O)c1ccc(cc1)N(C)[N+](=O)[O-]", "4-(methylnitramido)benzoic acid"),
        ("CC(=O)N(Cl)Cl", "N,N-dichloroacetamide"),
        ("CC(=O)N(OC)OC", "N,N-dimethoxyacetamide"),
        ("CN(OC)OC", "N,N-dimethoxymethanamine"),
        ("CC(=O)N(O)O", "N,N-dihydroxyacetamide"),
        ("ClN(Cl)S(=O)(=O)c1ccccc1", "N,N-dichlorobenzenesulfonamide"),
        ("CC(=O)NC(=O)Cl", "N-carbonochloridoylacetamide"),
        ("CS(=O)(=O)NC(=O)Cl", "N-carbonochloridoylmethanesulfonamide"),
        ("NC(=O)NC(=O)Cl", "N-carbamoylcarbonochloridic amide"),
    ]);
}

/// A bridge of one silicon atom on a ferrocene is the parent; like units on two ethyne arms.
#[test]
fn bridged_ferrocenes_and_ethyne_arms() {
    both(&[
        ("C[Si]1(C)[C-]2C=CC=C2.[Fe+2].[C-]21C=CC=C2", "(ferrocene-1,1′-diyl)di(methyl)silane"),
        ("OC(=O)c1ccc(cc1)C#Cc1ccc(cc1)C#Cc1ccc(cc1)C(=O)O", "4,4′-[1,4-phenylenedi(ethyne-2,1-diyl)]dibenzoic acid"),
        ("C[Si](C)(C)C#Cc1ccc(cc1)C#C[Si](C)(C)C", "[1,4-phenylenedi(ethyne-2,1-diyl)]bis(trimethylsilane)"),
        ("c1ccc(cc1)P(C#Cc1ccccc1C#CP(c1ccccc1)c1ccccc1)c1ccccc1", "[1,2-phenylenedi(ethyne-2,1-diyl)]bis(diphenylphosphane)"),
    ]);
}

/// Radicals of hydrazides, and of a chain with a free valence on every atom.
#[test]
fn radicals_of_hydrazides_and_chains() {
    both(&[
        ("CC(=O)N[NH]", "2-acetylhydrazin-1-yl"),
        ("[CH2][CH][CH][CH][CH][CH2]", "hexane-1,2,3,4,5,6-hexayl"),
    ]);
}

/// Nitrates of polyols, an astatide, and esters whose letters say which atom is where.
#[test]
fn nitrates_astatides_and_sulfur_oxygen_esters() {
    both(&[
        ("[O-][N+](=O)OCC(O[N+](=O)[O-])C(O[N+](=O)[O-])C(O[N+](=O)[O-])C(O[N+](=O)[O-])CO[N+](=O)[O-]", "hexane-1,2,3,4,5,6-hexayl hexanitrate"),
        ("[O-][N+](=O)OCC(O[N+](=O)[O-])C(O[N+](=O)[O-])CO[N+](=O)[O-]", "butane-1,2,3,4-tetrayl tetranitrate"),
        ("O=C([At])c1ccccc1", "benzoyl astatide"),
        ("CCSSC(=O)SSCC", "diethyl carbonobis(dithioperoxoate)"),
        ("CCOSC(=O)OSCC", "OS,SO-diethyl carbonobis(thioperoxoate)"),
        ("CSSC(C)=O", "methyl ethane(dithioperoxoate)"),
        ("COSC(C)=O", "SO-methyl ethane(thioperoxoate)"),
        ("CC(C)(C)OOC(C)=S", "tert-butyl ethaneperoxothioate"),
    ]);
}

/// A thio acid beside an acid that comes before it, and the ions of one or two thio acids.
#[test]
fn thio_acids_beside_another_acid() {
    both(&[
        ("OC(=O)Cc1ccc(C(=O)S)cc1", "[4-(sulfanylcarbonyl)phenyl]acetic acid"),
        ("OC(=O)c1ccc(CC(=O)S)cc1", "4-(2-oxo-2-sulfanylethyl)benzoic acid"),
        ("OC(=O)CC1CCN(C(=O)S)CC1", "[1-(sulfanylcarbonyl)piperidin-4-yl]acetic acid"),
        ("[S-]C(=O)c1ccc(C(=O)S)cc1", "4-(sulfanylcarbonyl)benzene-1-carbothioate"),
        ("[S-]C(=O)CCC(=O)S", "4-oxo-4-sulfanylbutanethioate"),
        ("[S-]C(=S)CCC(=S)S", "4-sulfanyl-4-sulfanylidenebutane(dithioate)"),
        ("[S-]C(=S)c1ccc(C(=O)S)cc1", "4-(sulfanylcarbonyl)benzene-1-carbodithioate"),
        ("[Na+].[S-]C(=O)c1ccc(C(=O)S)cc1", "sodium 4-(sulfanylcarbonyl)benzene-1-carbothioate"),
        ("[S-]C(=S)CCC(=S)[S-]", "butanebis(dithioate)"),
        ("[S-]C(=O)c1ccc(C(=O)[S-])cc1", "benzene-1,4-dicarbothioate"),
        ("[K+].[K+].[S-]C(=S)c1ccc(C(=S)[S-])cc1", "dipotassium benzene-1,4-dicarbodithioate"),
        ("[S-]C(=O)N(C)CCN(C)C(=O)[S-]", "(ethane-1,2-diyl)bis(methylcarbamothioate)"),
        ("[S-]C(=S)NCCNC(=S)[S-]", "(ethane-1,2-diyl)bis(carbamodithioate)"),
        ("[Zn+2].[S-]C(=S)NCCNC(=S)[S-]", "zinc (ethane-1,2-diyl)bis(carbamodithioate)"),
    ]);
}

/// The dithiocarbamate group beside a carboxylate or a sulfonate.
#[test]
fn dithiocarbamates_of_amino_acids() {
    both(&[
        ("[Na+].[Na+].[O-]C(=O)C1CCCN1C(=S)[S-]", "disodium 1-(carbodithioato)pyrrolidine-2-carboxylate"),
        ("[Na+].[Na+].[O-]C(=O)CN(C)C(=S)[S-]", "disodium [(carbodithioato)(methyl)amino]acetate"),
        ("[Na+].[Na+].[Na+].[O-]C(=O)CN(CC(=O)[O-])C(=S)[S-]", "trisodium 2,2′-[(carbodithioato)azanediyl]diacetate"),
        ("[O-]C(=O)c1ccc(NC(=S)[S-])cc1", "4-[(carbodithioato)amino]benzoate"),
        ("[Na+].[Na+].[O-]S(=O)(=O)CCN(C)C(=S)[S-]", "disodium 2-[(carbodithioato)(methyl)amino]ethane-1-sulfonate"),
    ]);
}

/// Two thio acids of which one or both stand on the nitrogen atom of a ring, their esters, salts
/// and halides.
#[test]
fn thio_acids_on_ring_nitrogen() {
    both(&[
        ("SC(=S)N1CCN(C(=S)S)CC1", "piperazine-1,4-dicarbodithioic acid"),
        ("OC(=S)N1CCN(C(=S)O)CC1", "piperazine-1,4-dicarbothioic O-acid"),
        ("SC(=O)N1CCC(C(=O)S)CC1", "piperidine-1,4-dicarbothioic S-acid"),
        ("CSC(=S)N1CCN(C(=S)SC)CC1", "dimethyl piperazine-1,4-dicarbodithioate"),
        ("CSC(=S)N1CCN(C(=S)SCC)CC1", "ethyl methyl piperazine-1,4-dicarbodithioate"),
        ("CCOC(=S)N1CCN(C(=S)OCC)CC1", "O,O-diethyl piperazine-1,4-dicarbothioate"),
        ("[Na+].[Na+].[S-]C(=S)N1CCN(C(=S)[S-])CC1", "disodium piperazine-1,4-dicarbodithioate"),
        ("ClC(=S)c1ccc(C(=S)Cl)cc1", "benzene-1,4-dicarbothioyl dichloride"),
        ("ClC(=S)N1CCN(C(=S)Cl)CC1", "piperazine-1,4-dicarbothioyl dichloride"),
        ("ClC(=S)CCC(=S)Cl", "butanebis(thioyl) dichloride"),
        ("SC(=S)N1CCCC2(C1)CCCN(C2)C(=S)S", "2,8-diazaspiro[5.5]undecane-2,8-dicarbodithioic acid"),
    ]);
}

/// Two xanthate groups on one diol, and a dithiocarbamate with a carboxy group on its nitrogen.
#[test]
fn xanthates_of_diols() {
    both(&[
        ("[K+].[K+].[S-]C(=S)OCCOC(=S)[S-]", "dipotassium O,O′-(ethane-1,2-diyl) bis(carbonodithioate)"),
        ("[Na+].[Na+].[S-]C(=S)SCCSC(=S)[S-]", "disodium ethane-1,2-diyl bis(carbonotrithioate)"),
        ("CSC(=S)OCCOC(=S)SC", "S,S′-dimethyl O,O′-(ethane-1,2-diyl) bis(carbonodithioate)"),
        ("O=C(O)N(Cc1ccccc1)C(=S)[S-]", "benzyl(carboxy)carbamodithioate"),
    ]);
}

/// Unlike acids, esters, amides, hydrazides and halides in one compound in the order of Tables 4.3
/// and 4.4: peroxy, thio O-, thio S-, dithio, imidic, hydrazonic; carbon before sulfur.
#[test]
fn order_of_the_suffixes() {
    both(&[
        ("OOC(=O)c1ccc(C(=O)S)cc1", "4-(sulfanylcarbonyl)benzene-1-carboperoxoic acid"),
        ("OOC(=O)CCC(=O)S", "4-oxo-4-sulfanylbutaneperoxoic acid"),
        ("OC(=S)c1ccc(C(=O)S)cc1", "4-(sulfanylcarbonyl)benzene-1-carbothioic O-acid"),
        ("SC(=S)c1ccc(C(=O)S)cc1", "4-(dithiocarboxy)benzene-1-carbothioic S-acid"),
        ("OOC(=O)c1ccc(C(=S)S)cc1", "4-(dithiocarboxy)benzene-1-carboperoxoic acid"),
        ("NN=C(O)c1ccc(C(=N)O)cc1", "4-[(Ξ)-C-hydroxycarbonohydrazonoyl]benzene-1-carboximidic acid"),
        ("OC(=N)CCC(=O)S", "4-hydroxy-4-iminobutanethioic S-acid"),
        ("COC(=S)c1ccc(C(=O)OOC)cc1", "methyl 4-(methoxycarbonothioyl)benzene-1-carboperoxoate"),
        ("COC(=S)CCCS(=O)(=O)OC", "O-methyl 4-(methoxysulfonyl)butanethioate"),
        ("COC(=NN)CCCC(=N)OC", "methyl (5Ξ)-5-hydrazinylidene-5-methoxypentanimidate"),
        ("COC(=NN)c1ccc(C(=O)OC)cc1", "methyl 4-[(Ξ)-C-methoxycarbonohydrazonoyl]benzoate"),
        ("NC(=S)c1ccc(C(N)=N)cc1", "4-carbamimidoylbenzene-1-carbothioamide"),
        ("NC(=S)CCC(N)=N", "4-amino-4-iminobutanethioamide"),
        ("NC(=[Se])c1ccc(C(N)=O)cc1", "4-carbamoselenoylbenzamide"),
        ("NC(=S)c1ccc(C(N)=NN)cc1", "4-[(Ξ)-carbamohydrazonoyl]benzene-1-carbothioamide"),
        ("NNC(=O)c1ccc(C(=N)NN)cc1", "4-(hydrazinecarboximidoyl)benzohydrazide"),
        ("NNC(=N)c1ccc(S(N)(=O)=O)cc1", "4-(hydrazinecarboximidoyl)benzene-1-sulfonamide"),
        ("ClC(=O)c1ccc(S(=O)(=O)Cl)cc1", "4-(chlorosulfonyl)benzoyl chloride"),
        ("ClC(=O)c1ccc(C(=S)Cl)cc1", "4-carbonochloridothioylbenzoyl chloride"),
        ("ClC(=O)CCCS(=O)Cl", "4-(chlorosulfinyl)butanoyl chloride"),
        ("ClS(=O)c1ccc(S(=O)(=O)Cl)cc1", "4-(chlorosulfinyl)benzene-1-sulfonyl chloride"),
        ("ClC(=S)CCC(=S)Cl", "butanebis(thioyl) dichloride"),
        ("ClC(=S)N1CCN(C(=S)Cl)CC1", "piperazine-1,4-dicarbothioyl dichloride"),
        ("[N-]=[N+]=NC(=O)c1ccc(S(=O)(=O)N=[N+]=[N-])cc1", "4-(azidosulfonyl)benzoyl azide"),
        ("O=C(N=[N+]=[N-])c1ccc(S(=O)(=O)Cl)cc1", "4-(chlorosulfonyl)benzoyl azide"),
        ("O=C(N=C=O)CCS(=O)(=O)N=C=O", "3-(isocyanatosulfonyl)propanoyl isocyanate"),
        ("O=S(=O)(C#N)c1ccc(C(=O)C#N)cc1", "4-(cyanosulfonyl)benzoyl cyanide"),
        ("[O-]S(=O)(=O)CCS(=O)[O-]", "2-sulfinatoethane-1-sulfonate"),
        ("[S-]C(=S)c1ccc(C(=O)[S-])cc1", "4-(carbodithioato)benzene-1-carbothioate"),
        ("[S-]C(=S)Cc1ccc(C(=S)[S-])cc1", "4-(2-sulfanylidene-2-sulfidoethyl)benzene-1-carbodithioate"),
        ("[Na+].[Na+].[O-]S(=O)(=O)CCS(=O)[O-]", "disodium 2-sulfinatoethane-1-sulfonate"),
    ]);
}

/// One compound has one name, whichever atom its drawing begins with and however the double bonds
/// of its rings are drawn.
#[test]
fn one_name_from_every_drawing() {
    for (a, b, want) in [
        ("CC(=S)OCCOC(=S)NC", "CNC(=S)OCCOC(C)=S", "O,O′-(ethane-1,2-diyl) ethanethioate methylcarbamothioate"),
        ("CCOSC(=O)OSCC", "CCSOC(=O)SOCC", "OS,SO-diethyl carbonobis(thioperoxoate)"),
        ("NC(=S)NN=C(c1ccccn1)c1ccccn1", "NC(=S)NN=C(C1=NC=CC=C1)C1=CC=CC=N1", "2-[di(pyridin-2-yl)methylidene]hydrazine-1-carbothioamide"),
        ("CC(O)(c1ccccn1)c1ccccn1", "CC(O)(C1=NC=CC=C1)C1=CC=CC=N1", "1,1-di(pyridin-2-yl)ethan-1-ol"),
        ("COC(=O)CCCS(=O)(=O)OC", "O(C)S(=O)(=O)CCCC(OC)=O", "methyl 4-(methoxysulfonyl)butanoate"),
        // The two ways to draw the double bonds of a ring.
        ("CC(=O)OC1=NC=C(C=C1)OC(C)=O", "O=C(OC=1C=CC(=CN=1)OC(=O)C)C", "pyridine-2,5-diyl diacetate"),
        ("OC1=NC=C(C=C1)N(C(S)=S)C", "OC=1N=CC(=CC=1)N(C(S)=S)C", "(6-hydroxypyridin-3-yl)(methyl)carbamodithioic acid"),
        ("CSC(=S)C1=CC(O)=NC=C1", "CSC(=S)C=1C=CN=C(O)C=1", "methyl 2-hydroxypyridine-4-carbodithioate"),
        ("COC(=S)C1=CC=CN=C1O", "COC(=S)C=1C=CC=NC=1O", "O-methyl 2-hydroxypyridine-3-carbothioate"),
    ] {
        for smi in [a, b] {
            let d = crate::formats::parse_smiles(smi).unwrap();
            assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
        }
    }
}

/// Names of these compounds as Formula and others wrote them before, and ions that have all their
/// charges.
#[test]
fn such_names_are_read() {
    read_as(&[
        ("disodium 4-(dithiocarboxy)piperazine-1-carbodithioate", "[Na+].[Na+].[S-]C(=S)N1CCN(C(=S)[S-])CC1"),
        ("disodium [(dithiocarboxy)(methyl)amino]acetate", "[Na+].[Na+].[O-]C(=O)CN(C)C(=S)[S-]"),
        ("disodium 4-oxo-4-sulfanylbutanoate", "[Na+].[Na+].[O-]C(=O)CCC(=O)[S-]"),
        ("disodium 4-(sulfanylcarbonyl)benzoate", "[Na+].[Na+].[O-]C(=O)c1ccc(C(=O)[S-])cc1"),
        ("disodium 4-sulfobenzoate", "[Na+].[Na+].[O-]C(=O)c1ccc(S(=O)(=O)[O-])cc1"),
        ("sodium 4-(sulfanylcarbonyl)benzene-1-carbothioate", "[Na+].[S-]C(=O)c1ccc(C(=O)S)cc1"),
        ("benzene-1,3,5-tricarbothioate", "[S-]C(=O)c1cc(C(=O)[S-])cc(C(=O)[S-])c1"),
        ("tripotassium O,O′,O″-(propane-1,2,3-triyl) tris(carbonodithioate)", "[K+].[K+].[K+].[S-]C(=S)OCC(OC(=S)[S-])COC(=S)[S-]"),
        ("N,N′-(ethane-1,2-diyl)bis(carbamodithioate)", "[S-]C(=S)NCCNC(=S)[S-]"),
        ("ethane-1,2-diyl bis(carbamodithioate)", "NC(=S)SCCSC(N)=S"),
        ("4-(dithiocarboxy)benzenecarboperoxoic acid", "OOC(=O)c1ccc(C(=S)S)cc1"),
        ("1H-pyrrol-1-yl[N-phenyl-1H-pyrrole-1-carboxamido]acetic acid", "OC(=O)C(n1cccc1)N(c1ccccc1)C(=O)n1cccc1"),
        ("benzyl(carboxy)carbamate", "OC(=O)NC(=O)OCc1ccccc1"),
        ("1,2-dipalmitoyl-sn-glycerol", "CCCCCCCCCCCCCCCC(=O)OC[C@H](CO)OC(=O)CCCCCCCCCCCCCCC"),
        ("glycerol 1,3-dipalmitate 2-oleate", "CCCCCCCCCCCCCCCC(=O)OCC(COC(=O)CCCCCCCCCCCCCCC)OC(=O)CCCCCCC/C=C\\CCCCCCCC"),
        ("ethylene glycol monomethyl ether acrylate", "COCCOC(=O)C=C"),
        ("ethylmethyl carbonate", "CCOC(=O)OC"),
        ("acetic acid, 1,2-ethanediyl ester", "CC(=O)OCCOC(C)=O"),
        ("zirconium(IV) propan-1-olate", "[Zr+4].CCC[O-].CCC[O-].CCC[O-].CCC[O-]"),
        ("disodium 4-carboxylatopiperidine-1-carbodithioate", "[Na+].[Na+].[S-]C(=S)N1CCC(C(=O)[O-])CC1"),
        ("disodium 4-carboxylatothiobenzoate", "[Na+].[Na+].[O-]C(=O)c1ccc(C(=O)[S-])cc1"),
        ("3-carboxylatopropanethioate", "[O-]C(=O)CCC(=O)[S-]"),
    ]);
    // The letters are those of the whole ion.
    for (name, want) in [
        ("disodium (2S)-2-carboxylatopyrrolidine-1-carbodithioate", "disodium (2S)-1-(carbodithioato)pyrrolidine-2-carboxylate"),
        ("(2Z)-3-carboxylato-3-methoxyprop-2-enethioate", "(2Z)-2-methoxy-4-oxo-4-sulfidobut-2-enoate"),
    ] {
        let d = crate::names::typed_name(name).unwrap();
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(want), "{name}");
    }
}

/// Two groups with one nitrogen atom each need no prime beside their numbers; a name that has one
/// is read all the same. Two hydrazides of one chain count their marks from group to group.
#[test]
fn needless_and_needed_primes() {
    read_as(&[
        ("N¹,N′³-dimethylcyclopentane-1,3-dicarboximidic acid", "CN=C(O)C1CCC(C1)C(O)=NC"),
        ("N1,N'3-dimethylcyclopentane-1,3-dicarboximidic acid", "CN=C(O)C1CCC(C1)C(O)=NC"),
        ("N¹,N³-dimethylcyclopentane-1,3-dicarboximidic acid", "CN=C(O)C1CCC(C1)C(O)=NC"),
        ("N¹,N′⁴-dimethylbutane-1,4-diamine", "CNCCCCNC"),
    ]);
    both(&[
        ("CNC(=N)C1CCC(C1)C(N)=NC", "N¹,N′³-dimethylcyclopentane-1,3-dicarboximidamide"),
        ("CCCN(CCC)NC(=NN)C1(CCCC1)C(NN(C)C)=NN", "N′¹,N′¹-dimethyl-N′′′′¹,N′′′′¹-dipropylcyclopentane-1,1-dicarbohydrazonohydrazide"),
    ]);
}

/// An ester group with a hydrogen ion on its oxygen atom keeps the charge in its name.
#[test]
fn a_protonated_ester_group() {
    both(&[
        ("C[OH+]C(=O)c1ccc(S(=O)(=O)[O-])cc1", "4-(methyloxidaniumylcarbonyl)benzene-1-sulfonate"),
        ("CC(C)(C)[OH+]C(=O)N1CCN(CC1)C(=O)[O-]", "4-(tert-butyloxidaniumylcarbonyl)piperazine-1-carboxylate"),
    ]);
}

/// Two like acid groups end the name together where one parent or one name of a multiplied unit
/// has both; otherwise one of them ends it and the other is a group.
#[test]
fn two_like_halides() {
    both(&[
        ("ClC(=O)CCOCCC(=O)Cl", "3,3′-oxydipropanoyl dichloride"),
        ("ClC(=O)c1ccc(cc1)OCCOc1ccc(cc1)C(=O)Cl", "4,4′-[ethane-1,2-diylbis(oxy)]dibenzoyl dichloride"),
        ("[N-]=[N+]=NC(=O)c1ccc(cc1)Oc1ccc(cc1)C(=O)N=[N+]=[N-]", "4,4′-oxydibenzoyl diazide"),
        ("ClC(=O)Cc1ccc(cc1)CC(=O)Cl", "2,2′-(1,4-phenylene)diacetyl dichloride"),
        ("ClC(=O)CCN(CCC(=O)Cl)CCC(=O)Cl", "3,3′,3″-nitrilotripropanoyl trichloride"),
        ("ClS(=O)(=O)c1ccc(cc1)Oc1ccc(cc1)S(=O)(=O)Cl", "4,4′-oxydi(benzene-1-sulfonyl) dichloride"),
        ("ClC(=S)CCC(=S)Cl", "butanebis(thioyl) dichloride"),
        ("ClC(=S)c1ccc(cc1)C(=S)Cl", "benzene-1,4-dicarbothioyl dichloride"),
        ("ClC(=O)Cc1ccc(cc1)C(=O)Cl", "4-(2-chloro-2-oxoethyl)benzoyl chloride"),
        ("ClS(=O)(=O)C(=O)CCCC(=O)Cl", "5-(chlorosulfonyl)-5-oxopentanoyl chloride"),
        ("ClC(=O)N(C)CCN(C)C(=O)Cl", "N,N′-(ethane-1,2-diyl)bis(N-methylcarbonochloridic amide)"),
        ("ClC(=O)N(C)CCN(CC)C(=O)Cl", "N-{2-[carbonochloridoyl(ethyl)amino]ethyl}-N-methylcarbonochloridic amide"),
        ("ClC(=S)NCCNC(=S)Cl", "N,N′-(ethane-1,2-diyl)bis(carbonochloridothioic amide)"),
    ]);
}

/// Halides of two kinds are two words where either may be on either acid group; otherwise the senior
/// one ends the name. A name with two words and unlike places asks for the numbers, and is read with
/// them.
#[test]
fn unlike_halides() {
    both(&[
        ("ClC(=O)CCCCC(=O)N=[N+]=[N-]", "hexanedioyl azide chloride"),
        ("ClC(=O)CCOCCC(=O)Br", "3,3′-oxydipropanoyl bromide chloride"),
        ("[N-]=[N+]=NC(=O)c1ccc(nc1)C(=O)Cl", "5-carbonazidoylpyridine-2-carbonyl chloride"),
        ("ClC(=O)c1ccc(nc1)C(=O)N=[N+]=[N-]", "6-carbonazidoylpyridine-3-carbonyl chloride"),
        ("FC(=O)CC(C)C(=O)Cl", "4-chloro-3-methyl-4-oxobutanoyl fluoride"),
        ("ClC(=O)CC(C)C(=O)F", "4-chloro-2-methyl-4-oxobutanoyl fluoride"),
        ("ClC(=O)Cc1ccc(cc1)C(=O)N=[N+]=[N-]", "(4-carbonazidoylphenyl)acetyl chloride"),
        ("ClC(=O)CC(CC(=O)Cl)CCCC(=O)Br", "3-(4-bromo-4-oxobutyl)pentanedioyl dichloride"),
    ]);
    read_as(&[
        ("2-methylbutanedioyl 1-bromide 4-chloride", "BrC(=O)C(C)CC(=O)Cl"),
        ("2-methylbutanedioyl 4-bromide 1-chloride", "ClC(=O)C(C)CC(=O)Br"),
        ("benzene-1,2,4-tricarbonyl 1,2-dichloride 4-fluoride", "ClC(=O)c1ccc(C(=O)F)cc1C(=O)Cl"),
    ]);
    for name in ["2-methylbutanedioyl bromide chloride", "4-methylbenzene-1,2-dicarbonyl chloride cyanide"] {
        assert!(matches!(crate::names::typed_name(name), Err(true)), "{name}");
    }
}

/// The same for the esters of thio, peroxy, imidic and sulfonic acids.
#[test]
fn two_like_esters_of_other_acids() {
    both(&[
        ("COC(=S)CCOCCC(=S)OC", "O,O′-dimethyl 3,3′-oxydi(propanethioate)"),
        ("CSC(=O)c1ccc(cc1)Oc1ccc(cc1)C(=O)SC", "S,S′-dimethyl 4,4′-oxydi(benzene-1-carbothioate)"),
        ("CSC(=S)CCOCCC(=S)SC", "dimethyl 3,3′-oxydi[propane(dithioate)]"),
        ("COC(=N)CCOCCC(=N)OC", "dimethyl 3,3′-oxydipropanimidate"),
        ("COS(=O)(=O)c1ccc(cc1)Oc1ccc(cc1)S(=O)(=O)OC", "dimethyl 4,4′-oxydi(benzene-1-sulfonate)"),
        ("COC(=S)c1ccc(cc1)CC(=S)OC", "O-methyl 4-(2-methoxy-2-sulfanylideneethyl)benzene-1-carbothioate"),
        ("COOC(=O)c1ccc(cc1)CC(=O)OOC", "methyl 4-[2-(methylperoxy)-2-oxoethyl]benzene-1-carboperoxoate"),
        ("OC(=O)c1ccc(cc1)OCCOc1ccc(cc1)C(=O)O", "4,4′-[ethane-1,2-diylbis(oxy)]dibenzoic acid"),
        ("SC(=O)CCOCCC(=O)S", "3,3′-oxydi(propanethioic S-acid)"),
        ("SC(=S)CCOCCC(=S)S", "3,3′-oxydi[propane(dithioic acid)]"),
        ("CCSC(=O)c1ccc(cc1)Oc1ccc(cc1)C(=O)SC", "S-ethyl S′-methyl 4,4′-oxydi(benzene-1-carbothioate)"),
        ("COC(=S)CCOCC(C)OCCC(=S)OCC", "O′-ethyl O-methyl 3,3′-[propane-1,2-diylbis(oxy)]di(propanethioate)"),
        ("CSC(=O)c1cc(C(=O)SC)cc(Oc2cc(C(=O)SC)cc(C(=O)SC)c2)c1", "S,S,S′,S′-tetramethyl 5,5′-oxydi(benzene-1,3-dicarbothioate)"),
        ("ClC(=[Se])CCC(=[Se])Cl", "butanebis(selenoyl) dichloride"),
    ]);
    read_as(&[
        ("1-ethyl 1′-methyl 4,4′-[ethane-1,2-diylbis(oxy)]dibenzoate", "CCOC(=O)c1ccc(cc1)OCCOc1ccc(cc1)C(=O)OC"),
        ("O,O-dimethyl 3,3′-oxydi(propanethioate)", "COC(=S)CCOCCC(=S)OC"),
    ]);
}

/// Nitrates and nitrites of two unlike alcohols: the senior alcohol's names the compound.
#[test]
fn nitrates_of_unlike_alcohols() {
    both(&[
        ("O=[N+]([O-])OCc1ccc(cc1)O[N+](=O)[O-]", "4-[(nitrooxy)methyl]phenyl nitrate"),
        ("O=[N+]([O-])OCCC1CCCCC1O[N+](=O)[O-]", "2-[2-(nitrooxy)ethyl]cyclohexyl nitrate"),
        ("O=NOCC1CCCCC1ON=O", "2-[(nitrosooxy)methyl]cyclohexyl nitrite"),
        ("O=[N+]([O-])OCCCO[N+](=O)[O-]", "propane-1,3-diyl dinitrate"),
    ]);
}

/// Ions of thio acids of carbon: two on unlike nitrogen atoms, those of half esters, and those
/// beside a nitro group, whose charges are its own.
#[test]
fn ions_of_thio_acids_of_carbon() {
    both(&[
        ("[S-]C(=S)N(C)CCN(CC)C(=S)[S-]", "{2-[(carbodithioato)(ethyl)amino]ethyl}(methyl)carbamodithioate"),
        ("[S-]C(=S)NCc1ccc(cc1)NC(=S)[S-]", "(4-{[(carbodithioato)amino]methyl}phenyl)carbamodithioate"),
        ("[S-]C(=S)N(C)CC[N+](=O)[O-]", "methyl(2-nitroethyl)carbamodithioate"),
        ("[S-]C(=S)OCC", "O-ethyl carbonodithioate"),
        ("[S-]C(=S)SCCC", "propyl carbonotrithioate"),
        ("[S-]C(=S)OCC[N+](=O)[O-]", "O-(2-nitroethyl) carbonodithioate"),
        ("[O-]C(=O)SCC", "S-ethyl carbonothioate"),
    ]);
}

/// An acyl group on the sulfur atom of a sulfone or a sulfoxide is a ketone, and no part of an acid
/// beside a thio ester. An alkyne beside an ester is no cyanide.
#[test]
fn acyl_sulfones_and_alkynoates() {
    both(&[
        ("CCC(=O)S(C)(=O)=O", "1-(methanesulfonyl)propan-1-one"),
        ("CCC(=O)S(=O)c1ccccc1", "1-(benzenesulfinyl)propan-1-one"),
        ("CSC(=S)CCCC(=O)S(C)(=O)=O", "methyl 5-(methanesulfonyl)-5-oxopentane(dithioate)"),
        ("COC(=O)OCCC#CC(=O)OC", "methyl 5-[(methoxycarbonyl)oxy]pent-2-ynoate"),
        ("COC(=O)NCC#CC(=O)OC", "methyl 4-[(methoxycarbonyl)amino]but-2-ynoate"),
    ]);
}

/// A number before a group that has no use for it is the group's place on the acid, and the name is
/// that of the ion; a group with a number of its own, or none, may be that of an ester whose name
/// lost its space.
#[test]
fn numbered_groups_on_an_acid() {
    read_as(&[
        ("3-phenyl-2-sulfanylpropanoate", "[O-]C(=O)C(S)Cc1ccccc1"),
        ("6-amino-4-phenyl-6-sulfanylidenehexanoate", "[O-]C(=O)CCC(c1ccccc1)CC(N)=S"),
        ("phenyl-4-nitrobenzoate", "O=C(Oc1ccccc1)c1ccc([N+](=O)[O-])cc1"),
        ("2-naphthyl-4-nitrobenzoate", "O=C(Oc1ccc2ccccc2c1)c1ccc([N+](=O)[O-])cc1"),
    ]);
}

/// Salts of aluminates, unlike esters and ions of two acids in the other languages; a Russian ion
/// of two carbamic acids has letters, for without them its name is that of the ester of the diol.
#[test]
fn such_compounds_in_other_languages() {
    for (code, smi, want) in [
        ("ru", "[Na+].Cl[Al-](Cl)(Cl)Cl", "тетрахлоридоалюминат натрия"),
        ("de", "[Na+].Cl[Al-](Cl)(Cl)Cl", "Natriumtetrachloridoaluminat"),
        ("fr", "[Na+].Cl[Al-](Cl)(Cl)Cl", "tétrachloridoaluminate de sodium"),
        ("es", "[Na+].Cl[Al-](Cl)(Cl)Cl", "tetracloridoaluminato de sodio"),
        ("pt-BR", "[Na+].Cl[Al-](Cl)(Cl)Cl", "tetracloridoaluminato de sódio"),
        ("ja", "[Na+].Cl[Al-](Cl)(Cl)Cl", "テトラクロリドアルミン酸ナトリウム"),
        ("ko", "[Na+].Cl[Al-](Cl)(Cl)Cl", "테트라클로리도알루민산 소듐"),
        ("zh-CN", "[Na+].Cl[Al-](Cl)(Cl)Cl", "四氯合铝酸钠"),
        ("ru", "CC(=O)OCC(C)OC(=O)CC", "[1-(ацетилокси)пропан-2-ил]пропаноат"),
        ("de", "CC(=O)OCC(C)OC(=O)CC", "(Propan-1,2-diyl)-(1-acetat)-2-propanoat"),
        ("ru", "[Na+].[Na+].[S-]C(=O)c1ccc(C(=O)[O-])cc1", "4-(карботиоато)бензоат натрия"),
        ("ru", "[S-]C(=S)NCCNC(=S)[S-]", "N,N′-(этан-1,2-диил)бис(карбамодитиоат)"),
        ("ru", "[O-]S(=O)(=O)CCS(=O)[O-]", "2-сульфинатоэтан-1-сульфонат"),
        ("ru", "OC(=S)c1ccccc1", "бензолкарботиовая O-кислота"),
        ("ru", "CC(=N)S", "этанимидотиовая кислота"),
        ("ru", "NC(=[Se])c1ccc(C(N)=N)cc1", "4-карбамимидоилбензол-1-карбоселеноамид"),
        ("ru", "NN=C(N)c1ccc(C(=O)O)cc1", "4-[(Ξ)-карбамогидразоноил]бензойная кислота"),
        ("ru", "O=NOCCCON=O", "1,3-бис(нитрозоокси)пропан"),
        ("de", "O=NOCCCON=O", "1,3-Bis(nitrosooxy)propan"),
        ("ru", "NC(=S)SCCSC(N)=S", "(этан-1,2-диил)бис(карбамодитиоат)"),
        ("de", "O=NOCC", "Ethylnitrit"),
        ("fr", "O=NOCC", "nitrite d’éthyle"),
        ("es", "O=NOCC", "nitrito de etilo"),
        ("pt-BR", "O=NOCC", "nitrito de etila"),
        ("ja", "O=NOCC", "亜硝酸エチル"),
        ("ko", "O=NOCC", "아질산 에틸"),
        ("zh-CN", "O=NOCC", "亚硝酸乙酯"),
        ("ja", "O=[N+]([O-])OCC", "硝酸エチル"),
        ("ko", "O=[N+]([O-])OCC", "질산 에틸"),
        ("zh-CN", "O=[N+]([O-])OCC", "硝酸乙酯"),
        ("ru", "ClC(=O)c1ccc(S(=O)(=O)Cl)cc1", "4-(хлорсульфонил)бензоилхлорид"),
        ("de", "ClC(=O)c1ccc(S(=O)(=O)Cl)cc1", "4-(Chlorsulfonyl)benzoylchlorid"),
    ] {
        let d = crate::formats::parse_smiles(smi).unwrap();
        let g = crate::localname::grammar(code);
        assert_eq!(crate::localname::names(g, || crate::names::structure_names(&d)).0.as_deref(), Some(want), "{code} {smi}");
    }
}

/// The configurations of two and more C=N bonds in the endings of one ring, by the numbers of the
/// ring atoms they are on, and in the units of a multiplied name.
#[test]
fn configurations_of_endings_on_a_ring() {
    both(&[
        ("N/C(=N\\O)c1ccc(cc1)/C(N)=N/O", "(1Z,4Z)-N′¹,N′⁴-dihydroxybenzene-1,4-dicarboximidamide"),
        ("N/C(=N/O)c1ccc(cc1)/C(N)=N\\O", "(1E,4E)-N′¹,N′⁴-dihydroxybenzene-1,4-dicarboximidamide"),
        ("N/C(=N\\O)c1ccc(cc1)/C(N)=N\\O", "(1Z,4E)-N′¹,N′⁴-dihydroxybenzene-1,4-dicarboximidamide"),
        ("NC(=NO)c1ccc(cc1)C(N)=NO", "N′¹,N′⁴-dihydroxybenzene-1,4-dicarboximidamide"),
        ("NN=C(N)c1cccc(n1)C(N)=NN", "(2Ξ,6Ξ)-pyridine-2,6-dicarbohydrazonamide"),
        ("NN=C(O)c1ccc(cc1)C(O)=NN", "(1Ξ,4Ξ)-benzene-1,4-dicarbohydrazonic acid"),
        ("Cl/C(=N\\O)c1ccc(cc1)/C(Cl)=N/O", "(1Z,4Z)-N¹,N⁴-dihydroxybenzene-1,4-dicarboximidoyl dichloride"),
        ("CN=C(Br)c1cccc(c1)C(Br)=NC", "(1Ξ,3Ξ)-N¹,N³-dimethylbenzene-1,3-dicarboximidoyl dibromide"),
        ("CO/C(=N\\OC)c1ccc(cc1)/C(OC)=N/OC", "dimethyl (1Z,4Z)-N¹,N⁴-dimethoxybenzene-1,4-dicarboximidate"),
        ("CSC(=NN)c1ccc(cc1)C(SC)=NN", "dimethyl (1Ξ,4Ξ)-benzene-1,4-dicarbohydrazonothioate"),
        ("NN=C(O)c1ccc(cc1)Oc1ccc(cc1)C(O)=NN", "4,4′-oxydi[(Ξ)-benzene-1-carbohydrazonic acid]"),
        ("O/N=C(\\Cl)c1ccc(cc1)Oc1ccc(cc1)C(/Cl)=N/O", "4,4′-oxybis[(Z)-N-hydroxybenzene-1-carboximidoyl] dichloride"),
        ("NN=C(Cl)c1ccc(cc1)Oc1ccc(cc1)C(Cl)=NN", "4,4′-oxydi[(Ξ)-benzene-1-carbohydrazonoyl] dichloride"),
        ("COC(=NOC)c1ccc(cc1)Oc1ccc(cc1)C(OC)=NOC", "dimethyl 4,4′-oxybis(N-methoxybenzene-1-carboximidate)"),
        ("COC(=NOC)c1ccc(C(O)=NN)cc1", "(Ξ)-4-(C,N-dimethoxycarbonimidoyl)benzene-1-carbohydrazonic acid"),
    ]);
    // The drawing that the descriptors ask for.
    let of = |name: &str| crate::names::structure_names(&crate::names::name_to_structure(name).unwrap()).0;
    for name in [
        "(1E,4E)-N′¹,N′⁴-dihydroxybenzene-1,4-dicarboximidamide",
        // A double bond that is said to be open takes no letter of another.
        "methyl (E)-4-[(2Ξ)-2-chloro-2-(hydroxyimino)ethyl]-N-methoxybenzene-1-carboximidate",
        "methyl (Z)-N-methoxy-4-[(1Ξ)-prop-1-en-1-yl]benzene-1-carboximidate",
        "methyl (1E)-N-methoxy-2-{4-[(Ξ)-C-(methylsulfanyl)carbonohydrazonoyl]phenyl}ethanimidate",
        "methyl (1E)-N-methoxy-2-{4-[(Z)-C-(methylsulfanyl)carbonohydrazonoyl]phenyl}ethanimidate",
        "(1Z,4E)-N¹,N⁴-dihydroxybenzene-1,4-dicarboximidoyl dichloride",
        "(2Z,6E)-pyridine-2,6-dicarbohydrazonamide",
    ] {
        let back = of(name);
        assert_eq!(back.as_deref(), Some(name));
    }
}

/// Thiolates on silicon, and two of them on one atom.
#[test]
fn thiolates_on_silicon() {
    both(&[
        ("[Na+].C[Si](C)(C)[S-]", "sodium trimethylsilanethiolate"),
        ("[Na+].[S-][Si](C)(C)CS", "sodium dimethyl(sulfanylmethyl)silanethiolate"),
        ("[S-][Si](C)(C)CS", "dimethyl(sulfanylmethyl)silanethiolate"),
        ("[Mg+2].C[Si](C)(C)[S-].C[Si](C)(C)[S-]", "magnesium bis(trimethylsilanethiolate)"),
        ("[Na+].[Na+].[S-][Si](C)(C)[S-]", "disodium dimethylsilanebis(thiolate)"),
        ("[Na+].[Na+].[S-]C[S-]", "disodium methanebis(thiolate)"),
    ]);
    read_as(&[("disodium methanedithiolate", "[Na+].[Na+].[S-]C[S-]"), ("lithium tert-butyl(dimethyl)silanethiolate", "[Li+].CC(C)(C)[Si](C)(C)[S-]")]);
}

/// Numbers far too large are refused at once: a ring of four billion atoms filled the memory of the
/// computer, and a number beyond the chain or a hydrogen count without end was an error in the app.
#[test]
fn numbers_without_sense() {
    for name in ["spiro[3.4294967296]heptane", "tricyclo[4294967296.3.1.1³,⁷]decane", "1,4-dioxaspiro[4.99999999999]decane", "dispiro[4.4294967296.4⁸.2⁵]tetradecane", "2-imido-31-thiodicarbonic diamide"] {
        assert!(crate::names::typed_name(name).is_err(), "{name}");
    }
    for code in ["[NH18446744073709551616]", "C[CH999999]C", "[NH4294967295+]"] {
        assert!(crate::formats::parse_smiles(code).is_err(), "{code}");
    }
    // (The largest rings that have a name are read as before.)
    read_as(&[("bicyclo[20.20.1]tritetracontane", "C1CCCCCCCCCCCCCCCCCCCC2CCCCCCCCCCCCCCCCCCCCC1C2")]);
}

/// Where only one atom of a chain has room for a group, its number may be left out: the hydrogen
/// atom of an aldehyde group is no such place, and "oxo" needs two hydrogen atoms.
#[test]
fn one_place_on_a_dialdehyde() {
    both(&[("O=CC(=O)C=O", "oxopropanedial"), ("O=CC(O)C=O", "hydroxypropanedial")]);
    read_as(&[("oxobutanedial", "O=CC(=O)CC=O"), ("dioxobutanedioic acid", "OC(=O)C(=O)C(=O)C(=O)O"), ("dichloropropanedial", "O=CC(Cl)(Cl)C=O"), ("ethyl oxo(quinolin-3-yl)acetate", "CCOC(=O)C(=O)c1cnc2ccccc2c1")]);
    for name in ["oxopentanedial", "hydroxypentanedial", "dichlorobutanedial"] {
        assert!(crate::names::name_to_structure(name).is_none(), "{name}");
    }
}

/// A radical whose name leaves open where its free electron is: no atom is guessed, and that of a
/// group on a hydrocarbon is not the one meant.
#[test]
fn radicals_without_a_place() {
    read_as(&[("ethanyl", "[CH2]C"), ("hydroxymethanyl", "[CH2]O"), ("piperidinyl", "C1CC[N]CC1"), ("benzenyl", "[c]1ccccc1"), ("dimethylphosphanyl", "C[P]C"), ("4-chlorobenzenide", "[c-]1ccc(Cl)cc1"), ("pentafluorobenzenide", "Fc1[c-]c(F)c(F)c(F)c1F")]);
    for name in ["hydroxyethanyl", "sulfanylpropanyl", "aminobenzenyl", "chlorobenzenide", "1-chloro-4-nitrobenzenyl"] {
        assert!(crate::names::name_to_structure(name).is_none(), "{name}");
    }
}

/// Structure codes of aryl anions, with the charge in the plane of the ring.
#[test]
fn codes_of_aryl_anions() {
    for (code, other) in [("[c-]1ccccc1", "[C-]1=CC=CC=C1"), ("[Li+].[c-]1ccc(C)cc1", "[Li+].[C-]1=CC=C(C)C=C1"), ("[c-]1cccs1", "[C-]1=CC=CS1"), ("[c-]1nccn1C", "[C-]1=NC=CN1C"), ("[c-]1cccc2ccccc12", "[C-]1=CC=CC2=CC=CC=C12")] {
        let (a, b) = (crate::formats::parse_smiles(code).unwrap(), crate::formats::parse_smiles(other).unwrap());
        assert!(crate::names::same_structure(&a, &b), "{code}");
    }
    // (That of cyclopentadienide belongs to the ring as before.)
    for code in ["[cH-]1cccc1", "C[c-]1cccc1"] {
        assert!(crate::formats::parse_smiles(code).is_ok(), "{code}");
    }
}

/// A damaged file with points beyond every page: they are brought within reach. The strokes of a
/// hashed bond to such a point filled the memory of the computer.
#[test]
fn points_out_of_reach() {
    let file = |p: &str| {
        let others = r#"<n id="4" p="100 100"/><n id="5" p="85.6 100"/><n id="6" p="71.2 100"/>"#;
        let bonds = r#"<b id="7" B="3" E="4" Display="WedgedHashBegin"/><b id="8" B="4" E="5"/><b id="9" B="5" E="6"/>"#;
        crate::cdx::read_cdxml(&format!(r#"<?xml version="1.0"?><CDXML BondLength="14.4"><page id="1"><fragment id="2"><n id="3" p="{p}"/>{others}{bonds}</fragment></page></CDXML>"#)).unwrap()
    };
    for p in ["4294967296 340.27", "1e30 -1e30", "NaN inf", "100 -99999999999"] {
        let d = file(p);
        assert_eq!((d.atoms.len(), d.bonds.len()), (4, 3), "{p}");
        assert!(d.atoms.iter().all(|a| a.pos.x.abs() <= 2.0e5 && a.pos.y.abs() <= 2.0e5), "{p}");
    }
    // (A large sheet stays as it is: here the atoms are four metres apart.)
    let d = file("11438.6 100");
    assert!(((d.atoms[0].pos.x - d.atoms[1].pos.x) / crate::doc::BOND_LEN - 11338.6 / 14.4).abs() < 1.0);
}

/// Amides of ferrocene with a group on a nitrogen atom, and the names that Formula gave before.
#[test]
fn numbered_nitrogens_of_ferrocene() {
    both(&[
        ("[Fe+2].[C-]1(C(=O)NC)C=CC=C1.[C-]1(C(=O)N)C=CC=C1", "N¹-methylferrocene-1,1′-dicarboxamide"),
        ("[Fe+2].[C-]1(C(=O)NC)C=CC=C1.[C-]1(C(=O)NC)C=CC=C1", "N¹,N¹′-dimethylferrocene-1,1′-dicarboxamide"),
        ("[Ru+2].[C-]1(NC)C=CC=C1.[C-]1(N)C=CC=C1", "N¹-methylruthenocene-1,1′-diamine"),
    ]);
    read_as(&[
        ("N,N′-diethylferrocene-1,1′-dicarboxamide", "[Fe+2].[C-]1(C(=O)NCC)C=CC=C1.[C-]1(C(=O)NCC)C=CC=C1"),
        ("1′-hydrazinecarbonylferrocene-1-carboxylic acid", "[Fe+2].[C-]1(C(=O)NN)C=CC=C1.[C-]1(C(=O)O)C=CC=C1"),
        ("(1′-methoxycarbonothioylferrocen-1-yl)methyl acetate", "[Fe+2].[C-]1(C(=S)OC)C=CC=C1.[C-]1(COC(=O)C)C=CC=C1"),
        ("N-methyl1′-hydroxymethylferrocene-1-carboxamide", "[Fe+2].[C-]1(CO)C=CC=C1.[C-]1(C(=O)NC)C=CC=C1"),
    ]);
    // (Two groups without their places are asked about as before.)
    assert!(crate::names::name_to_structure("bromochloroferrocene").is_none());
}

/// The atom by which a ligand is bound has its own number, and of like atoms the lowest.
#[test]
fn places_on_ligands() {
    both(&[
        ("Cn1ccn(c1)->[Au]Cl", "chlorido(1-methyl-1H-imidazole-κN³)gold(I)"),
        ("c1cn(->[Au]Cl)[nH]c1", "chlorido(1H-pyrazole-κN²)gold(I)"),
        ("Cc1ccn(->[Au]Cl)cn1", "chlorido(4-methylpyrimidine-κN¹)gold(I)"),
        ("Cc1ccncn1->[Au]Cl", "chlorido(4-methylpyrimidine-κN³)gold(I)"),
        ("NC(=O)c1cnccn1->[Cu]Br", "bromido(pyrazinecarboxamide-κN¹)copper(I)"),
        ("c1ccnc(c1)-c1ccccn1->[Au]Cl", "(2,2′-bipyridine-κN¹)chloridogold(I)"),
        ("c1cnc2c(c1)ccc1cccn(->[Au]Cl)c21", "chlorido(1,10-phenanthroline-κN¹)gold(I)"),
        ("O=P1(O[Au]P(C)(C)C)OCCCO1", "(2-oxo-1,3,2λ⁵-dioxaphosphinan-2-olato-κO²)(trimethylphosphane)gold(I)"),
        ("CP(C)(C)[Au]OC(=O)C1CCCO1", "(oxolane-2-carboxylato-κO²)(trimethylphosphane)gold(I)"),
        ("CP(C)(C)[Au]OC1CCOC1=O", "(2-oxooxolan-3-olato-κO³)(trimethylphosphane)gold(I)"),
    ]);
}

/// A double bond of a ligand whose configuration is open has Ξ, as in the free ligand.
#[test]
fn open_double_bonds_of_ligands() {
    both(&[
        ("c1cc(C=Cc2ccccc2)ccn1->[Ag]Cl", "chlorido{4-[(1Ξ)-2-phenylethen-1-yl]pyridine}silver(I)"),
        ("c1cc(/C=C/c2ccccc2)ccn1->[Ag]Cl", "chlorido{4-[(1E)-2-phenylethen-1-yl]pyridine}silver(I)"),
        ("c1cc(/C=C\\c2ccccc2)ccn1->[Ag]Cl", "chlorido{4-[(1Z)-2-phenylethen-1-yl]pyridine}silver(I)"),
    ]);
}
