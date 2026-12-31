//! Names a person types: the families `readfirst.rs`, `readmore.rs`, `readusual.rs` and
//! `readunits.rs` read, and names that look like them and must stay unread.

use crate::doc::Doc;
use crate::names::{name_to_drawing, name_to_structure, same_structure, structure_names};

/// A structure given as a name the reader has long known, or, after "=", as a SMILES.
fn wanted(t: &str) -> Doc {
    match t.strip_prefix('=') {
        Some(s) => crate::formats::parse_smiles(s).unwrap_or_else(|e| panic!("{s}: {e}")),
        None => name_to_structure(t).unwrap_or_else(|| panic!("{t} is not read")),
    }
}

/// Each typed name draws the compound beside it, with its configuration.
fn reads(rows: &[(&str, &str)]) {
    let mut wrong = Vec::new();
    for (typed, want) in rows {
        let Some(d) = name_to_drawing(typed) else {
            wrong.push(format!("{typed} is not read"));
            continue;
        };
        let w = wanted(want);
        if !same_structure(&d, &w) || structure_names(&d).0 != structure_names(&w).0 {
            wrong.push(format!("{typed}: {} for {want}", crate::formats::write_smiles_stereo(&d)));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// None of these names is drawn as one compound: it fits several, or none. (Where a group has an
/// unstated place on a ring, the drawing says so.)
fn refused(names: &[&str]) {
    let drawn: Vec<String> = names.iter().filter_map(|n| name_to_drawing(n).filter(|d| !crate::variable::any(d)).map(|d| format!("{n} was read as {}", crate::formats::write_smiles_stereo(&d)))).collect();
    assert!(drawn.is_empty(), "{}", drawn.join("\n"));
}

#[test]
fn deuterium_goes_where_the_name_puts_it() {
    reads(&[
        ("ethanol-d", "=CCO[2H]"),
        ("methanol-d", "=CO[2H]"),
        ("2-propanol-d", "=CC(C)O[2H]"),
        ("butan-1-ol-d", "=CCCCO[2H]"),
        ("ethan(2H)ol", "=CCO[2H]"),
        ("methanol-OD", "=CO[2H]"),
        ("acetic acid-d", "=CC(=O)O[2H]"),
        ("4-chlorobenzaldehyde-d", "=O=C([2H])c1ccc(Cl)cc1"),
        ("N,N-dimethylformamide-d", "=CN(C)C([2H])=O"),
        ("diethylamine-d", "=CCN([2H])CC"),
        ("toluene-d3", "=[2H]C([2H])([2H])c1ccccc1"),
        ("aniline-d2", "=[2H]N([2H])c1ccccc1"),
        ("acetamide-d2", "=CC(=O)N([2H])[2H]"),
        ("acetone-d3", "=CC(=O)C([2H])([2H])[2H]"),
        ("propan-2-ol-d6", "=OC(C([2H])([2H])[2H])C([2H])([2H])[2H]"),
        ("trideuterio(deuteriooxy)methane", "=[2H]OC([2H])([2H])[2H]"),
        ("deuterio acetate", "=CC(=O)O[2H]"),
    ]);
    refused(&["toluene-d", "aniline-d", "pyridine-d", "pyridine-d2", "naphthalene-d4", "benzene-d2", "propane-d2", "ethylene glycol-d", "ethyl acetate-d3", "glycine-d2", "acetaldehyde-d"]);
}

#[test]
fn hydrazides_are_joined_at_the_nitrogen_the_letters_say() {
    reads(&[
        ("N,N''-(ethane-1,2-diyl)diacetohydrazide", "=CC(=O)N(N)CCN(N)C(C)=O"),
        ("N,N″-(1,4-phenylene)dibenzohydrazide", "=NN(C(=O)c1ccccc1)c1ccc(cc1)N(N)C(=O)c1ccccc1"),
        ("N',N'''-(ethane-1,2-diyl)diacetohydrazide", "=CC(=O)NNCCNNC(C)=O"),
        ("N,N'-dimethylacetohydrazide", "=CC(=O)N(C)NC"),
    ]);
    refused(&["N,N'-(ethane-1,2-diyl)diacetohydrazide"]);
}

#[test]
fn a_group_goes_on_the_acyl_group_it_is_written_with() {
    reads(&[
        ("4-(chloroacetylamino)benzoic acid", "=ClCC(=O)Nc1ccc(cc1)C(=O)O"),
        ("4-(phenylacetylamino)benzoic acid", "=OC(=O)c1ccc(cc1)NC(=O)Cc1ccccc1"),
        ("N-chloroacetylaniline", "=ClCC(=O)Nc1ccccc1"),
        ("4-(acetylphenylamino)benzoic acid", "=CC(=O)N(c1ccccc1)c1ccc(cc1)C(=O)O"),
        ("indoleacetic acid", "(1H-indol-3-yl)acetic acid"),
        ("tetramethylethylenediamine", "=CN(C)CCN(C)C"),
        ("2-chlorobenzeneethanol", "=OCCc1ccccc1Cl"),
    ]);
    refused(&["4-(phenylpropanoylamino)benzoic acid", "4-(phenylbenzoylamino)benzoic acid", "naphthaleneacetic acid", "hexanone", "phenylbutanone", "diethylpropanamide", "4-chloromethylbenzene", "2-nitro-4-chloromethylbenzene"]);
}

#[test]
fn two_groups_on_benzene_with_one_number() {
    reads(&[
        ("4-chloronitrobenzene", "1-chloro-4-nitrobenzene"),
        ("p-chloronitrobenzene", "1-chloro-4-nitrobenzene"),
        ("2,4-dinitrofluorobenzene", "1-fluoro-2,4-dinitrobenzene"),
        ("3-methyl-4-nitrochlorobenzene", "4-chloro-2-methyl-1-nitrobenzene"),
        ("4-tert-butylbromobenzene", "1-bromo-4-tert-butylbenzene"),
        ("4-bromoethylbenzene", "1-bromo-4-ethylbenzene"),
        ("4-trifluoromethylbromobenzene", "1-bromo-4-(trifluoromethyl)benzene"),
        ("4-(chloromethyl)nitrobenzene", "1-(chloromethyl)-4-nitrobenzene"),
        ("4-nitro-o-xylene", "1,2-dimethyl-4-nitrobenzene"),
        ("4-chlorobenzotrifluoride", "1-chloro-4-(trifluoromethyl)benzene"),
        ("α,α'-dibromo-p-xylene", "1,4-bis(bromomethyl)benzene"),
        ("α-bromoacetophenone", "2-bromo-1-phenylethan-1-one"),
    ]);
    refused(&["1-chloro-nitrobenzene", "2-bromoethylbenzene", "4-chlorobutylbenzene", "4-chloroisocyanobenzene", "4-methylthiocyanobenzene"]);
}

#[test]
fn usual_names_of_acids_keep_their_configuration() {
    reads(&[
        ("methyl stearate", "methyl octadecanoate"),
        ("methyl oleate", "methyl (9Z)-octadec-9-enoate"),
        ("triethyl citrate", "triethyl 2-hydroxypropane-1,2,3-tricarboxylate"),
        ("diethyl tartrate", "diethyl 2,3-dihydroxybutanedioate"),
        ("diethyl L-tartrate", "diethyl (2R,3R)-2,3-dihydroxybutanedioate"),
        ("methyl gallate", "methyl 3,4,5-trihydroxybenzoate"),
        ("elaidic acid", "(9E)-octadec-9-enoic acid"),
        ("erucic acid", "(13Z)-docos-13-enoic acid"),
        ("ferulic acid", "(2E)-3-(4-hydroxy-3-methoxyphenyl)prop-2-enoic acid"),
        ("ricinoleic acid", "(9Z,12R)-12-hydroxyoctadec-9-enoic acid"),
        ("ethyl cinnamate", "ethyl (2E)-3-phenylprop-2-enoate"),
        ("4-nitrocinnamamide", "(2E)-3-(4-nitrophenyl)prop-2-enamide"),
        ("ethyl crotonate", "ethyl (2E)-but-2-enoate"),
        ("ethyl (Z)-cinnamate", "ethyl (2Z)-3-phenylprop-2-enoate"),
        ("ethyl α-cyanocinnamate", "ethyl 2-cyano-3-phenylprop-2-enoate"),
        ("monomethyl fumarate", "methyl hydrogen (2E)-but-2-enedioate"),
        ("stearamide", "octadecanamide"),
        ("linoleoyl chloride", "(9Z,12Z)-octadeca-9,12-dienoyl chloride"),
    ]);
    refused(&["coumaric acid", "allocinnamic acid", "monomethyl malate"]);
}

#[test]
fn names_of_pubchem_without_their_marks() {
    reads(&[
        ("4-propan-2-ylphenol", "4-(propan-2-yl)phenol"),
        ("1-pyridin-2-ylpiperazine", "1-(pyridin-2-yl)piperazine"),
        ("2-piperidin-1-ylethanol", "2-(piperidin-1-yl)ethan-1-ol"),
        ("4-pyridin-2-ylmethylpiperidine", "4-[(pyridin-2-yl)methyl]piperidine"),
        ("4-propan-2-yloxybenzoic acid", "4-[(propan-2-yl)oxy]benzoic acid"),
        ("4-prop-2-enylphenol", "4-(prop-2-en-1-yl)phenol"),
        ("2-chloropropan-2-ylbenzene", "(2-chloropropan-2-yl)benzene"),
        ("N-2-hydroxyethylacetamide", "N-(2-hydroxyethyl)acetamide"),
        ("4-[cyclopropanecarbonyl(methyl)amino]benzoic acid", "=OC(=O)c1ccc(cc1)N(C)C(=O)C1CC1"),
        ("sodium;benzoate", "sodium benzoate"),
        ("zinc;diacetate", "zinc diacetate"),
        ("triphenyl-lambda5-phosphanone", "triphenyl-λ⁵-phosphanone"),
        ("1lambda6-thiolane-1,1-dione", "1λ⁶-thiolane-1,1-dione"),
    ]);
    refused(&["sodium;acetic acid;chloride;chloride", "4-chloropropan-2-ylbenzene", "iron;ethanol"]);
}

#[test]
fn numbers_in_the_order_of_cas() {
    reads(&[
        ("1,4-benzenediol", "benzene-1,4-diol"),
        ("2,5-pyrrolidinedione", "pyrrolidine-2,5-dione"),
        ("2,4(1H,3H)-pyrimidinedione", "pyrimidine-2,4(1H,3H)-dione"),
        ("2,5-furandione", "furan-2,5-dione"),
        ("4,4'-biphenyldicarboxylic acid", "[1,1′-biphenyl]-4,4′-dicarboxylic acid"),
        ("hexahydro-1,3,5-trinitro-1,3,5-triazine", "1,3,5-trinitro-1,3,5-triazinane"),
        ("cyclohexanemethanol", "cyclohexylmethanol"),
        ("benzeneacetamide", "2-phenylacetamide"),
        ("4-morpholineethanesulfonic acid", "2-(morpholin-4-yl)ethane-1-sulfonic acid"),
        ("N,α-dimethylbenzeneethanamine", "N-methyl-1-phenylpropan-2-amine"),
        ("1-(aminomethyl)cyclohexaneacetic acid", "[1-(aminomethyl)cyclohexyl]acetic acid"),
        ("1,4-benzenedimethanol", "(1,4-phenylene)dimethanol"),
        ("4-chlorophenylacetic acid", "(4-chlorophenyl)acetic acid"),
        ("p-chlorophenylboronic acid", "(4-chlorophenyl)boronic acid"),
        ("pyridine-3-boronic acid", "(pyridin-3-yl)boronic acid"),
        ("2-adamantanone", "adamantan-2-one"),
        ("5-ethylidene-2-norbornene", "5-ethylidenebicyclo[2.2.1]hept-2-ene"),
    ]);
    refused(&["pyridinemethanol", "benzenediacetic acid", "4-hydroxyphenylpropionic acid", "pyridineboronic acid", "1,4-pyridinol"]);
}

#[test]
fn inverted_index_names() {
    reads(&[
        ("Benzene, chloro-", "chlorobenzene"),
        ("Benzene, 1-chloro-4-nitro-", "1-chloro-4-nitrobenzene"),
        ("Acetic acid, 2-chloro-, ethyl ester", "ethyl chloroacetate"),
        ("Phosphoric acid, triethyl ester", "triethyl phosphate"),
        ("Phenol, 4,4'-(1-methylethylidene)bis-", "4,4′-(propane-2,2-diyl)diphenol"),
        ("Ethanamine, N,N-diethyl-, hydrochloride (1:1)", "N,N-diethylethanamine hydrochloride"),
        ("Cyclohexanol, 5-methyl-2-(1-methylethyl)-, (1R,2S,5R)-", "(1R,2S,5R)-5-methyl-2-(propan-2-yl)cyclohexan-1-ol"),
    ]);
    refused(&["toluene, anhydrous", "ethanol, 95%"]);
}

#[test]
fn compounds_of_nitrogen_arsenic_and_tin() {
    reads(&[
        ("N-nitrosodimethylamine", "=CN(C)N=O"),
        ("dimethylnitramine", "=CN(C)[N+](=O)[O-]"),
        ("methylethylnitrosamine", "=CCN(C)N=O"),
        ("triphenylstibine", "triphenylstibane"),
        ("triphenylarsine oxide", "triphenyl-λ⁵-arsanone"),
        ("phenylarsine oxide", "=O=[As]c1ccccc1"),
        ("N,N'-dicyclohexylcarbodiimide", "=C1CCCCC1N=C=NC1CCCCC1"),
        ("1-phenyl-2-thiourea", "N-phenylthiourea"),
        ("benzophenone imine", "diphenylmethanimine"),
        ("benzylideneaniline", "N-benzylideneaniline"),
        ("acetone azine", "=CC(C)=NN=C(C)C"),
        ("benzaldoxime", "benzaldehyde oxime"),
        ("dibutyltin oxide", "=CCCC[Sn](=O)CCCC"),
        ("trimethylvinyltin", "=C[Sn](C)(C)C=C"),
        ("tetraethyl lead", "=CC[Pb](CC)(CC)CC"),
        ("pyrazine N-oxide", "pyrazine 1-oxide"),
        ("azoxybenzene", "=c1ccccc1N=[N+]([O-])c1ccccc1"),
        ("4,4'-azoxyanisole", "=COc1ccc(cc1)N=[N+]([O-])c1ccc(OC)cc1"),
        ("N,N-dimethylethanolamine", "2-(dimethylamino)ethan-1-ol"),
        ("hexamethylenediamine", "hexane-1,6-diamine"),
        ("3,3'-dichlorobenzidine", "3,3′-dichloro[1,1′-biphenyl]-4,4′-diamine"),
    ]);
    refused(&["2-methylpyrazine N-oxide", "trimethyltin", "4-chloro-4'-azoxyanisole"]);
}

#[test]
fn anilides_acetals_and_ethers_of_glycols() {
    reads(&[
        ("acetanilide", "N-phenylacetamide"),
        ("4'-hydroxyacetanilide", "N-(4-hydroxyphenyl)acetamide"),
        ("4,4'-dichlorobenzanilide", "4-chloro-N-(4-chlorophenyl)benzamide"),
        ("propiophenone", "1-phenylpropan-1-one"),
        ("4'-chlorobutyrophenone", "1-(4-chlorophenyl)butan-1-one"),
        ("benzaldehyde dimethyl acetal", "(dimethoxymethyl)benzene"),
        ("cyclohexanone ethylene ketal", "1,4-dioxaspiro[4.5]decane"),
        ("ethylene glycol dimethyl ether", "1,2-dimethoxyethane"),
        // (The ether at the end of the chain, as it is sold.)
        ("propylene glycol monomethyl ether", "1-methoxypropan-2-ol"),
        ("hydroquinone diacetate", "1,4-phenylene diacetate"),
        ("bisphenol A diglycidyl ether", "=CC(C)(c1ccc(OCC2CO2)cc1)c1ccc(OCC2CO2)cc1"),
        ("4,4'-diaminodiphenylmethane", "4,4′-methylenedianiline"),
        ("4,4'-dichlorobenzil", "1,2-bis(4-chlorophenyl)ethane-1,2-dione"),
        ("4-bromophenacyl bromide", "2-bromo-1-(4-bromophenyl)ethan-1-one"),
        ("4,4'-thiodianiline", "4,4′-sulfanediyldianiline"),
        ("triallyl isocyanurate", "1,3,5-tri(prop-2-en-1-yl)-1,3,5-triazinane-2,4,6-trione"),
    ]);
    refused(&["2-chloroacetanilide", "2,3-pentanedione monoxime"]);
}

#[test]
fn salts_and_adducts_of_two_words() {
    reads(&[
        ("sodium dicyanamide", "=[Na+].N#C[N-]C#N"),
        ("lithium phenylacetylide", "=[Li+].[C-]#Cc1ccccc1"),
        ("sodium tetraphenylborate", "=[Na+].c1ccc(cc1)[B-](c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("pyridinium chlorochromate", "=c1cc[nH+]cc1.[O-][Cr](Cl)(=O)=O"),
        ("boron trifluoride diethyl etherate", "=F[B-](F)(F)[O+](CC)CC"),
        ("hydrazine sulfate", "=NN.OS(O)(=O)=O"),
        ("choline chloride", "=C[N+](C)(C)CCO.[Cl-]"),
        ("1H-pyrazole-1-carboxamidine hydrochloride", "=Cl.NC(=N)n1cccn1"),
    ]);
}

#[test]
fn trivial_names() {
    reads(&[
        ("isobutane", "2-methylpropane"),
        ("melamine", "1,3,5-triazine-2,4,6-triamine"),
        ("pentaerythritol", "2,2-bis(hydroxymethyl)propane-1,3-diol"),
        ("dansyl chloride", "5-(dimethylamino)naphthalene-1-sulfonyl chloride"),
        ("5,5-diethylbarbituric acid", "5,5-diethyl-1,3-diazinane-2,4,6-trione"),
        ("2-thiouracil", "2-sulfanylidene-2,3-dihydropyrimidin-4(1H)-one"),
        ("indan", "2,3-dihydro-1H-indene"),
        ("7-azaindole", "1H-pyrrolo[2,3-b]pyridine"),
        ("chroman", "3,4-dihydro-2H-1-benzopyran"),
        ("diethylenetriamine", "=NCCNCCN"),
        ("dicyclopentadiene", "=C1C=CC2C1C1C=CC2C1"),
        ("pseudotropine", "(1R,3s,5S)-8-methyl-8-azabicyclo[3.2.1]octan-3-ol"),
        ("borneol", "rel-(1R,2S,4R)-1,7,7-trimethylbicyclo[2.2.1]heptan-2-ol"),
        ("malonitrile", "propanedinitrile"),
        ("8-iodocaffeine", "8-iodo-1,3,7-trimethyl-3,7-dihydro-1H-purine-2,6-dione"),
        ("7-ethyltheophylline", "7-ethyl-1,3-dimethyl-3,7-dihydro-1H-purine-2,6-dione"),
        ("4-phenylumbelliferone", "7-hydroxy-4-phenyl-2H-1-benzopyran-2-one"),
        ("2-ethylnorbornane", "2-ethylbicyclo[2.2.1]heptane"),
        ("5-chlorobenzothiophene", "5-chloro-1-benzothiophene"),
        ("4-bromomandelic acid", "(4-bromophenyl)(hydroxy)acetic acid"),
        ("4-bromophenylmethanol", "(4-bromophenyl)methanol"),
        ("4-bromophenyldiazonium chloride", "4-bromobenzene-1-diazonium chloride"),
        ("phenacyl acetate", "2-oxo-2-phenylethyl acetate"),
        ("2-bromotrityl chloride", "1-bromo-2-[chloro(diphenyl)methyl]benzene"),
    ]);
    // ("4-methylthiocyanobenzene": methylthio and cyano, or methyl and thiocyano.)
    refused(&["dipropylene glycol", "nosyl chloride", "4-methylthiocyanobenzene", "acetylvanillin", "aminopropylmorpholine", "chloropropylbenzene", "dibromoethylbenzene"]);
}

#[test]
fn a_ring_is_numbered_from_its_one_group() {
    reads(&[
        ("iodobenzene-4-sulfonic acid", "4-iodobenzene-1-sulfonic acid"),
        ("bromobenzene-3-carboxylic acid", "3-bromobenzoic acid"),
        ("toluene-4-sulfonyl chloride", "4-methylbenzene-1-sulfonyl chloride"),
        ("toluene-2,5-diamine", "2-methylbenzene-1,4-diamine"),
        ("2-bromotoluene-4-sulfonamide", "3-bromo-4-methylbenzene-1-sulfonamide"),
        ("anisole-3-carboxylic acid", "3-methoxybenzoic acid"),
        ("4-(toluene-4-sulfonyl)piperidine", "4-(4-methylbenzene-1-sulfonyl)piperidine"),
        ("ethylcyclohexane-4-carboxylic acid", "4-ethylcyclohexane-1-carboxylic acid"),
        ("2-toluenesulfonamide", "2-methylbenzene-1-sulfonamide"),
        ("4,4'-oxybis(iodobenzene)", "1,1'-oxybis(4-iodobenzene)"),
        ("(E)-4,4'-(ethene-1,2-diyl)bis(bromobenzene)", "1,1'-[(1E)-ethene-1,2-diyl]bis(4-bromobenzene)"),
        ("3-iodobenzeneboronic acid", "(3-iodophenyl)boronic acid"),
        ("iodobenzene-3-boronic acid", "(3-iodophenyl)boronic acid"),
    ]);
}

#[test]
fn links_with_their_numbers_in_front() {
    reads(&[
        ("4,4'-(1,3-propanediyl)bis[benzoic acid]", "4,4'-(propane-1,3-diyl)dibenzoic acid"),
        ("1,1'-(1,5-pentanediyl)bis[1H-imidazole]", "1,1'-(pentane-1,5-diyl)bis(1H-imidazole)"),
        ("N,N'-1,3-propanediylbis[acetamide]", "N,N'-(propane-1,3-diyl)diacetamide"),
        ("1,1'-(1,3-propanediyl)bis[2,5-pyrrolidinedione]", "1,1'-(propane-1,3-diyl)di(pyrrolidine-2,5-dione)"),
        ("2,2'-(2,5-thiophenediyl)bis[pyridine]", "2,2'-(thiophene-2,5-diyl)dipyridine"),
        ("1,1'-(2,2,2-trifluoroethylidene)bis(4-bromobenzene)", "1,1'-(2,2,2-trifluoroethane-1,1-diyl)bis(4-bromobenzene)"),
        ("4,4'-(1-phenylethylidene)bisphenol", "4,4'-(1-phenylethane-1,1-diyl)diphenol"),
        ("1,1'-(dibromoethenylidene)dibenzene", "1,1'-(2,2-dibromoethene-1,1-diyl)dibenzene"),
        ("4,4',4''-methylidynetriphenol", "4,4',4''-methanetriyltriphenol"),
    ]);
}

#[test]
fn like_units_on_a_centre_and_esters_of_diols() {
    reads(&[
        ("[1,1'-biphenyl]-4,4'-diyldimethanol", "=OCc1ccc(cc1)-c1ccc(CO)cc1"),
        ("2,2'-(benzylazanediyl)diethanol", "=OCCN(CCO)Cc1ccccc1"),
        ("4,4'-(terephthaloylbis(azanediyl))dibenzoic acid", "=OC(=O)c1ccc(cc1)NC(=O)c1ccc(cc1)C(=O)Nc1ccc(cc1)C(=O)O"),
        ("4,4'-(2,2'-dimethoxy[1,1'-biphenyl]-5,5'-diyl)dibenzoic acid", "=COc1ccc(cc1-c1cc(ccc1OC)-c1ccc(cc1)C(=O)O)-c1ccc(cc1)C(=O)O"),
        ("((4-hydroxybutyl)azanediyl)bis(hexane-6,1-diyl) bis(2-hexyldecanoate)", "=OCCCCN(CCCCCCOC(=O)C(CCCCCC)CCCCCCCC)CCCCCCOC(=O)C(CCCCCC)CCCCCCCC"),
        ("1,4-phenylenebis(methylene)diacetate", "=CC(=O)OCc1ccc(cc1)COC(C)=O"),
        ("1,4-phenylenebis(oxydecane-10,1-diyl) diacrylate", "=C=CC(=O)OCCCCCCCCCCOc1ccc(cc1)OCCCCCCCCCCOC(=O)C=C"),
        ("dimethyl ethane-1,2-diyl dibutanedioate", "=COC(=O)CCC(=O)OCCOC(=O)CCC(=O)OC"),
        ("O,O'-(ethane-1,2-diyl) diethanethioate", "=CC(=S)OCCOC(C)=S"),
        ("methylenebis(2-methyl-4,1-phenylene) diisocyanate", "=O=C=Nc1ccc(cc1C)Cc1ccc(c(C)c1)N=C=O"),
        ("S-phenyl 4-methylbenzothioate", "=O=C(Sc1ccccc1)c1ccc(C)cc1"),
        ("methyl (4-chlorophenyl) acetate", "methyl (4-chlorophenyl)acetate"),
    ]);
    refused(&["butane-1,4-diyl acetate", "1,4-phenylene dichloroacetate", "propane-1,2,3-triyl trifluoroacetate", "ethylene diphenylacetate", "diethyl propane-1,3-diyl dicarbonate", "oxybis(methyl-2,1-ethanediyl) diacrylate"]);
}

/// The name Formula gives, with its configuration, for what it draws from a typed name.
fn drawn_as(rows: &[(&str, &str)]) {
    let wrong: Vec<String> = rows
        .iter()
        .filter_map(|(typed, want)| {
            let got = name_to_drawing(typed).and_then(|d| structure_names(&d).0).unwrap_or_else(|| "not read".into());
            (got != *want).then(|| format!("{typed}: {got} for {want}"))
        })
        .collect();
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

#[test]
fn a_stated_configuration_is_drawn() {
    drawn_as(&[
        ("(1r)-1,3,5-trimethylcyclohexane", "(1r)-1,3,5-trimethylcyclohexane"),
        ("(1R,3S,5r)-1,3,5-trimethylcyclohexane", "(1r)-1,3,5-trimethylcyclohexane"),
        ("cis,cis-1,3,5-trimethylcyclohexane", "(1s,3s,5s)-1,3,5-trimethylcyclohexane"),
        ("(1r)-1,4-dimethylcyclohexane", "(1r,4r)-1,4-dimethylcyclohexane"),
        ("trans-4-(trans-4-pentylcyclohexyl)benzonitrile", "4-[(1s,4r)-4-pentylcyclohexyl]benzonitrile"),
        ("trans-4-(trans-4-propylcyclohexyl)cyclohexan-1-ol", "(1r,1′s,4r,4′r)-4′-propyl[1,1′-bi(cyclohexan)]-4-ol"),
        ("trans-4-(cis-4-propylcyclohexyl)cyclohexan-1-ol", "(1r,1′r,4r,4′s)-4′-propyl[1,1′-bi(cyclohexan)]-4-ol"),
        ("4-(trans-4-pentylcyclohexyl)cyclohexan-1-ol", "(1′s,4′r)-4′-pentyl[1,1′-bi(cyclohexan)]-4-ol"),
        ("(1E,4Z)-cyclopentacosa-1,4-diene", "(1Z,4E)-cyclopentacosa-1,4-diene"),
        ("(2Z,2′E)-3,3′-(1,4-phenylene)diacrylic acid", "(2Z)-3-{4-[(1E)-2-carboxyethen-1-yl]phenyl}prop-2-enoic acid"),
        ("trans-decalin", "(4ar,8ar)-decahydronaphthalene"),
        ("cis-decalin", "(4as,8as)-decahydronaphthalene"),
        ("cis-octahydro-1H-indole", "rel-(3aR,7aR)-octahydro-1H-indole"),
        ("meso-2,3-dibromobutane", "(2R,3S)-2,3-dibromobutane"),
        // What was drawn before stays as it was.
        ("trans-1,2-dimethylcyclohexane", "rel-(1R,2R)-1,2-dimethylcyclohexane"),
        ("(1E,5E)-cycloocta-1,5-diene", "(1E,5E)-cycloocta-1,5-diene"),
        ("(1Z)-cyclohex-1-ene", "cyclohexene"),
        ("(1E)-1-bromocyclohex-1-ene", "1-bromocyclohex-1-ene"),
    ]);
}

#[test]
fn a_configuration_that_cannot_be_is_not_read_as_none() {
    refused(&[
        "(1E,3E,6E)-cycloocta-1,3,6-triene",
        "(1E)-cyclohex-1-ene",
        "(1r,3r,5r)-1,3,5-trimethylcyclohexane",
        "cis-4-(trans-4-pentylcyclohexyl)benzonitrile",
        "trans-cyclohexanol",
        "(E)-2-chlorobutane",
        "(3R)-3-methylpentane",
        "(R)-cyclohexanol",
        "meso-2-bromobutane",
    ]);
}

#[test]
fn rows_of_rings_under_their_usual_names() {
    reads(&[
        ("4,4'-bis(4-chlorophenoxy)biphenyl", "4,4'-bis(4-chlorophenoxy)-1,1'-biphenyl"),
        ("4,4'-bis(4-chlorophenoxy)benzophenone", "=O=C(c1ccc(Oc2ccc(Cl)cc2)cc1)c1ccc(Oc2ccc(Cl)cc2)cc1"),
        ("4,4'-diphenoxydiphenyl ether", "=c1ccccc1Oc1ccc(cc1)Oc1ccc(cc1)Oc1ccccc1"),
        ("4-amino-4'-anilinodiphenylamine", "=Nc1ccc(cc1)Nc1ccc(cc1)Nc1ccccc1"),
        ("4-(phenylazo)-4'-hydroxyazobenzene", "=Oc1ccc(cc1)N=Nc1ccc(cc1)N=Nc1ccccc1"),
        ("4-[4-(phenylazo)phenylazo]phenol", "=Oc1ccc(cc1)N=Nc1ccc(cc1)N=Nc1ccccc1"),
        ("1-(2-pyridylazo)-2-naphthol", "=Oc1ccc2ccccc2c1N=Nc1ccccn1"),
        ("4,4'-(1,4-phenylenedioxy)dibenzoic acid", "=OC(=O)c1ccc(cc1)Oc1ccc(cc1)Oc1ccc(cc1)C(=O)O"),
        ("4,4'-[isopropylidenebis(p-phenyleneoxy)]dianiline", "=CC(C)(c1ccc(cc1)Oc1ccc(N)cc1)c1ccc(cc1)Oc1ccc(N)cc1"),
        ("((thiobis(4,1-phenylene))bis(sulfanediyl))dibenzene", "=c1ccccc1Sc1ccc(cc1)Sc1ccc(cc1)Sc1ccccc1"),
        ("hydroquinone diphenyl ether", "1,4-diphenoxybenzene"),
        ("bisphenol A bis(4-nitrophenyl) ether", "=CC(C)(c1ccc(cc1)Oc1ccc(cc1)[N+](=O)[O-])c1ccc(cc1)Oc1ccc(cc1)[N+](=O)[O-]"),
        ("trans,trans-1,4-distyrylbenzene", "=c1ccccc1/C=C/c1ccc(cc1)/C=C/c1ccccc1"),
        ("Benzene, 1,1'-oxybis[3-phenoxy-", "=c1ccccc1Oc1cccc(c1)Oc1cccc(c1)Oc1ccccc1"),
        ("2,2'-(ethylenedioxy)bis(ethylamine)", "=NCCOCCOCCN"),
        ("4-(6-chloro-2-quinoxalinyloxy)phenol", "4-[(6-chloroquinoxalin-2-yl)oxy]phenol"),
        ("4'-pentyl-1,1'-bicyclohexyl-4-carboxylic acid", "=CCCCCC1CCC(CC1)C1CCC(CC1)C(=O)O"),
    ]);
    refused(&["cis,trans-1,4-distyrylbenzene", "4-azidophenylazobenzene", "4-(diazo)phenol"]);
}

#[test]
fn numbers_of_phthalic_acid_are_not_those_of_its_ring() {
    reads(&[
        ("4,4'-oxydiphthalic anhydride", "5,5'-oxybis(2-benzofuran-1,3-dione)"),
        ("3,3'-oxydiphthalic anhydride", "4,4'-oxybis(2-benzofuran-1,3-dione)"),
        ("4,4'-(hexafluoroisopropylidene)diphthalic anhydride", "=O=C1OC(=O)c2cc(ccc12)C(C(F)(F)F)(C(F)(F)F)c1ccc2C(=O)OC(=O)c2c1"),
        ("4,4'-(4,4'-isopropylidenediphenoxy)bis(phthalic anhydride)", "=CC(C)(c1ccc(cc1)Oc1ccc2C(=O)OC(=O)c2c1)c1ccc(cc1)Oc1ccc2C(=O)OC(=O)c2c1"),
        ("4,4'-biphthalic anhydride", "=O=C1OC(=O)c2cc(ccc12)-c1ccc2C(=O)OC(=O)c2c1"),
        ("4-nitrophthalic anhydride", "5-nitro-2-benzofuran-1,3-dione"),
        ("4,4'-oxydiphthalimide", "=O=C1NC(=O)c2cc(ccc12)Oc1ccc2C(=O)NC(=O)c2c1"),
    ]);
    refused(&["3,4'-oxydiphthalic anhydride", "3,4'-biphthalic anhydride"]);
}

#[test]
fn two_groups_without_a_space() {
    reads(&[
        ("methylphenyl sulfide", "methyl phenyl sulfide"),
        ("methylvinyl ether", "methyl vinyl ether"),
        ("methylethyl ketone", "butan-2-one"),
        ("methyltert-butyl ether", "tert-butyl methyl ether"),
        // One group, whose name is whole.
        ("chloromethyl ether", "bis(chloromethyl) ether"),
        ("2-methylphenyl ether", "bis(2-methylphenyl) ether"),
        ("diphenylmethyl ether", "bis(diphenylmethyl) ether"),
    ]);
    refused(&["phenylmethyl ether", "phenylethyl ether", "cyclohexylmethyl ether"]);
}

#[test]
fn dioxy_rings_esters_of_alcohols_and_grignard_compounds() {
    reads(&[
        ("3,4-(methylenedioxy)aniline", "1,3-benzodioxol-5-amine"),
        ("(3,4-methylenedioxyphenyl)acetic acid", "(1,3-benzodioxol-5-yl)acetic acid"),
        ("3,4-ethylenedioxythiophene", "=C1COc2cscc2O1"),
        ("4-nitrophenol acetate", "4-nitrophenyl acetate"),
        ("Phenol, 4-nitro-, acetate", "4-nitrophenyl acetate"),
        ("phenylmagnesium bromide", "=Br[Mg]c1ccccc1"),
        ("(4-fluorophenyl)magnesium bromide", "=Br[Mg]c1ccc(F)cc1"),
        ("2-chloro-N,N-dimethylethylamine hydrochloride", "2-chloro-N,N-dimethylethan-1-amine hydrochloride"),
        ("N-benzylidenemethylamine", "N-methyl-1-phenylmethanimine"),
        ("3a,4,7,7a-tetrahydro-4,7-methano-1H-indene", "3a,4,7,7a-tetrahydro-1H-4,7-methanoindene"),
    ]);
    refused(&["2,4-(methylenedioxy)benzaldehyde", "diphenylmagnesium bromide", "thiophenol acetate", "glycerol acetate", "4-methylphenylethylamine"]);
}

#[test]
fn names_formula_gives_are_read_back() {
    for s in [
        "C1=CC=[N+]2CC[N+]3=CC=CC=C3C2=C1.[Br-].[Br-]",
        "NCCC[Sn](C)(C)OC(C)=O",
        "CC1CC(C)CC(C)C1",
        "CCCC[N+](CCCC)(CCCC)CCCC.F[Si-](F)(c1ccccc1)(c1ccccc1)c1ccccc1",
        "O=C(NNc1ccccc1)N=Nc1ccccc1",
        "O=C(NNc1ccccc1)NNc1ccccc1",
    ] {
        let d = crate::formats::parse_smiles(s).unwrap();
        let name = structure_names(&d).0.unwrap();
        let back = name_to_drawing(&name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(same_structure(&back, &d), "{name}");
    }
    // (Formula has no name for this one.)
    reads(&[("tris(dimethylamino)sulfonium difluorotrimethylsilicate", "=CN(C)[S+](N(C)C)N(C)C.C[Si-](C)(C)(F)F")]);
}

#[test]
fn labels_without_a_place_are_refused_at_once() {
    refused(&[
        "(¹³C₂)hexadecyltrimethylammonium bromide",
        "(¹³C)-N,N,N-trimethylhexadecan-1-aminium bromide",
        "(¹³C)dimethyldioctadecylammonium chloride",
        "N,N,N-trimethyl(¹³C₂)hexadecan-1-aminium bromide",
        "(¹³C₂)cholesterol",
        "(¹³C₃)testosterone",
        "(¹³C₂)stearic acid",
        "(²H₂)hexadecyl acetate",
        "(²H)toluene",
        "(²H₂)ethane",
        "(²H₄)-1,4-dioxane",
        "hexadecan-1-aminium-d3 chloride",
    ]);
    reads(&[
        ("(²H₃)-2-chloropropane", "2-chloro(1,1,1-²H₃)propane"),
        ("(²H₈)-1,4-dioxane", "(2,2,3,3,5,5,6,6-²H₈)-1,4-dioxane"),
        ("(²H)ethane", "(1-²H)ethane"),
        ("(²H₂)hydrogen", "=[2H][2H]"),
        ("(¹³C₂)ethyl benzoate", "(1,2-¹³C₂)ethyl benzoate"),
        ("(¹³C)methylbenzene", "=[13CH3]c1ccccc1"),
        ("(¹³C)ethane", "=[13CH3]C"),
        ("1-[(¹³C)methyl]-4-nitrobenzene", "=[13CH3]c1ccc(cc1)[N+](=O)[O-]"),
        ("aniline-d5 hydrochloride", "(2,3,4,5,6-²H₅)aniline hydrochloride"),
    ]);
    // Not a nuclide of sulfur.
    assert!(name_to_drawing("(2S)-butan-2-ol").is_some());
}

#[test]
fn esters_of_long_diols_are_put_together() {
    reads(&[
        ("1,4-phenylenebis(oxydecane-10,1-diyl) diacrylate", "=C=CC(=O)OCCCCCCCCCCOc1ccc(cc1)OCCCCCCCCCCOC(=O)C=C"),
        ("ethane-1,2-diylbis(oxyethane-2,1-diyl) bis(2-methylprop-2-enoate)", "=CC(=C)C(=O)OCCOCCOCCOC(=O)C(C)=C"),
        ("thiophene-2,5-diylbis(methylene) diacetate", "=CC(=O)OCc1ccc(s1)COC(C)=O"),
    ]);
}

#[test]
fn four_groups_on_phosphorus() {
    reads(&[
        ("(4-chlorophenyl)methyldiphenylphosphonium bromide", "(4-chlorophenyl)(methyl)diphenylphosphonium bromide"),
        ("(4-chlorophenyl)methyltriphenylphosphonium bromide", "(4-chlorobenzyl)triphenylphosphonium bromide"),
        ("(4-methoxyphenyl)methylphenylsulfonium iodide", "(4-methoxyphenyl)(methyl)(phenyl)sulfonium iodide"),
    ]);
    // (The second is a group, whose words would be joined up wrongly.)
    refused(&["methyl citrate", "oxydi-2,1-ethanediyl"]);
}

#[test]
fn letters_of_a_compound_number_are_not_the_names() {
    reads(&[
        ("Diethyl (E)-3-(N,N-dibenzylamino)-prop-1-en-1-ylphosphonate [(E)-39]", "diethyl [(1E)-3-(dibenzylamino)prop-1-en-1-yl]phosphonate"),
        ("(2E)-3-(4-nitrophenyl)prop-2-enoic acid ((E)-18f)", "(2E)-3-(4-nitrophenyl)prop-2-enoic acid"),
        // The amidine is joined by the nitrogen atom its name says.
        ("N,N''-(9H-fluorene-2,7-diyl)dipicolinimidamide", "=N=C(c1ccccn1)Nc1ccc2-c3ccc(cc3Cc2c1)NC(=N)c1ccccn1"),
    ]);
}
