//! Names of everyday use, as papers, suppliers and older books write them, each read as its structure.

use crate::tests_acids::read_as;

/// A protecting group in front of an amine is on its nitrogen atom, "Boc-tyramine", on the
/// better one of two unlike ones, and on oxygen only where there is no other place.
#[test]
fn protecting_groups_stand_on_nitrogen() {
    read_as(&[
        ("Boc-tyramine", "CC(OC(=O)NCCC1=CC=C(O)C=C1)(C)C"),
        ("Boc-hydroxylamine", "ONC(=O)OC(C)(C)C"),
        ("Boc-4-piperidone", "CC(OC(=O)N1CCC(=O)CC1)(C)C"),
        ("Boc-4-piperidinemethanol", "OCC1CCN(CC1)C(=O)OC(C)(C)C"),
        ("Boc-4-aminobenzyl alcohol", "OCC1=CC=C(NC(=O)OC(C)(C)C)C=C1"),
        ("Boc-p-toluidine", "CC(OC(=O)NC1=CC=C(C)C=C1)(C)C"),
        ("Boc-cadaverine", "NCCCCCNC(=O)OC(C)(C)C"),
        ("Boc-tryptamine", "CC(OC(=O)NCCC1=CNC=2C=CC=CC1=2)(C)C"),
        ("Boc-indole", "CC(OC(=O)N1C2=CC=CC=C2C=C1)(C)C"),
        ("Boc-pyrrole", "CC(OC(=O)N1C=CC=C1)(C)C"),
        ("Boc-3-hydroxyazetidine", "OC1CN(C1)C(=O)OC(C)(C)C"),
        ("Boc-ethylenediamine", "NCCNC(=O)OC(C)(C)C"),
        ("Boc-2-aminopyridine", "CC(OC(=O)NC1=NC=CC=C1)(C)C"),
        ("Boc-aminooxyacetic acid", "CC(OC(=O)NOCC(=O)O)(C)C"),
        ("Boc-nipecotic acid", "CC(OC(=O)N1CC(C(=O)O)CCC1)(C)C"),
        ("Boc-sarcosine", "CN(CC(O)=O)C(=O)OC(C)(C)C"),
        ("Boc-allylglycine", "CC(OC(=O)NC(C(=O)O)CC=C)(C)C"),
        ("Boc-phenol", "CC(OC(=O)OC1=CC=CC=C1)(C)C"),
        ("Boc-L-lysine", "CC(OC(N[C@H](C(=O)O)CCCCN)=O)(C)C"),
        ("Boc-Gly-Gly-OH", "CC(OC(NCC(=O)NCC(=O)O)=O)(C)C"),
        ("Cbz-4-piperidone", "O=C1CCN(CC1)C(=O)OCC1=CC=CC=C1"),
        ("Cbz-aniline", "O=C(OCC1=CC=CC=C1)NC1=CC=CC=C1"),
        ("Fmoc-methylamine", "CNC(=O)OCC1C2=CC=CC=C2C2=CC=CC=C12"),
        ("di-Boc-methylamine", "CN(C(=O)OC(C)(C)C)C(=O)OC(C)(C)C"),
        ("N-Boc-ethanolamine", "OCCNC(=O)OC(C)(C)C"),
    ]);
    for name in ["Boc-3-aminopiperidine", "Boc-amine"] {
        assert!(crate::apart::typed_name(name).is_err(), "{name}");
    }
}

/// "Thio" in front of an acid's usual name belongs to the acid where the group before it stands on
/// nitrogen or is none that sulfur could have; "2-methylthiobenzoic acid" is a sulfide.
#[test]
fn thio_before_the_usual_name_of_an_acid() {
    read_as(&[
        ("N-methylthioacetamide", "CNC(=S)C"),
        ("N,N-dimethylthioformamide", "CN(C=S)C"),
        ("N-(4-chlorophenyl)thioacetamide", "S=C(NC1=CC=C(Cl)C=C1)C"),
        ("trifluorothioacetic acid", "FC(C(=O)S)(F)F"),
        ("2-ethylthioisonicotinamide", "CCC1=NC=CC(=C1)C(=S)N"),
        ("2,2-dimethylthiopropionamide", "CC(C(=S)N)(C)C"),
        ("4-chlorothiobenzoic acid", "O=C(C1=CC=C(Cl)C=C1)S"),
        ("sodium 4-chlorothiobenzoate", "[Na+].O=C(C1=CC=C(Cl)C=C1)[S-]"),
        ("2-hydroxythioacetamide", "OCC(=S)N"),
        ("2-phenylthioacetamide", "S=C(N)CC1=CC=CC=C1"),
        ("chlorothioacetic acid", "ClCC(=O)S"),
        ("5-benzyl-3-phenylthiohydantoin", "S=C1NC(C(N1C1=CC=CC=C1)=O)CC1=CC=CC=C1"),
        ("thiopivalic acid", "CC(C(=O)S)(C)C"),
        ("S-methyl thiobutyrate", "CSC(=O)CCC"),
        ("O-methyl thionobenzoate", "COC(=S)C1=CC=CC=C1"),
        ("methyl thionoformate", "COC=S"),
        ("thionicotinamide", "S=C(C=1C=NC=CC=1)N"),
        ("thioacetanilide", "S=C(NC1=CC=CC=C1)C"),
        ("S-methyl thiocinnamate", "CSC(=O)/C=C/C1=CC=CC=C1"),
        ("N-methylthioglycolamide", "CNC(=O)CS"),
        ("thiosalicylanilide", "O=C(C1=C(S)C=CC=C1)NC1=CC=CC=C1"),
        ("2-methylthiobenzoic acid", "CSC1=C(C(=O)O)C=CC=C1"),
        ("methylthioacetic acid", "CSCC(=O)O"),
        ("2-methylthioacetamide", "CSCC(=O)N"),
        ("N-phenylthiosuccinimide", "O=C1N(SC2=CC=CC=C2)C(CC1)=O"),
        ("2-methylpseudothiourea", "CSC(=N)N"),
        ("2-methyl-1-phenyl-2-thiopseudourea", "CSC(=N)NC1=CC=CC=C1"),
    ]);
}

/// Two groups in one word before a carbamic acid or its kin are both on nitrogen.
#[test]
fn two_groups_before_a_carbamic_acid() {
    read_as(&[
        ("ethylmethylcarbamic chloride", "CCN(C)C(=O)Cl"),
        ("S-ethyl ethylmethylthiocarbamate", "CCN(C)C(=O)SCC"),
        ("potassium ethylmethyldithiocarbamate", "[K+].CCN(C)C(=S)[S-]"),
        ("zinc ethylphenyldithiocarbamate", "[Zn+2].CCN(C1=CC=CC=C1)C(=S)[S-].CCN(C1=CC=CC=C1)C(=S)[S-]"),
        ("zinc bis(ethylphenyldithiocarbamate)", "[Zn+2].CCN(C1=CC=CC=C1)C(=S)[S-].CCN(C1=CC=CC=C1)C(=S)[S-]"),
        ("S-ethyl cyclohexylethylthiocarbamate", "CCN(C1CCCCC1)C(=O)SCC"),
        ("ethylmethylcarbamimidic chloride", "CCN(C(=N)Cl)C"),
        ("ethylmethylnitramine", "CN([N+]([O-])=O)CC"),
        ("phenylmethylnitramine", "CN([N+]([O-])=O)C1=CC=CC=C1"),
        ("phenylmethylcarbamic chloride", "O=C(NCC1=CC=CC=C1)Cl"),
    ]);
}

/// The acids of two-bonded sulfur and selenium by their older names: chlorides, amides, esters.
#[test]
fn sulfenic_acids_and_their_kin() {
    read_as(&[
        ("benzenesulfenamide", "NSC1=CC=CC=C1"),
        ("N-phenylbenzenesulfenamide", "S(C1=CC=CC=C1)NC1=CC=CC=C1"),
        ("2-nitrobenzenesulfenyl chloride", "ClSC1=C([N+](=O)[O-])C=CC=C1"),
        ("trichloromethanesulfenyl chloride", "ClC(SCl)(Cl)Cl"),
        ("methyl benzenesulfenate", "COSC1=CC=CC=C1"),
        ("acetyl methanesulfenate", "CSOC(C)=O"),
        ("N-cyclohexyl-2-benzothiazolesulfenamide", "N(SC=1SC=2C=CC=CC=2N=1)C1CCCCC1"),
        ("N-tert-butyl-2-benzothiazolesulfenamide", "CC(NSC=1SC=2C=CC=CC=2N=1)(C)C"),
        ("N-cyclohexylidenemethanesulfenamide", "CSN=C1CCCCC1"),
        ("N,N-dimethylbenzeneselenenamide", "CN([Se]C1=CC=CC=C1)C"),
        ("benzeneselenenyl bromide", "Br[Se]C1=CC=CC=C1"),
        ("phenylselenyl chloride", "Cl[Se]C1=CC=CC=C1"),
        ("N-phenylselenophthalimide", "O=C1N([Se]C2=CC=CC=C2)C(=O)C=2C=CC=CC1=2"),
        ("N-(phenylselenyl)succinimide", "O=C1N([Se]C2=CC=CC=C2)C(CC1)=O"),
        ("2-(phenylselenyl)ethanol", "OCC[Se]C1=CC=CC=C1"),
        ("potassium selenoacetate", "[K+].O=C([Se-])C"),
        ("Se-methyl selenoacetate", "C[Se]C(=O)C"),
        ("selenobenzamide", "NC(C1=CC=CC=C1)=[Se]"),
        ("3-[(methyltelluro)seleno]propanoic acid", "C[Te][Se]CCC(=O)O"),
    ]);
}

/// Alkoxides with the metal's usual charge left unsaid, and substituted phenoxides.
#[test]
fn alkoxides_and_phenoxides() {
    read_as(&[
        ("titanium isopropoxide", "[Ti+4].CC(C)[O-].CC(C)[O-].CC(C)[O-].CC(C)[O-]"),
        ("tetraisopropyl titanate", "[Ti+4].CC(C)[O-].CC(C)[O-].CC(C)[O-].CC(C)[O-]"),
        ("tetrabutyl orthotitanate", "[Ti+4].CCCC[O-].CCCC[O-].CCCC[O-].CCCC[O-]"),
        ("titanium(IV) n-butoxide", "[Ti+4].CCCC[O-].CCCC[O-].CCCC[O-].CCCC[O-]"),
        ("tetraisopropoxytitanium(IV)", "[Ti+4].CC(C)[O-].CC(C)[O-].CC(C)[O-].CC(C)[O-]"),
        ("zirconium n-butoxide", "[Zr+4].CCCC[O-].CCCC[O-].CCCC[O-].CCCC[O-]"),
        ("aluminium tri-sec-butoxide", "[Al+3].CC([O-])CC.CC([O-])CC.CC([O-])CC"),
        ("niobium ethoxide", "[Nb+5].[O-]CC.[O-]CC.[O-]CC.[O-]CC.[O-]CC"),
        ("antimony ethoxide", "[Sb+3].[O-]CC.[O-]CC.[O-]CC"),
        ("vanadium(V) oxytriisopropoxide", "CC(O[V](=O)(OC(C)C)OC(C)C)C"),
        ("boron isopropoxide", "CC(OB(OC(C)C)OC(C)C)C"),
        ("silicon tetraethoxide", "CCO[Si](OCC)(OCC)OCC"),
        ("sodium 4-nitrophenoxide", "[Na+].[O-]C1=CC=C([N+](=O)[O-])C=C1"),
        ("sodium 2-methoxyethoxide", "[Na+].[O-]CCOC"),
        ("copper bis(4-chlorophenoxide)", "[Cu+2].[O-]C1=CC=C(Cl)C=C1.[O-]C1=CC=C(Cl)C=C1"),
        ("potassium trimethylsiloxide", "[K+].C[Si](C)(C)[O-]"),
        ("sodium 2-propoxide", "[Na+].CC(C)[O-]"),
        ("pentafluorophenoxide", "[O-]C1=C(F)C(F)=C(F)C(F)=C1F"),
    ]);
}

/// Acids of carbon on phosphorus and arsenic by the older words of these hydrides, and boryl groups.
#[test]
fn carbon_acids_on_phosphorus_and_boryl_groups() {
    read_as(&[
        ("phosphinecarboxylic acid", "PC(=O)O"),
        ("dimethylarsinecarboxamide", "C[As](C)C(=O)N"),
        ("phosphinecarbonyl chloride", "PC(=O)Cl"),
        ("N,N',P-trimethylphosphinedicarboxamide", "CP(C(=O)NC)C(=O)NC"),
        ("sodium dimethylphosphinecarbodithioate", "[Na+].CP(C)C(=S)[S-]"),
        ("methyl N,P,P-trimethylphosphinecarboximidate", "CP(C)C(OC)=NC"),
        ("diphenylphosphinecarboxaldehyde", "O=CP(C1=CC=CC=C1)C1=CC=CC=C1"),
        ("phosphinecarbonitrile", "PC#N"),
        ("4-(dihydroxyboryl)benzoic acid", "OB(C1=CC=C(C(=O)O)C=C1)O"),
        ("4-dihydroxyborylphenylalanine", "NC(C(=O)O)CC1=CC=C(B(O)O)C=C1"),
        ("2-(dimethylboryl)pyridine", "CB(C1=NC=CC=C1)C"),
        ("bis(dimethylboryl)amine", "CB(NB(C)C)C"),
        ("1-(dimesitylboryl)naphthalene", "CC1=C(B(C2=CC=CC=3C=CC=CC2=3)C2=C(C)C=C(C)C=C2C)C(=CC(=C1)C)C"),
        ("N-methylenedisilanamine", "[SiH3][SiH2]N=C"),
    ]);
}

/// Esters of a diol with half esters, and salts of half the acid.
#[test]
fn esters_of_a_diol_by_older_names() {
    read_as(&[
        ("ethylene bis(methyl fumarate)", "COC(/C=C/C(=O)OCCOC(=O)/C=C/C(=O)OC)=O"),
        ("dimethyl ethylene difumarate", "COC(=O)/C=C/C(=O)OCCOC(/C=C/C(=O)OC)=O"),
        ("trimethylene bis(methyl maleate)", "COC(/C=C\\C(=O)OCCCOC(=O)/C=C\\C(=O)OC)=O"),
        ("ethylene bis(hydrogen maleate)", "O=C(OCCOC(=O)/C=C\\C(=O)O)/C=C\\C(=O)O"),
        ("ethylene dicrotonate", "O=C(OCCOC(=O)/C=C/C)/C=C/C"),
        ("acetic acid, sodium salt (2:1)", "[Na+].CC(=O)O.CC(=O)[O-]"),
        ("hydrazine, sulfate (2:1)", "NN.NN.OS(=O)(=O)O"),
        ("acetic acid, zinc salt (2:1)", "[Zn+2].CC([O-])=O.CC([O-])=O"),
        ("thiodicarbonic dichloride", "O=C(Cl)SC(=O)Cl"),
        ("potassium citrate monobasic", "[K+].OC(CC(=O)[O-])(C(=O)O)CC(=O)O"),
        ("sodium citrate tribasic dihydrate", "[Na+].[Na+].[Na+].OC(CC(=O)[O-])(C(=O)[O-])CC(=O)[O-].O.O"),
    ]);
}

/// Silazanes and siloxanes that leave out the numbers of groups filling every place.
#[test]
fn chains_of_silicon_and_nitrogen() {
    read_as(&[
        ("heptamethyldisilazane", "C[Si](C)(C)N(C)[Si](C)(C)C"),
        ("N-methylhexamethyldisilazane", "C[Si](C)(C)N(C)[Si](C)(C)C"),
        ("tetramethyldisilazane", "C[SiH](C)N[SiH](C)C"),
        ("divinyltetramethyldisilazane", "C[Si](C=C)(C)N[Si](C=C)(C)C"),
        ("1,3-diphenyl-1,1,3,3-tetramethyldisilazane", "C[Si](C1=CC=CC=C1)(C)N[Si](C1=CC=CC=C1)(C)C"),
        ("octamethylcyclotetrasilazane", "C[Si]1(N[Si](N[Si](N[Si](N1)(C)C)(C)C)(C)C)C"),
        ("hexamethylcyclotrisilazane", "C[Si]1(N[Si](N[Si](N1)(C)C)(C)C)C"),
        ("1,3-disiloxanediol", "O[SiH2]O[SiH2]O"),
        ("1,1,3,3-tetramethyl-1,3-disiloxanediol", "O[Si](C)(C)O[Si](O)(C)C"),
        ("1,2-disilanediamine", "N[SiH2][SiH2]N"),
    ]);
}

/// Metallocenes by the words for their rings, bridged ones, and ring compounds of the metals of
/// groups 4 to 6.
#[test]
fn sandwich_compounds_by_other_words() {
    read_as(&[
        ("bis(cyclopentadienyl)titanium(IV) dichloride", "Cl[Ti]12345678(C9C4C3C2C91)(Cl)C1C5C6C7C81"),
        ("bis(cyclopentadienyl)zirconium chloride hydride", "Cl[Zr]12345678([H])(C9C1C2C3C94)C1C5C6C7C18"),
        ("zirconocene chloride hydride", "Cl[Zr]12345678([H])(C9C1C2C3C94)C1C5C6C7C18"),
        ("dimethyltitanocene", "C[Ti]12345678(C)(C9C1C2C3C94)C1C5C6C7C18"),
        ("zirconocene dimethyl", "C[Zr]12345678(C)(C9C1C2C3C94)C1C5C6C7C18"),
        ("bis(pentamethylcyclopentadienyl)zirconium dichloride", "Cl[Zr]12345678(Cl)(C9(C1(C)C2(C3(C94C)C)C)C)C1(C5(C)C6(C7(C18C)C)C)C"),
        ("cyclopentadienyltitanium trichloride", "Cl[Ti]1234(Cl)(Cl)C5C1C2C3C54"),
        ("molybdocene dichloride", "Cl[Mo]12345678(Cl)(C9C1C2C3C94)C1C5C6C7C18"),
        ("dichloridobis(η5-cyclopentadienyl)titanium(IV)", "Cl[Ti]12345678(Cl)(C9C1C2C3C94)C1C5C6C7C18"),
        ("tricarbonyl(η5-cyclopentadienyl)manganese(I)", "O#C[Mn]1234(C#O)(C#O)C5C1C2C3C54"),
        ("chloridobis(η⁵-cyclopentadienyl)titanium(III)", "Cl[Ti]12345678(C9C1C2C3C94)C1C5C6C7C18"),
        ("bis(η5-cyclopentadienyl)iron(II)", "C12C3C4C5C1[Fe]34521234C5C1C2C3C54"),
        ("bis(ethylcyclopentadienyl)iron", "CC[C-]1C=CC=C1.[Fe+2].CC[C-]1C=CC=C1"),
        ("dicyclopentadienylnickel", "C12C3C4C5C1[Ni]34521234C5C1C2C3C54"),
        ("iron bis(cyclopentadienide)", "C12C3C4C5C1[Fe]34521234C5C1C2C3C54"),
        ("biferrocenyl", "C=1[C-](C=CC=1)[C-]1C=CC=C1.[Fe+2].[CH-]1C=CC=C1.[Fe+2].[CH-]1C=CC=C1"),
        ("1,1''-biruthenocenyl", "C=1[C-](C=CC=1)[C-]1C=CC=C1.[Ru+2].[CH-]1C=CC=C1.[Ru+2].[CH-]1C=CC=C1"),
        ("[1]silaferrocenophane", "[SiH2]([C-]1C=CC=C1)[C-]1C=CC=C1.[Fe+2]"),
        ("1,1-dimethyl[1]silaferrocenophane", "C[Si](C)([C-]1C=CC=C1)[C-]1C=CC=C1.[Fe+2]"),
        ("1-phenyl[1]phosphaferrocenophane", "C1=C(C=CC=C1)P([C-]1C=CC=C1)[C-]1C=CC=C1.[Fe+2]"),
        ("1,1'-ferrocenediyldimethylsilane", "C[Si](C)([C-]1C=CC=C1)[C-]1C=CC=C1.[Fe+2]"),
        ("(1,1'-ferrocenediyl)phenylphosphine", "C1=C(P([C-]2C=CC=C2)[C-]2C=CC=C2)C=CC=C1.[Fe+2]"),
        ("dtbpf", "CC(P([C-]1C=CC=C1)C(C)(C)C)(C)C.[Fe+2].CC(P([C-]1C=CC=C1)C(C)(C)C)(C)C"),
    ]);
    for name in ["titanocene"] {
        assert!(crate::apart::typed_name(name).is_err(), "{name}");
    }
}

/// Single names of the trade, of the pharmacy and of the laboratory.
#[test]
fn names_of_the_trade_and_the_pharmacy() {
    read_as(&[
        ("trolnitrate", "O=[N+](OCCN(CCO[N+](=O)[O-])CCO[N+](=O)[O-])[O-]"),
        ("adefovir dipivoxil", "CC(C)(C)C(=O)OCOP(=O)(COCCN1C=NC2=C(N)N=CN=C12)OCOC(=O)C(C)(C)C"),
        ("TTC formazan", "N(C1=CC=CC=C1)=NC(C1=CC=CC=C1)=NNC1=CC=CC=C1"),
        ("MTT-formazan", "CC=1SC(N=NC(C2=CC=CC=C2)=NNC2=CC=CC=C2)=NC=1C"),
        ("isothiosemicarbazide", "NNC(=N)S"),
        ("allophanoyl chloride", "NC(=O)NC(=O)Cl"),
        ("silver diamine fluoride", "[NH3][Ag+][NH3].[F-]"),
        ("potassium chloroplatinite", "[K+].[K+].Cl[Pt-2](Cl)(Cl)Cl"),
        ("potassium argentocyanide", "[K+].N#C[Ag-]C#N"),
        ("phenylmercuric nitrate", "O=[N+]([O-])O[Hg]C1=CC=CC=C1"),
        ("m-xylylenediamine", "NCC1=CC(=CC=C1)CN"),
        ("trinitroglycerin", "O=[N+]([O-])OCC(CO[N+](=O)[O-])O[N+](=O)[O-]"),
        ("sodium peroxonitrite", "[Na+].[O-]ON=O"),
        ("ammonium hexafluorophosphate(1-)", "[NH4+].F[P-](F)(F)(F)(F)F"),
        ("тринитроглицерин", "O=[N+]([O-])OCC(CO[N+](=O)[O-])O[N+](=O)[O-]"),
        ("м-ксилилендиамин", "NCC1=CC(=CC=C1)CN"),
    ]);
}
