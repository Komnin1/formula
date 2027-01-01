//! Names of the acids of phosphorus, sulfur, arsenic, boron and silicon, of their derivatives, and
//! of ylides and onium ions, each from its structure and read back.

/// Each structure gets this name, and the name is read as this structure.
pub(crate) fn both(rows: &[(&str, &str)]) {
    let wrong: Vec<String> = rows
        .iter()
        .filter_map(|&(smi, want)| {
            let d = crate::formats::parse_smiles(smi).unwrap();
            let own = crate::names::structure_names(&d).0.unwrap_or_default();
            if own != want {
                return Some(format!("{smi}: {own}, not {want}"));
            }
            let Ok(back) = crate::names::typed_name(want) else { return Some(format!("{want} is not read")) };
            let (back_whole, whole) = (crate::formats::expand_labels(&back), crate::formats::expand_labels(&d));
            let same = crate::names::same_structure(&back_whole, &whole) && (!smi.contains("32P") || crate::names::same_labelled(&back_whole, &whole));
            (!same).then(|| format!("{want} is read as {}", crate::formats::write_smiles(&back)))
        })
        .collect();
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Each name, as papers and older books write it, is read as this structure.
pub(crate) fn read_as(rows: &[(&str, &str)]) {
    let wrong: Vec<String> = rows
        .iter()
        .filter_map(|&(name, smi)| {
            let Some(d) = crate::apart::typed_name(name).ok() else { return Some(format!("{name} is not read")) };
            let (back, want) = (crate::formats::expand_labels(&d), crate::formats::expand_labels(&crate::formats::parse_smiles(smi).unwrap()));
            let same = crate::names::same_structure(&back, &want) && (!smi.contains("[3") || crate::names::same_labelled(&back, &want));
            (!same).then(|| format!("{name} is read as {}", crate::formats::write_smiles(&d)))
        })
        .collect();
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Acids of phosphorus, sulfur, boron, silicon and arsenic with several of these atoms in a
/// row, their esters, ions, halides and amides (P-67.2).
#[test]
fn acids_with_several_centres() {
    both(&[
        ("CCOP(=O)(O)OP(=O)(O)O", "ethyl trihydrogen diphosphate"),
        ("CCOP(=O)(O)OP(=O)(O)OCC", "O¹,O³-diethyl dihydrogen diphosphate"),
        ("CCOP(=O)(OCC)OP(=O)(O)O", "O¹,O¹-diethyl dihydrogen diphosphate"),
        ("CCOP(=O)(OCC)OP(=O)(O)OCC", "triethyl hydrogen diphosphate"),
        ("CCOP(=O)(OCC)OP(=O)(OCC)OCC", "tetraethyl diphosphate"),
        ("CCOP(=O)(O)OP(=O)(O)OC", "O¹-ethyl O³-methyl dihydrogen diphosphate"),
        ("CCOP(=O)(OC)OP(=O)(O)O", "O¹-ethyl O¹-methyl dihydrogen diphosphate"),
        ("CCOP(=O)([O-])OP(=O)([O-])[O-]", "ethyl diphosphate"),
        ("CCOP(=O)([O-])OP(=O)([O-])O", "ethyl hydrogen diphosphate"),
        ("CCOP(=O)([O-])OP(=O)(O)O", "ethyl dihydrogen diphosphate"),
        ("CC(C)=CCOP(=O)([O-])OP(=O)([O-])[O-]", "3-methylbut-2-en-1-yl diphosphate"),
        ("CC(=C)CCOP(=O)(O)OP(=O)(O)O", "3-methylbut-3-en-1-yl trihydrogen diphosphate"),
        ("CCOP(=O)(O)OP(=O)(O)OP(=O)(O)O", "ethyl tetrahydrogen triphosphate"),
        ("OP(=O)(O)OP(=O)(OCC)OP(=O)(O)O", "O³-ethyl tetrahydrogen triphosphate"),
        ("CCOP(=O)(O)OP(=O)(O)OP(=O)(O)OCC", "O¹,O⁵-diethyl trihydrogen triphosphate"),
        ("CCOP(=O)([O-])OP(=O)([O-])OP(=O)([O-])[O-]", "ethyl triphosphate"),
        ("CCOP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)O", "ethyl pentahydrogen tetraphosphate"),
        ("c1ccccc1OP(=O)(O)OP(=O)(O)Oc1ccccc1", "O¹,O³-diphenyl dihydrogen diphosphate"),
        ("CCOP(=S)(OCC)OP(=S)(OCC)OCC", "O,O,O,O-tetraethyl 1,3-dithiodiphosphate"),
        ("CCOP(=S)(OCC)OP(=O)(OCC)OCC", "O,O,O,O-tetraethyl 1-thiodiphosphate"),
        ("CCOP(=O)(OCC)SP(=O)(OCC)OCC", "tetraethyl 2-thiodiphosphate"),
        ("CCOP(=O)(SCC)OP(=O)(OCC)OCC", "O,O,O,S-tetraethyl thiodiphosphate"),
        ("CCSP(=O)(O)OP(=O)(O)O", "S-ethyl trihydrogen thiodiphosphate"),
        ("CCOP(=S)(O)OP(=O)(O)O", "O¹-ethyl trihydrogen 1-thiodiphosphate"),
        ("CCOP(=O)(O)OP(=S)(O)O", "O³-ethyl trihydrogen 1-thiodiphosphate"),
        ("OP(=O)(O)SP(=O)(O)O", "2-thiodiphosphoric acid"),
        ("OP(=O)(O)OP(=O)(O)S", "1-thiodiphosphoric S¹-acid"),
        ("OP(=O)(O)OP(=S)(O)O", "1-thiodiphosphoric acid"),
        ("SP(=O)(O)OP(=O)(O)S", "1,3-dithiodiphosphoric S¹,S³-acid"),
        ("OP(=O)(O)NP(=O)(O)O", "2-imidodiphosphoric acid"),
        ("OP(=O)(O)N(C)P(=O)(O)O", "2-methyl-2-imidodiphosphoric acid"),
        ("OP(=O)(O)OOP(=O)(O)O", "2-peroxydiphosphoric acid"),
        ("OP(=N)(O)OP(=N)(O)O", "1,3-diimidodiphosphoric acid"),
        ("OP(=O)(N)OP(=O)(O)O", "amidodiphosphoric acid"),
        ("OP(=O)(NC)OP(=O)(O)O", "N-methylamidodiphosphoric acid"),
        ("NP(=O)(N)OP(=O)(N)N", "diphosphoric tetraamide"),
        ("CN(C)P(=O)(N(C)C)OP(=O)(N(C)C)N(C)C", "octamethyldiphosphoric tetraamide"),
        ("CNP(=O)(N)OP(=O)(N)N", "N¹-methyldiphosphoric tetraamide"),
        ("CNP(=O)(NC)OP(=O)(N)N", "N¹,N′¹-dimethyldiphosphoric tetraamide"),
        ("CNP(=O)(N)OP(=O)(N)NC", "N¹,N³-dimethyldiphosphoric tetraamide"),
        ("CN(C)P(=O)(N)OP(=O)(N)N", "N¹,N¹-dimethyldiphosphoric tetraamide"),
        ("ClP(=O)(Cl)OP(=O)(Cl)Cl", "diphosphoric tetrachloride"),
        ("ClP(=O)(Cl)SP(=O)(Cl)Cl", "2-thiodiphosphoric tetrachloride"),
        ("ClP(=S)(Cl)OP(=S)(Cl)Cl", "1,3-dithiodiphosphoric tetrachloride"),
        ("FP(=O)(F)OP(=O)(Cl)Cl", "diphosphoric 1,1-dichloride 3,3-difluoride"),
        ("ClP(=O)(O)OP(=O)(O)Cl", "1,3-dichlorodiphosphoric acid"),
        ("COP(=O)(Cl)OP(=O)(Cl)OC", "dimethyl 1,3-dichlorodiphosphate"),
        ("CP(=O)(O)OP(C)(=O)O", "dimethyldiphosphonic acid"),
        ("CP(=O)(O)O[PH](=O)O", "methyldiphosphonic acid"),
        ("CCP(=O)(O)OP(C)(=O)O", "1-ethyl-3-methyldiphosphonic acid"),
        ("CP(=O)(OCC)OP(C)(=O)OCC", "diethyl dimethyldiphosphonate"),
        ("CP(=O)(Cl)OP(C)(=O)Cl", "dimethyldiphosphonic dichloride"),
        ("CP(=O)(N)OP(C)(=O)N", "dimethyldiphosphonic diamide"),
        ("CP(=O)(O)P(C)(=O)O", "dimethylhypodiphosphonic acid"),
        ("COP(OC)P(OC)OC", "tetramethyl hypodiphosphite"),
        ("COP(=O)(OC)P(=O)(OC)OC", "tetramethyl hypodiphosphate"),
        ("COP(=S)(OC)P(=S)(OC)OC", "O,O,O,O-tetramethyl dithiohypodiphosphate"),
        ("COP(OC)OP(OC)OC", "tetramethyl diphosphite"),
        ("CCOP(OCC)OP(OCC)OCC", "tetraethyl diphosphite"),
        ("COS(=O)(=O)OS(=O)(=O)OC", "dimethyl disulfate"),
        ("CCOS(=O)(=O)OS(=O)(=O)O", "ethyl hydrogen disulfate"),
        ("CCOS(=O)(=O)OS(=O)(=O)[O-]", "ethyl disulfate"),
        ("CCOS(=O)(=O)OS(=O)(=O)OC", "ethyl methyl disulfate"),
        ("CCCSS(=O)(=O)OS(=O)(=O)OC", "O-methyl S-propyl thiodisulfate"),
        ("CCOS(=O)(=O)SS(=O)(=O)OCC", "diethyl 2-thiodisulfate"),
        ("CCOS(=O)(=O)NS(=O)(=O)OCC", "diethyl 2-imidodisulfate"),
        ("CCOS(=O)(=O)N(C)S(=O)(=O)OCC", "diethyl 2-methyl-2-imidodisulfate"),
        ("CCOS(=O)(=O)OOS(=O)(=O)OCC", "diethyl 2-peroxydisulfate"),
        ("CCOS(=O)(=O)SSS(=O)(=O)OCC", "diethyl 2-(dithioperoxy)disulfate"),
        ("CCOS(=O)(=O)OS(=O)(=O)OS(=O)(=O)OCC", "diethyl trisulfate"),
        ("ClS(=O)(=O)OS(=O)(=O)Cl", "disulfuric dichloride"),
        ("FS(=O)(=O)OS(=O)(=O)F", "disulfuric difluoride"),
        ("FS(=O)(=O)OS(=O)(=O)Cl", "disulfuric 1-chloride 3-fluoride"),
        ("NS(=O)(=O)OS(=O)(=O)N", "disulfuric diamide"),
        ("CN(C)S(=O)(=O)OS(=O)(=O)N(C)C", "tetramethyldisulfuric diamide"),
        ("NS(=O)(=O)NS(=O)(=O)N", "2-imidodisulfuric diamide"),
        ("CCOS(=O)S(=O)OCC", "diethyl dithionite"),
        ("CCOS(=O)(=O)S(=O)(=O)OCC", "diethyl dithionate"),
        ("COB(OC)B(OC)OC", "tetramethyl hypodiborate"),
        ("COB(OC)OB(OC)OC", "tetramethyl diborate"),
        ("OB(O)B(O)O", "hypodiboric acid"),
        ("OB(O)OB(O)O", "diboric acid"),
        ("CB(O)OB(C)O", "dimethyldiboronic acid"),
        ("CB(OC)OB(C)OC", "dimethyl dimethyldiboronate"),
        ("CO[Si](OC)(OC)O[Si](OC)(OC)OC", "hexamethyl disilicate"),
        ("CCO[Si](OCC)(OCC)O[Si](OCC)(OCC)O[Si](OCC)(OCC)OCC", "octaethyl trisilicate"),
        ("O[Si](O)(O)O[Si](O)(O)O", "disilicic acid"),
        ("C[As](=O)(O)O[As](C)(=O)O", "dimethyldiarsonic acid"),
        ("O[As](=O)(O)O[As](=O)(O)O", "diarsoric acid"),
        ("CO[As](OC)O[As](OC)OC", "tetramethyl diarsorite"),
        ("FC(F)(F)COP(=O)(O)OP(=O)(O)O", "2,2,2-trifluoroethyl trihydrogen diphosphate"),
        ("OCCOP(=O)(O)OP(=O)(O)O", "2-hydroxyethyl trihydrogen diphosphate"),
        ("NCCOP(=O)(O)OP(=O)(O)O", "2-aminoethyl trihydrogen diphosphate"),
        ("C[N+](C)(C)CCOP(=O)([O-])OP(=O)(O)O", "2-(trimethylazaniumyl)ethyl dihydrogen diphosphate"),
        ("Clc1ccc(OP(=O)([O-])OP(=O)([O-])[O-])cc1", "4-chlorophenyl diphosphate"),
        ("C[C@H](O)COP(=O)(O)OP(=O)(O)O", "(2S)-2-hydroxypropyl trihydrogen diphosphate"),
        ("CC/C(C)=C/COP(=O)(O)OP(=O)(O)O", "(2E)-3-methylpent-2-en-1-yl trihydrogen diphosphate"),
        ("N#CP(Br)P(Br)Br", "cyanohypodiphosphorous tribromide"),
        ("CSPPSC", "dimethyl dithiohypodiphosphonite"),
        ("COPPOC", "dimethyl hypodiphosphonite"),
        ("COPPO", "methyl hydrogen hypodiphosphonite"),
        ("CSPPO", "S-methyl hydrogen thiohypodiphosphonite"),
        ("CCSPPOC", "S-ethyl O-methyl thiohypodiphosphonite"),
        ("OP(O)OP(O)O", "diphosphorous acid"),
        ("[O-]P(=O)([O-])OP(=O)([O-])[O-]", "diphosphate"),
        ("[O-]P(=O)([O-])OP(=O)([O-])O", "hydrogen diphosphate"),
        ("OP(=O)([O-])OP(=O)([O-])O", "dihydrogen diphosphate"),
        ("OS(=O)(=O)SSS(=O)(=O)O", "2-(dithioperoxy)disulfuric acid"),
        ("OS(=O)(=O)OOS(=O)(=O)O", "2-peroxydisulfuric acid"),
        ("CCOP(=O)(NC)OP(=O)(O)O", "O³-ethyl dihydrogen N-methyl-3-amidodiphosphate"),
        ("O=P(O)(O)NP(=O)(O)OCC", "ethyl trihydrogen 2-imidodiphosphate"),
        ("CCOP(=O)(O)NP(=O)(O)OP(=O)(O)O", "O¹-ethyl tetrahydrogen 2-imidotriphosphate"),
        ("CCOP(=O)(O)OP(=O)(O)NP(=O)(O)O", "O⁵-ethyl tetrahydrogen 2-imidotriphosphate"),
        ("CCOP(=O)(O)OP(=O)(O)OP(=O)(O)NC", "O¹-ethyl trihydrogen N-methyl-5-amidotriphosphate"),
    ]);
}

/// Their salts.
#[test]
fn salts_of_such_acids() {
    both(&[
        ("[Na+].[Na+].OP(=O)([O-])OP(=O)([O-])O", "disodium dihydrogen diphosphate"),
        ("[Na+].[Na+].[Na+].[Na+].[O-]P(=O)([O-])OP(=O)([O-])[O-]", "tetrasodium diphosphate"),
        ("[Na+].[Na+].[Na+].[Na+].[Na+].[O-]P(=O)([O-])OP(=O)([O-])OP(=O)([O-])[O-]", "pentasodium triphosphate"),
        ("[Na+].[Na+].[Na+].CC(C)=CCOP(=O)([O-])OP(=O)([O-])[O-]", "trisodium 3-methylbut-2-en-1-yl diphosphate"),
        ("[Na+].[Na+].CC(C)=CCOP(=O)([O-])OP(=O)([O-])O", "disodium 3-methylbut-2-en-1-yl hydrogen diphosphate"),
        ("[Na+].COP(=O)(OC)OP(=O)(OC)[O-]", "sodium trimethyl diphosphate"),
        ("[Na+].CCN=S(S([O-])=N)[O-].[Na+]", "disodium N-ethyl-1,2-diimidodithionite"),
        ("[Na+].OS(=O)(=O)SSS(=O)(=O)[O-]", "sodium hydrogen 2-(dithioperoxy)disulfate"),
        ("[K+].[K+].[O-]S(=O)(=O)OOS(=O)(=O)[O-]", "dipotassium 2-peroxydisulfate"),
        ("[K+].[K+].[O-]S(=O)(=O)OS(=O)(=O)[O-]", "dipotassium disulfate"),
        ("[Na+].[Na+].[O-]S(=O)S(=O)[O-]", "disodium dithionite"),
        ("[NH4+].[NH4+].[NH4+].[NH4+].[O-]P(=O)([O-])OP(=O)([O-])[O-]", "tetraammonium diphosphate"),
        ("[Li+].[Li+].[Li+].CCOP(=O)([O-])OP(=O)([O-])[O-]", "trilithium ethyl diphosphate"),
        ("[Na+].[Na+].[Na+].[O-]P(=O)([O-])NP(=O)([O-])O", "trisodium hydrogen 2-imidodiphosphate"),
        ("[Na+].CCP(=O)([O-])OP(=O)(O)CC", "sodium hydrogen diethyldiphosphonate"),
    ]);
}

/// Unlike acids joined by oxygen, sulfur or nitrogen, and anhydrides with a carbon acid
/// (P-67.3, P-65.7).
#[test]
fn unlike_acids_joined() {
    both(&[
        ("CCC(=O)OP(=O)(O)O", "(propanoyloxy)phosphonic acid"),
        ("CC(=O)OP(=O)(O)OC", "methyl hydrogen (acetyloxy)phosphonate"),
        ("CC(=O)OP(=O)(OC)OC", "dimethyl (acetyloxy)phosphonate"),
        ("CC(=O)OP(=O)(O)OP(=O)(O)O", "{[(acetyloxy)(hydroxy)phosphoryl]oxy}phosphonic acid"),
        ("CC(=O)OP(=O)(OC(C)=O)OC(C)=O", "acetic phosphoric trianhydride"),
        ("CCC(=O)OB(OC(=O)CC)OC(=O)CC", "boric propanoic trianhydride"),
        ("CCC(=O)OP(=O)(OC(=O)CC)P(=O)(OC(=O)CC)OC(=O)CC", "hypodiphosphoric tetrapropanoic tetraanhydride"),
        ("CC(=O)OS(=O)S(=O)OC(=O)c1ccccc1", "acetic benzoic dithionous dianhydride"),
        ("CC(=O)OS(=O)(=O)O", "acetic sulfuric monoanhydride"),
        ("CC(=O)OS(=O)(=O)OC(C)=O", "acetic sulfuric dianhydride"),
        ("O[Se](=O)(=O)OS(=O)(=O)O", "selenic sulfuric anhydride"),
        ("OB(O)OP(=O)(O)O", "(boronooxy)phosphonic acid"),
        ("OS(=O)(=O)OP(=O)(O)O", "(sulfooxy)phosphonic acid"),
        ("O[As](=O)(O)OP(=O)(O)O", "(arsonooxy)phosphonic acid"),
        ("O[As](=O)(O)SP(=O)(O)O", "(arsonosulfanyl)phosphonic acid"),
        ("CP(=O)(O)OP(=O)(O)O", "{[hydroxy(methylphosphonoyl)]oxy}phosphonic acid"),
        ("CP(C)(=O)OP(=O)(O)O", "[(dimethylphosphinoyl)oxy]phosphonic acid"),
        ("CP(=O)(OC)OP(=O)(OC)OC", "dimethyl {[methoxy(methylphosphonoyl)]oxy}phosphonate"),
        ("CP(C)(=O)OP(=O)(OC)OC", "dimethyl [(dimethylphosphinoyl)oxy]phosphonate"),
        ("CS(=O)(=O)OP(=O)(O)O", "[(methanesulfonyl)oxy]phosphonic acid"),
        ("CS(=O)(=O)OP(=O)(OC)OC", "dimethyl [(methanesulfonyl)oxy]phosphonate"),
        ("OP(O)OP(=O)(O)O", "[(dihydroxyphosphanyl)oxy]phosphonic acid"),
        ("NP(O)OP(N)(=O)O", "P-{[amino(hydroxy)phosphanyl]oxy}phosphonamidic acid"),
        ("NP(N)OP(N)(N)=O", "phosphorodiamidic phosphorodiamidous anhydride"),
        ("OP(O)P(=O)(O)O", "(dihydroxyphosphanyl)phosphonic acid"),
        ("O=[PH](O)P(O)O", "(hydroxyphosphonoyl)phosphonous acid"),
        ("CCP(CC)P(O)P(CC)CC", "bis(diethylphosphanyl)phosphinous acid"),
        ("O=[PH](O)NP(=O)(O)O", "N-phosphonophosphonamidic acid"),
        ("COB(O)OP(=O)(O)OCC", "ethyl hydrogen {[hydroxy(methoxy)boranyl]oxy}phosphonate"),
        ("CCOP(=O)(OCC)OB(O)O", "[(diethoxyphosphoryl)oxy]boronic acid"),
        ("COP(=O)(OC)O[PH](=O)OC", "dimethyl [(methoxyphosphonoyl)oxy]phosphonate"),
        ("CCOS(=O)(=O)OP(=O)(O)O", "[(ethoxysulfonyl)oxy]phosphonic acid"),
        ("Nc1ncnc2c1ncn2C1OC(COP(=O)(O)OS(=O)(=O)O)C(O)C1O", "[5-(6-amino-9H-purin-9-yl)-3,4-dihydroxyoxolan-2-yl]methyl hydrogen (sulfooxy)phosphonate"),
        ("CP(C)(=O)OP(Cl)(Cl)=O", "dimethylphosphinic phosphorodichloridic anhydride"),
        ("CCOP(=O)(OCC)OC(=O)c1ccccc1", "diethyl (benzoyloxy)phosphonate"),
        ("OB(O)OC(=O)C", "(acetyloxy)boronic acid"),
        ("POC(=O)CC", "phosphinous propanoic anhydride"),
        ("CCC(=O)OP(CC)CC", "diethylphosphinous propanoic anhydride"),
        ("CC(=O)OP(=O)(C)OC(C)=O", "diacetic methylphosphonic dianhydride"),
        ("CC(=O)OP(=O)(O)OC(C)=O", "bis(acetyloxy)phosphinic acid"),
        ("CCOP(=O)(O)OC(=O)[C@@H](N)C(C)C", "ethyl hydrogen {[(2S)-2-amino-3-methylbutanoyl]oxy}phosphonate"),
        ("O=C(OP(=O)([O-])Oc1cccc2ccccc12)c1ccccc1", "naphthalen-1-yl (benzoyloxy)phosphonate"),
        ("CC(=O)OP(=O)(OC(C)=O)OC", "methyl bis(acetyloxy)phosphinate"),
        ("CP(C)(=S)OP(C)(C)=S", "dimethylphosphinothioic anhydride"),
        ("CCB(CC)OOB(CC)CC", "diethylborinic peroxyanhydride"),
        ("O=[PH](O)OP(=O)(O)O", "[(hydroxyphosphonoyl)oxy]phosphonic acid"),
        ("CP(C)OP(C)C", "tetramethyldiphosphoxane"),
        ("CCB(CC)OB(CC)CC", "tetraethyldiboroxane"),
        ("CB(C)OP(C)C", "dimethylborinic dimethylphosphinous anhydride"),
        ("CC(=O)OP(=O)(O)OS(=O)(=O)O", "(acetyloxy)(sulfooxy)phosphinic acid"),
        ("CCOC(=O)[C@H](C)NP(=O)(Cl)c1ccccc1", "ethyl (2S)-2-[(phenylphosphonochloridoyl)amino]propanoate"),
        ("OB(O)SP(=O)(O)O", "(boronosulfanyl)phosphonic acid"),
        ("OP(O)SP(=O)(O)O", "[(dihydroxyphosphanyl)sulfanyl]phosphonic acid"),
        ("OB(O)OCC(=O)O", "(boronooxy)acetic acid"),
        ("O[As](=O)(O)OCC(=O)O", "(arsonooxy)acetic acid"),
        ("O[As](=O)(O)SP(=O)(C)O", "(arsonosulfanyl)(methyl)phosphinic acid"),
        ("O[As](=O)(O)NCC(=O)O", "(arsonoamino)acetic acid"),
        ("OB(O)NCC(=O)O", "(boronoamino)acetic acid"),
        ("OB(O)SCC(=O)O", "(boronosulfanyl)acetic acid"),
        ("CC(=O)OP(=O)(O)OP(=O)(O)OP(=O)(O)O", "{[3-(acetyloxy)-1,3-dihydroxy-1,3-dioxo-1λ⁵,3λ⁵-diphosphoxan-1-yl]oxy}phosphonic acid"),
    ]);
}

/// Acids with one such atom: which atom has the hydrogen, what stands in place of an oxygen
/// atom, half esters, and rings joined by their nitrogen atom (P-67.1).
#[test]
fn acids_with_one_centre() {
    both(&[
        ("CCP(=S)(O)O", "ethylphosphonothioic O,O-acid"),
        ("CCP(=O)(O)S", "ethylphosphonothioic S-acid"),
        ("CCP(=O)(S)S", "ethylphosphonodithioic S,S-acid"),
        ("CCP(=S)(O)S", "ethylphosphonodithioic S-acid"),
        ("CCP(=S)(S)S", "ethylphosphonotrithioic acid"),
        ("CCCP(=[Se])(O)O", "propylphosphonoselenoic O,O-acid"),
        ("CCCP(=O)(O)[SeH]", "propylphosphonoselenoic Se-acid"),
        ("OP(=S)(O)O", "phosphorothioic O,O,O-acid"),
        ("OP(=O)(O)S", "phosphorothioic S-acid"),
        ("OP(=O)(S)S", "phosphorodithioic S,S-acid"),
        ("OP(=S)(S)O", "phosphorodithioic S-acid"),
        ("SP(=S)(S)S", "phosphorotetrathioic acid"),
        ("CP(C)(=S)O", "dimethylphosphinothioic O-acid"),
        ("CP(C)(=O)S", "dimethylphosphinothioic S-acid"),
        ("CP(C)(=S)S", "dimethylphosphinodithioic acid"),
        ("CCP(=N)(O)S", "P-ethylphosphonimidothioic acid"),
        ("CCB(O)S", "ethylboronothioic acid"),
        ("CP(O)S", "methylphosphonothious acid"),
        ("OB(O)S", "borothioic acid"),
        ("C[As](=S)(O)O", "methylarsonothioic O,O-acid"),
        ("C[As](C)(=O)S", "dimethylarsinothioic S-acid"),
        ("CP(=O)(S)Cl", "methylphosphonochloridothioic S-acid"),
        ("CNP(=O)(S)c1ccccc1", "N-methyl-P-phenylphosphonamidothioic S-acid"),
        ("CCNP(=S)(O)c1ccccc1", "N-ethyl-P-phenylphosphonamidothioic O-acid"),
        ("OP(=S)(O)N", "phosphoramidothioic O,O-acid"),
        ("OP(=O)(S)N", "phosphoramidothioic S-acid"),
        ("OS(=O)(=O)N=C=O", "sulfurisocyanatidic acid"),
        ("OS(=O)(=O)SC#N", "sulfuro(thiocyanatidic) acid"),
        ("CCN(CC)P(=O)(N=C=S)S", "N,N-diethylphosphoramid(isothiocyanatido)thioic S-acid"),
        ("CN(C)P(=O)(N=C=S)O", "N,N-dimethylphosphoramid(isothiocyanatidic) acid"),
        ("CCN(CC)P(=Nc1ccccc1)(SC#N)O", "N,N-diethyl-N′-phenylphosphoramidimido(thiocyanatidic) acid"),
        ("COP(=O)(N=C=S)N(C)C", "methyl N,N-dimethylphosphoramid(isothiocyanatidate)"),
        ("CCOP(=O)(N=C=O)N(CC)CC", "ethyl N,N-diethylphosphoramidisocyanatidate"),
        ("CP(=O)(O)N=C=S", "methylphosphon(isothiocyanatidic) acid"),
        ("CP(=O)(N=C=S)N=C=S", "methylphosphonic diisothiocyanate"),
        ("CP(=O)(SC#N)O", "methylphosphono(thiocyanatidic) acid"),
        ("CCP(=O)(OC#N)O", "ethylphosphonocyanatidic acid"),
        ("CC(=O)SP(=O)(O)O", "(acetylsulfanyl)phosphonic acid"),
        ("CP(C)(=O)OP(=O)(N(C)C)N(C)C", "dimethylphosphinic N,N,N′,N′-tetramethylphosphorodiamidic anhydride"),
        ("CP(C)(=O)OC(C)=O", "acetic dimethylphosphinic anhydride"),
        ("CP(=O)(OC#N)C", "cyanic dimethylphosphinic anhydride"),
        ("CCOP(#N)c1ccc(cc1)S(=O)(=O)O", "4-(ethoxyphosphoronitridoyl)benzene-1-sulfonic acid"),
        ("COB(O)c1ccccc1", "methyl hydrogen phenylboronate"),
        ("COP(O)C", "methyl hydrogen methylphosphonite"),
        ("CCOP(=O)(O)N1CCOCC1", "ethyl hydrogen (morpholin-4-yl)phosphonate"),
        ("CCCSB(O)OC", "O-methyl S-propyl hydrogen borothioate"),
        ("COB(O)O", "methyl dihydrogen borate"),
        ("COB(OC)O", "dimethyl hydrogen borate"),
        ("COP(O)O", "methyl dihydrogen phosphite"),
        ("COP(O)OC", "dimethyl hydrogen phosphite"),
        ("C[As](=O)(O)OC", "methyl hydrogen methylarsonate"),
        ("C[As](O)OC", "methyl hydrogen methylarsonite"),
        ("COP(=O)(O)N(C)C", "methyl hydrogen N,N-dimethylphosphoramidate"),
        ("COP(=O)(O)Cl", "methyl hydrogen phosphorochloridate"),
        ("COP(=N)(O)C", "methyl hydrogen P-methylphosphonimidate"),
        ("COP(=O)(S)C", "O-methyl S-hydrogen methylphosphonothioate"),
        ("CSP(=O)(O)C", "S-methyl hydrogen methylphosphonothioate"),
        ("CO[Si](O)(O)O", "methyl trihydrogen silicate"),
        ("CCS[Si](SCC)(SCC)OC", "S,S,S-triethyl O-methyl trithiosilicate"),
        ("CS[Si](SC)(SC)SC", "tetramethyl tetrathiosilicate"),
        ("COS(=O)Cl", "methyl sulfurochloridite"),
        ("COS(=O)N(C)C", "methyl N,N-dimethylsulfuramidite"),
        ("COS(=O)N=C=S", "methyl sulfur(isothiocyanatidite)"),
        ("CCOP(=O)(OCC)N1CCOCC1", "diethyl (morpholin-4-yl)phosphonate"),
        ("OP(=O)(O)N1CCOCC1", "(morpholin-4-yl)phosphonic acid"),
        ("CCOP(=S)(OCC)N1CCOCC1", "O,O-diethyl (morpholin-4-yl)phosphonothioate"),
        ("COB(OC)N1CCOCC1", "dimethyl (morpholin-4-yl)boronate"),
        ("OB(O)N1CCOCC1", "(morpholin-4-yl)boronic acid"),
        ("COP(OC)N1CCOCC1", "dimethyl (morpholin-4-yl)phosphonite"),
        ("OP(=O)(N1CCOCC1)N1CCOCC1", "di(morpholin-4-yl)phosphinic acid"),
        ("ClP(=O)(Cl)N1CCOCC1", "(morpholin-4-yl)phosphonic dichloride"),
        ("NP(=O)(N)N1CCOCC1", "P-(morpholin-4-yl)phosphonic diamide"),
        ("ClP(Cl)N1CCOCC1", "(morpholin-4-yl)phosphonous dichloride"),
        ("OP(O)N1CCOCC1", "(morpholin-4-yl)phosphonous acid"),
        ("CN(C)P(=O)(OCC)N1CCOCC1", "ethyl N,N-dimethyl-P-(morpholin-4-yl)phosphonamidate"),
        ("OP(=O)(Cl)N1CCCCC1", "(piperidin-1-yl)phosphonochloridic acid"),
    ]);
}

/// Their acyl groups as prefixes (P-67.1.4).
#[test]
fn acyl_groups_of_such_acids() {
    both(&[
        ("OC(=O)CC[As](=O)(C)C", "3-(dimethylarsinoyl)propanoic acid"),
        ("OC(=O)CC[As](=O)(OC)OC", "3-(dimethoxyarsoryl)propanoic acid"),
        ("OC(=O)CC[As](=O)(O)O", "3-arsonopropanoic acid"),
        ("OC(=O)CC[AsH](=O)O", "3-(hydroxyarsonoyl)propanoic acid"),
        ("OC(=O)CC[Sb](=O)(C)C", "3-(dimethylstibinoyl)propanoic acid"),
        ("OC(=O)CC[PH](=O)O", "3-(hydroxyphosphonoyl)propanoic acid"),
        ("OC(=O)CC[PH](=O)OC", "3-(methoxyphosphonoyl)propanoic acid"),
        ("OC(=O)CC[PH](=O)C", "3-(methylphosphinoyl)propanoic acid"),
        ("OC(=O)CC[PH2]=O", "3-phosphinoylpropanoic acid"),
        ("OC(=O)CCP(=O)(C)c1ccccc1", "3-[methyl(phenyl)phosphinoyl]propanoic acid"),
        ("OC(=O)CCP(=N)(C)C", "3-(P,P-dimethylphosphinimidoyl)propanoic acid"),
        ("OC(=O)CCP(=N)(OC)OC", "3-(dimethoxyphosphorimidoyl)propanoic acid"),
        ("OC(=O)CCP(=NC)(OC)OC", "3-[dimethoxy(N-methylphosphorimidoyl)]propanoic acid"),
        ("OC(=O)CCP(=O)(N(C)C)N(C)C", "3-(N,N,N′,N′-tetramethylphosphorodiamidoyl)propanoic acid"),
        ("OC(=O)CCP(=O)(N(C)C)OC", "3-[methoxy(N,N-dimethylphosphoramidoyl)]propanoic acid"),
        ("OC(=O)CCP(=O)(N)N", "3-phosphorodiamidoylpropanoic acid"),
        ("OC(=O)CCP(=O)(N)O", "3-(hydroxyphosphoramidoyl)propanoic acid"),
        ("OC(=O)CCP(=O)(NC)O", "3-[hydroxy(N-methylphosphoramidoyl)]propanoic acid"),
        ("OC(=O)CCP(=O)(NC)C", "3-(N,P-dimethylphosphonamidoyl)propanoic acid"),
        ("OC(=O)CCP(=O)(N)C", "3-(P-methylphosphonamidoyl)propanoic acid"),
        ("OC(=O)CCP(=O)(N1CCOCC1)c1ccccc1", "3-[(morpholin-4-yl)(phenyl)phosphinoyl]propanoic acid"),
        ("OC(=O)CCP(=O)(N1CCOCC1)OC", "3-{methoxy[(morpholin-4-yl)phosphonoyl]}propanoic acid"),
        ("OC(=O)CCP(=S)(S)C", "3-[sulfanyl(methylphosphonothioyl)]propanoic acid"),
        ("OC(=O)CCP(=S)(OC)C", "3-[methoxy(methylphosphonothioyl)]propanoic acid"),
        ("OC(=O)CCP(=O)(SC)SC", "3-[bis(methylsulfanyl)phosphoryl]propanoic acid"),
        ("OC(=O)CCP(=O)(SC)C", "3-[(methylsulfanyl)(methylphosphonoyl)]propanoic acid"),
        ("OC(=O)CCP(=O)(OC)Cl", "3-(methoxyphosphorochloridoyl)propanoic acid"),
        ("OC(=O)CCP(=O)(C)Cl", "3-(methylphosphonochloridoyl)propanoic acid"),
        ("OC(=O)CCP(=O)(Cl)Cl", "3-phosphorodichloridoylpropanoic acid"),
        ("OC(=O)CCP(=S)(Cl)Cl", "3-phosphorodichloridothioylpropanoic acid"),
        ("OC(=O)c1ccc(cc1)P(=S)(C)c1ccc(cc1)C(=O)O", "4,4′-(methylphosphonothioyl)dibenzoic acid"),
        ("OC(=O)c1ccc(cc1)P(=O)(C)c1ccc(cc1)C(=O)O", "4,4′-(methylphosphonoyl)dibenzoic acid"),
        ("OC(=O)c1ccc(cc1)P(=O)c1ccc(cc1)C(=O)O", "4,4′-phosphonoyldibenzoic acid"),
        ("OC(=O)c1cccc(c1)P(=O)(O)c1cccc(c1)C(=O)O", "3,3′-(hydroxyphosphoryl)dibenzoic acid"),
        ("OC(=O)CC[As](=S)(OC)C", "3-[methoxy(methylarsonothioyl)]propanoic acid"),
        ("OC(=O)CCOP(=O)(C)O", "3-{[hydroxy(methylphosphonoyl)]oxy}propanoic acid"),
        ("OC(=O)CCOP(=O)(C)OCC", "3-{[ethoxy(methylphosphonoyl)]oxy}propanoic acid"),
        ("OC(=O)CCNP(=O)(C)OCC", "3-{[ethoxy(methylphosphonoyl)]amino}propanoic acid"),
        ("OC(=O)CCSP(=O)(C)OCC", "3-{[ethoxy(methylphosphonoyl)]sulfanyl}propanoic acid"),
        ("[O-]C(=O)CCP(=O)([O-])C", "3-[oxido(methylphosphonoyl)]propanoate"),
        ("OC(=O)CCP(=O)(OCc1ccccc1)c1ccccc1", "3-[(benzyloxy)(phenylphosphonoyl)]propanoic acid"),
        ("OC(=O)CCP(=O)(OCC(C)O)CC(C)O", "3-{(2-hydroxypropoxy)[(2-hydroxypropyl)phosphonoyl]}propanoic acid"),
        ("OC(=O)CCP(=O)(OC)OC", "3-(dimethoxyphosphoryl)propanoic acid"),
        ("OC(=O)CCP(=O)(OC)O", "3-[hydroxy(methoxy)phosphoryl]propanoic acid"),
        ("OC(=O)CCP(=O)(O)O", "3-phosphonopropanoic acid"),
        ("OC(=O)CC[Sb](=O)(O)O", "3-stibonopropanoic acid"),
    ]);
}

/// Phosphanones and their like stand in the class of the ketones (P-41, P-64.4).
#[test]
fn heterones_come_before_alcohols_and_amines() {
    both(&[
        ("CP(C)(=O)CO", "(hydroxymethyl)di(methyl)-λ⁵-phosphanone"),
        ("CP(C)(=O)CCO", "(2-hydroxyethyl)di(methyl)-λ⁵-phosphanone"),
        ("OCP(=O)(c1ccccc1)c1ccccc1", "(hydroxymethyl)di(phenyl)-λ⁵-phosphanone"),
        ("Nc1ccccc1P(=O)(c1ccccc1)c1ccccc1", "(2-aminophenyl)di(phenyl)-λ⁵-phosphanone"),
        ("Oc1ccccc1P(=O)(c1ccccc1)c1ccccc1", "(2-hydroxyphenyl)di(phenyl)-λ⁵-phosphanone"),
        ("CP(C)(=S)CO", "(hydroxymethyl)di(methyl)-λ⁵-phosphanethione"),
        ("CP(C)(=[Se])CCO", "(2-hydroxyethyl)di(methyl)-λ⁵-phosphaneselone"),
        ("CC(=O)CP(=O)(c1ccccc1)c1ccccc1", "(2-oxopropyl)di(phenyl)-λ⁵-phosphanone"),
        ("O=C1CCCCC1P(=O)(C)C", "dimethyl(2-oxocyclohexyl)-λ⁵-phosphanone"),
        ("CC(=O)CC(=O)CP(=O)(C)C", "1-(dimethylphosphinoyl)pentane-2,4-dione"),
        ("O=C1CCCN1CP(C)(C)=O", "1-[(dimethylphosphinoyl)methyl]pyrrolidin-2-one"),
        ("O=C1OCCC1P(C)(C)=O", "dimethyl(2-oxooxolan-3-yl)-λ⁵-phosphanone"),
        ("C[As](C)(=O)CO", "(hydroxymethyl)di(methyl)-λ⁵-arsanone"),
        ("CP(=O)CO", "(hydroxymethyl)(methyl)-λ⁵-phosphanone"),
        ("COS(=O)(=O)OCP(C)(C)=O", "(dimethylphosphinoyl)methyl methyl sulfate"),
        ("CP(C)(=O)CN=P(C)(C)C", "dimethyl{[(trimethyl-λ⁵-phosphanylidene)amino]methyl}-λ⁵-phosphanone"),
        ("CP(C)(=O)C[Si](C)(C)N", "{[aminodi(methyl)silyl]methyl}di(methyl)-λ⁵-phosphanone"),
        ("CP(C)(=O)COO", "(hydroperoxymethyl)di(methyl)-λ⁵-phosphanone"),
        ("CP(C)(=O)CNO", "[(hydroxyamino)methyl]di(methyl)-λ⁵-phosphanone"),
        ("CP(C)(=O)c1ccc(S)cc1", "dimethyl(4-sulfanylphenyl)-λ⁵-phosphanone"),
        ("CP(C)(=O)CC(=O)O", "(dimethylphosphinoyl)acetic acid"),
        ("CP(C)(=O)CC#N", "(dimethylphosphinoyl)acetonitrile"),
        ("CP(C)(=O)CC=O", "(dimethylphosphinoyl)acetaldehyde"),
        ("CP(C)(=O)C(N)=O", "(dimethylphosphinoyl)formamide"),
        ("OB(O)c1ccc(cc1)P(C)(C)=O", "[4-(dimethylphosphinoyl)phenyl]boronic acid"),
        ("CP(C)(=O)CP(Cl)Cl", "[(dimethylphosphinoyl)methyl]phosphonous dichloride"),
        ("CP(C)(=O)CNC(N)=O", "N-[(dimethylphosphinoyl)methyl]urea"),
        ("CP(C)(=O)N", "P,P-dimethylphosphinic amide"),
        ("CN(C)P(=O)(C)CCO", "P-(2-hydroxyethyl)-N,N,P-trimethylphosphinic amide"),
        ("CC(=O)P(=O)(C)C", "acetyldi(methyl)-λ⁵-phosphanone"),
        ("CP(C)(=S)CC(C)=O", "1-(dimethylphosphinothioyl)propan-2-one"),
        ("CP(C)(=O)CC(C)=S", "dimethyl(2-sulfanylidenepropyl)-λ⁵-phosphanone"),
        ("CP(C)(=O)CS(N)(=O)=O", "1-(dimethylphosphinoyl)methanesulfonamide"),
        ("C[Si](=O)CO", "(hydroxymethyl)(methyl)silanone"),
        ("C[Si](C)(O)CP(C)(C)=O", "{[hydroxydi(methyl)silyl]methyl}di(methyl)-λ⁵-phosphanone"),
        ("CP(C)(=O)C(O)(C)C", "(2-hydroxypropan-2-yl)di(methyl)-λ⁵-phosphanone"),
    ]);
}

/// Several like acid groups on one carbon group or one polyol (P-15.3, P-67.1.3).
#[test]
fn several_like_acid_groups() {
    both(&[
        ("OP(=O)(O)OCCOP(=O)(O)O", "ethane-1,2-diyl bis(dihydrogen phosphate)"),
        ("OP(=O)(O)OCC(OP(=O)(O)O)COP(=O)(O)O", "propane-1,2,3-triyl tris(dihydrogen phosphate)"),
        ("CCOP(=O)(OCC)OCCCOP(=O)(OCC)OCC", "tetraethyl propane-1,3-diyl bis(phosphate)"),
        ("O=P(Oc1ccccc1)(Oc1ccccc1)Oc1cccc(c1)OP(=O)(Oc1ccccc1)Oc1ccccc1", "tetraphenyl 1,3-phenylene bis(phosphate)"),
        ("OP(=O)(O)OP(=O)(O)OCCOP(=O)(O)OP(=O)(O)O", "ethane-1,2-diyl bis(trihydrogen diphosphate)"),
        ("OS(=O)(=O)OCCOS(=O)(=O)O", "ethane-1,2-diyl bis(hydrogen sulfate)"),
        ("COS(=O)(=O)OCCOS(=O)(=O)OC", "dimethyl ethane-1,2-diyl bis(sulfate)"),
        ("[O-]P(=O)([O-])OCCOP(=O)([O-])[O-]", "ethane-1,2-diyl bis(phosphate)"),
        ("OP(=O)([O-])OCCOP(=O)([O-])O", "ethane-1,2-diyl bis(hydrogen phosphate)"),
        ("CP(=O)(O)OCCOP(C)(=O)O", "ethane-1,2-diyl bis(hydrogen methylphosphonate)"),
        ("CP(=O)(OC)OCCOP(C)(=O)OC", "dimethyl ethane-1,2-diyl bis(methylphosphonate)"),
        ("CCOP(=S)(OCC)SCSP(=S)(OCC)OCC", "O,O,O′,O′-tetraethyl S,S′-methylene bis(phosphorodithioate)"),
        ("OB(O)OCCOB(O)O", "ethane-1,2-diyl bis(dihydrogen borate)"),
        ("CCOP(OCC)OCCOP(OCC)OCC", "tetraethyl ethane-1,2-diyl bis(phosphite)"),
        ("OC(COP(=O)(O)O)COP(=O)(O)O", "2-hydroxypropane-1,3-diyl bis(dihydrogen phosphate)"),
        ("OP(=O)(O)Oc1ccc(OP(=O)(O)O)cc1", "1,4-phenylene bis(dihydrogen phosphate)"),
        ("OP(=O)(O)OC1C(OP(=O)(O)O)C(OP(=O)(O)O)C(OP(=O)(O)O)C(OP(=O)(O)O)C1OP(=O)(O)O", "cyclohexane-1,2,3,4,5,6-hexayl hexakis(dihydrogen phosphate)"),
        ("OP(=O)(O)OCC(OP(=O)(O)O)CCC", "pentane-1,2-diyl bis(dihydrogen phosphate)"),
        ("CC(=O)NCC(OP(=O)(O)O)COP(=O)(O)O", "3-acetamidopropane-1,2-diyl bis(dihydrogen phosphate)"),
        ("OC(=O)C(OP(=O)(O)O)COP(=O)(O)O", "2,3-bis(phosphonooxy)propanoic acid"),
        ("OP(=O)(O)OCCOP(=O)(O)OP(=O)(O)O", "2-(phosphonooxy)ethyl trihydrogen diphosphate"),
        ("OP(=O)(O)OCCOP(=O)(O)OP(=O)(O)OP(=O)(O)O", "2-(phosphonooxy)ethyl tetrahydrogen triphosphate"),
        ("OP(=O)(O)OP(=O)(O)OCCOP(=O)(O)OP(=O)(O)OP(=O)(O)O", "2-[(1,3,3-trihydroxy-1,3-dioxo-1λ⁵,3λ⁵-diphosphoxan-1-yl)oxy]ethyl tetrahydrogen triphosphate"),
        ("OS(=O)(=O)OCCOP(=O)(O)OP(=O)(O)O", "2-(sulfooxy)ethyl trihydrogen diphosphate"),
        ("OS(=O)(=O)OCCOP(=O)(O)O", "2-(sulfooxy)ethyl dihydrogen phosphate"),
        ("OC(=O)CCCOP(=O)(O)OP(=O)(O)O", "4-[(1,3,3-trihydroxy-1,3-dioxo-1λ⁵,3λ⁵-diphosphoxan-1-yl)oxy]butanoic acid"),
        ("O[C@@H]1[C@H](OP(=O)(O)O)[C@@H](COP(=O)(O)OP(=O)(O)OC)O[C@H]1n1cnc2c(N)ncnc12", "O¹-{[(2R,3S,4R,5R)-5-(6-amino-9H-purin-9-yl)-4-hydroxy-3-(phosphonooxy)oxolan-2-yl]methyl} O³-methyl dihydrogen diphosphate"),
        ("OP(=O)(O)OP(=O)(O)OC[13CH]=C(C)C", "3-methyl(2-¹³C)but-2-en-1-yl trihydrogen diphosphate"),
        ("[O-]P(=O)([O-])OP(=O)([O-])OC[13CH]=C(C)C", "3-methyl(2-¹³C)but-2-en-1-yl diphosphate"),
        ("OP(=O)(O)OP(=O)(O)O[13CH3]", "(¹³C)methyl trihydrogen diphosphate"),
        ("CCOP(=O)(OCC)CP(=O)(OCC)OCC", "tetraethyl methylenebis(phosphonate)"),
        ("COP(=O)(OC)c1ccc(cc1)P(=O)(OC)OC", "tetramethyl (1,4-phenylene)bis(phosphonate)"),
        ("CCOP(=O)(O)CP(=O)(O)OCC", "diethyl methylenebis(hydrogen phosphonate)"),
        ("CP(=O)(O)CCP(C)(=O)O", "(ethane-1,2-diyl)bis(methylphosphinic acid)"),
        ("CP(=O)(OCC)CCP(C)(=O)OCC", "diethyl (ethane-1,2-diyl)bis(methylphosphinate)"),
        ("COB(OC)c1ccc(cc1)B(OC)OC", "tetramethyl (1,4-phenylene)bis(boronate)"),
        ("CCSP(=O)(OC)CCCP(=O)(OC)SCC", "S,S′-diethyl O,O′-dimethyl P,P′-(propane-1,3-diyl)bis(phosphonothioate)"),
        ("CCOP(=S)(C)CCP(=S)(C)OCC", "O,O′-diethyl P,P′-(ethane-1,2-diyl)bis(methylphosphinothioate)"),
        ("[O-]P(=O)([O-])CP(=O)([O-])[O-]", "methylenebis(phosphonate)"),
        ("OP(=O)([O-])CP(=O)(O)[O-]", "dihydrogen methylenebis(phosphonate)"),
        ("NC(P(=O)(O)O)P(=O)(O)O", "(aminomethylene)bis(phosphonic acid)"),
        ("N1C(COCC1)(P(OCC)(OCC)=O)P(OCC)(OCC)=O", "tetraethyl (morpholine-3,3-diyl)bis(phosphonate)"),
        ("CCOP(=O)(OCC)CN(CP(=O)(OCC)OCC)CP(=O)(OCC)OCC", "hexaethyl [nitrilotris(methylene)]tris(phosphonate)"),
        ("COP(=O)(OC)CP(=O)(OC)OCC", "ethyl trimethyl methylenebis(phosphonate)"),
        ("COP(=O)(OC)CP(=O)(OCC)OCC", "O,O-diethyl O′,O′-dimethyl P,P′-methylenebis(phosphonate)"),
        ("CCOP(=O)(OC)CP(=O)(OC)OCC", "O,O′-diethyl O,O′-dimethyl P,P′-methylenebis(phosphonate)"),
        ("CCOP(=O)(OCC)CP(=O)(O)O", "[(diethoxyphosphoryl)methyl]phosphonic acid"),
        ("CCOP(OCC)CP(OCC)OCC", "tetraethyl methylenebis(phosphonite)"),
        ("ClP(=O)(Cl)CP(=O)(Cl)Cl", "methylenebis(phosphonic dichloride)"),
        ("C[As](=O)(O)C[As](C)(=O)O", "methylenebis(methylarsinic acid)"),
        ("CB(O)CCB(C)O", "(ethane-1,2-diyl)bis(methylborinic acid)"),
        ("OP(=S)(O)CCP(=S)(O)O", "P,P′-(ethane-1,2-diyl)bis(phosphonothioic O,O-acid)"),
        ("OC(P(=O)(OC)OC)P(=O)(OC)OC", "tetramethyl (hydroxymethylene)bis(phosphonate)"),
        ("CC(O)(P(=O)(OCC)OCC)P(=O)(OCC)OCC", "tetraethyl (1-hydroxyethane-1,1-diyl)bis(phosphonate)"),
        ("CCOP(=O)(OCC)CC(=O)CP(=O)(OCC)OCC", "tetraethyl (2-oxopropane-1,3-diyl)bis(phosphonate)"),
        ("CCOP(=O)(OCC)CCCOP(=O)(OCC)OCC", "diethyl {3-[(diethoxyphosphoryl)oxy]propyl}phosphonate"),
        ("CC(=O)OCC(OP(=O)(O)O)COP(=O)(O)O", "2,3-bis(phosphonooxy)propyl acetate"),
        ("C[Si](C)(C)OP(=O)(O)CP(=O)(O)O[Si](C)(C)C", "bis(trimethylsilyl) methylenebis(hydrogen phosphonate)"),
        ("CCOP(=O)(OCC)C(F)(F)P(=O)(OCC)OCC", "tetraethyl (difluoromethylene)bis(phosphonate)"),
    ]);
}

/// A nitro, azido, diazo or isocyano group in the middle of a multiplied name (P-15.3.1.1): its
/// charges are within one uncharged group. And the groups of nitrous acid (P-67.1.4.3.1).
#[test]
fn uncharged_groups_drawn_with_charges() {
    both(&[
        ("C(c1ccccc1)(c1ccccc1)(c1ccccc1)Sc1ccc([N+](=O)[O-])cc1", "1,1′,1″-{[(4-nitrophenyl)sulfanyl]methanetriyl}tribenzene"),
        ("OC(=O)CN(CC(=O)O)c1ccc([N+](=O)[O-])cc1", "2,2′-[(4-nitrophenyl)azanediyl]diacetic acid"),
        ("OCCN(CCO)c1ccc([N+](=O)[O-])cc1", "2,2′-[(4-nitrophenyl)azanediyl]di(ethan-1-ol)"),
        ("OC(=O)COc1cc(N=[N+]=[N-])cc(OCC(=O)O)c1", "2,2′-[(5-azido-1,3-phenylene)bis(oxy)]diacetic acid"),
        ("OP(=O)(O)CC(N=[N+]=[N-])CP(=O)(O)O", "(2-azidopropane-1,3-diyl)bis(phosphonic acid)"),
        ("c1ccc(cc1)C([N+](=O)[O-])c1ccccc1", "1,1′-(nitromethylene)dibenzene"),
        ("c1ccc(cc1)C(N=[N+]=[N-])c1ccccc1", "1,1′-(azidomethylene)dibenzene"),
        ("O=C(O)c1ccc(cc1)C([N+](=O)[O-])c1ccc(cc1)C(=O)O", "4,4′-(nitromethylene)dibenzoic acid"),
        ("[N-]=[N+]=C(c1ccccc1)c1ccccc1", "1,1′-(diazomethylene)dibenzene"),
        ("[N-]=[N+]=C(P(=O)(OC)OC)P(=O)(OC)OC", "tetramethyl (diazomethylene)bis(phosphonate)"),
        ("[C-]#[N+]C(c1ccccc1)c1ccccc1", "1,1′-(isocyanomethylene)dibenzene"),
        ("OC(=O)COc1cc([N+]#[C-])cc(OCC(=O)O)c1", "2,2′-[(5-isocyano-1,3-phenylene)bis(oxy)]diacetic acid"),
        ("OC(=O)COc1cc(O[N+](=O)[O-])cc(OCC(=O)O)c1", "2,2′-{[5-(nitrooxy)-1,3-phenylene]bis(oxy)}diacetic acid"),
        ("OC(=O)COc1cc(ON=O)cc(OCC(=O)O)c1", "2,2′-{[5-(nitrosooxy)-1,3-phenylene]bis(oxy)}diacetic acid"),
        ("OC(=O)c1ccc(ON=O)cc1", "4-(nitrosooxy)benzoic acid"),
        ("O=NOCCON=O", "ethane-1,2-diyl dinitrite"),
        ("OC(=O)CSN=O", "(nitrososulfanyl)acetic acid"),
        ("OC(=O)CS[N+](=O)[O-]", "(nitrosulfanyl)acetic acid"),
        ("CC(C)(SN=O)C(NC(C)=O)C(=O)O", "2-acetamido-3-methyl-3-(nitrososulfanyl)butanoic acid"),
        // One such group by itself is an ester, and nitrogen dioxide keeps its name.
        ("NCCON=O", "2-aminoethyl nitrite"),
        ("O=NSCCO", "S-(2-hydroxyethyl) thionitrite"),
        ("[O]N=O", "nitrogen dioxide"),
    ]);
}

/// Several like phosphanone units on one middle group (P-15.3, P-64.4).
#[test]
fn several_like_heterones() {
    both(&[
        ("CP(C)(=O)CCP(C)(C)=O", "(ethane-1,2-diyl)bis(dimethyl-λ⁵-phosphanone)"),
        ("O=P(c1ccccc1)(c1ccccc1)CCP(=O)(c1ccccc1)c1ccccc1", "(ethane-1,2-diyl)bis(diphenyl-λ⁵-phosphanone)"),
        ("O=P(c1ccccc1)(c1ccccc1)CP(=O)(c1ccccc1)c1ccccc1", "methylenebis(diphenyl-λ⁵-phosphanone)"),
        ("CP(C)(=O)c1ccc(cc1)P(C)(C)=O", "(1,4-phenylene)bis(dimethyl-λ⁵-phosphanone)"),
        ("CP(C)(=S)CP(C)(C)=S", "methylenebis(dimethyl-λ⁵-phosphanethione)"),
        ("C[As](C)(=O)C[As](C)(C)=O", "methylenebis(dimethyl-λ⁵-arsanone)"),
        ("CP(C)(=O)CC(O)CP(C)(C)=O", "(2-hydroxypropane-1,3-diyl)bis(dimethyl-λ⁵-phosphanone)"),
        ("CP(C)(=O)CC(=O)CP(C)(C)=O", "(2-oxopropane-1,3-diyl)bis(dimethyl-λ⁵-phosphanone)"),
        ("CP(C)(=O)CCOCCP(C)(C)=O", "[oxydi(ethane-2,1-diyl)]bis(dimethyl-λ⁵-phosphanone)"),
        ("CP(C)(=O)CNCP(C)(C)=O", "[azanediylbis(methylene)]bis(dimethyl-λ⁵-phosphanone)"),
        ("CC(C)(C)P(=O)(C(C)(C)C)CCP(=O)(C(C)(C)C)C(C)(C)C", "(ethane-1,2-diyl)bis(di-tert-butyl-λ⁵-phosphanone)"),
        ("CP(=O)CCP(C)=O", "(ethane-1,2-diyl)bis(methyl-λ⁵-phosphanone)"),
        ("CP(C)(=O)CCP(C)(C)=S", "[2-(dimethylphosphinothioyl)ethyl]di(methyl)-λ⁵-phosphanone"),
        ("CP(C)(=O)CC(C(=O)O)P(C)(C)=O", "2,3-bis(dimethylphosphinoyl)propanoic acid"),
        ("O=P(c1ccccc1)(c1ccccc1)c1cc2ccccc2c(c1O)P(=O)(c1ccccc1)c1ccccc1", "(2-hydroxynaphthalene-1,3-diyl)bis(diphenyl-λ⁵-phosphanone)"),
        ("CP(C)(=O)Cc1cccc(CP(C)(C)=O)n1", "[pyridine-2,6-diylbis(methylene)]bis(dimethyl-λ⁵-phosphanone)"),
        ("CP(C)(=O)CC(CP(C)(C)=O)CP(C)(C)=O", "{2-[(dimethylphosphinoyl)methyl]propane-1,3-diyl}bis(dimethyl-λ⁵-phosphanone)"),
        ("CP(C)(=O)CP(=O)(C)CP(C)(C)=O", "[(methylphosphonoyl)bis(methylene)]bis(dimethyl-λ⁵-phosphanone)"),
        ("O=P(c1ccccc1)(c1ccccc1)CCP(=O)(c1ccccc1)CCP(=O)(c1ccccc1)c1ccccc1", "[(phenylphosphonoyl)di(ethane-2,1-diyl)]bis(diphenyl-λ⁵-phosphanone)"),
        ("CP(C)(=O)CC(N)CP(C)(C)=O", "(2-aminopropane-1,3-diyl)bis(dimethyl-λ⁵-phosphanone)"),
        ("CP(C)(=O)CC(=O)CC(=O)CP(C)(C)=O", "1,5-bis(dimethylphosphinoyl)pentane-2,4-dione"),
        ("C[Si](=O)CC[Si](C)=O", "(ethane-1,2-diyl)bis(methylsilanone)"),
        ("CP(C)(=O)CN1CCN(CP(C)(C)=O)CC1", "[piperazine-1,4-diylbis(methylene)]bis(dimethyl-λ⁵-phosphanone)"),
        ("CP(C)(=O)CS(=O)(=O)CP(C)(C)=O", "[sulfonylbis(methylene)]bis(dimethyl-λ⁵-phosphanone)"),
    ]);
}

/// Ylides, cations with oxygen, sulfur or nitrogen on their centre, and hydrides with more
/// bonds than usual (P-73, P-74.2, P-14.1).
#[test]
fn ylides_onium_ions_and_five_bonds() {
    both(&[
        ("CCP(CC)(CC)=C(C)C", "2-(triethylphosphaniumyl)propan-2-ide"),
        ("CC[P+](CC)(CC)[C-](C)C", "2-(triethylphosphaniumyl)propan-2-ide"),
        ("CCOC(=O)C=P(c1ccccc1)(c1ccccc1)c1ccccc1", "2-ethoxy-2-oxo-1-(triphenylphosphaniumyl)ethan-1-ide"),
        ("C=P(c1ccccc1)(c1ccccc1)c1ccccc1", "(triphenylphosphaniumyl)methanide"),
        ("C[As](C)(C)=CC(=O)C", "2-oxo-1-(trimethylarsaniumyl)propan-1-ide"),
        ("C[S+](C)[CH-]C(=O)c1ccccc1", "1-(dimethylsulfaniumyl)-2-oxo-2-phenylethan-1-ide"),
        ("CS(C)=CC(=O)OCC", "ethyl (dimethyl-λ⁴-sulfanylidene)acetate"),
        ("C[Si](C)(C)[CH2-]", "(trimethylsilyl)methanide"),
        ("c1ccccc1P(c1ccccc1)[CH-]P(C)C", "(dimethylphosphanyl)(diphenylphosphanyl)methanide"),
        ("[CH-](Cl)c1ccccc1", "chloro(phenyl)methanide"),
        ("C[P+](C)(C)O", "hydroxytri(methyl)phosphanium"),
        ("CN(C)[S+](N(C)C)N(C)C", "tris(dimethylamino)sulfanium"),
        ("CC[S+](CC)OC", "diethyl(methoxy)sulfanium"),
        ("C[P+](C)(C)SC", "trimethyl(methylsulfanyl)phosphanium"),
        ("CCC[P+](CCC)(CCC)N=[N+]=[N-]", "azidotri(propyl)phosphanium"),
        ("C[P+](C)(C)OS(=O)(=O)c1ccc(C)cc1", "trimethyl[(4-methylbenzene-1-sulfonyl)oxy]phosphanium"),
        ("[Cl-].CP(C)(C)=N[P+](C)(C)C", "trimethyl[(trimethyl-λ⁵-phosphanylidene)amino]phosphanium chloride"),
        ("OC(=O)CCOn1cccc1", "3-[(1H-pyrrol-1-yl)oxy]propanoic acid"),
        ("CN(C)[P+](N(C)C)(N(C)C)On1nnc2ccccc21.F[P-](F)(F)(F)(F)F", "[(1H-benzotriazol-1-yl)oxy]tris(dimethylamino)phosphanium hexafluorophosphate"),
        ("CCOS(OCC)(OCC)OCC", "tetraethoxy-λ⁴-sulfane"),
        ("CC=S(C)C", "ethylidenedi(methyl)-λ⁴-sulfane"),
        ("FS(F)(F)c1ccc(C)cc1", "trifluoro(4-methylphenyl)-λ⁴-sulfane"),
        ("FS(F)(F)(F)(F)c1ccc(N)cc1", "4-(pentafluoro-λ⁶-sulfanyl)aniline"),
        ("FS(F)(F)(F)(F)c1ccc(C)cc1", "pentafluoro(4-methylphenyl)-λ⁶-sulfane"),
        ("FS(F)(F)(F)(F)c1cccc(c1)S(F)(F)(F)(F)F", "(1,3-phenylene)bis(pentafluoro-λ⁶-sulfane)"),
        ("FS(F)(F)(F)(F)c1ccc(cc1)Oc1ccc(cc1)S(F)(F)(F)(F)F", "[oxydi(4,1-phenylene)]bis(pentafluoro-λ⁶-sulfane)"),
        ("FS(F)(F)(F)(F)CCS(F)(F)(F)(F)F", "(ethane-1,2-diyl)bis(pentafluoro-λ⁶-sulfane)"),
        ("FS(F)(F)(F)(F)c1cc(C(=O)O)cc(c1)S(F)(F)(F)(F)F", "3,5-bis(pentafluoro-λ⁶-sulfanyl)benzoic acid"),
        ("CC[As+](CC)(CC)Cl", "chlorotri(ethyl)arsanium"),
        ("C[Se+](C)Br", "bromodi(methyl)selanium"),
        ("Br[P+](Br)(Br)Br", "tetrabromophosphanium"),
        ("N[P+](N)(N)N", "tetraaminophosphanium"),
        ("F[S+](F)F", "trifluorosulfanium"),
        ("C[Sb+](C)(C)C", "tetramethylstibanium"),
        ("C[Bi+](C)(C)C", "tetramethylbismuthanium"),
        ("C[AsH+](C)C", "trimethylarsanium"),
        ("C=C=P(C)(C)C", "ethenylidenetri(methyl)-λ⁵-phosphane"),
        ("CC=C=P(C)(C)C", "trimethyl(prop-1-en-1-ylidene)-λ⁵-phosphane"),
        ("CP(C)(C)=C=P(C)(C)C", "methanediylidenebis(trimethyl-λ⁵-phosphane)"),
        ("CP(C)(C)=C=P(C)(C)CC", "{[ethyldi(methyl)-λ⁵-phosphanylidene]methylidene}tri(methyl)-λ⁵-phosphane"),
        ("CP=C=PC", "methanediylidenebis(methylphosphane)"),
        ("C[Si](C)=C=[Si](C)C", "methanediylidenebis(dimethylsilane)"),
        ("CP(C)(C)=C=C=O", "(trimethyl-λ⁵-phosphanylidene)ethenone"),
        ("CP(C)(C)=C=S", "(trimethyl-λ⁵-phosphanylidene)methanethione"),
        ("CP=C=O", "(methylphosphanylidene)methanone"),
        ("CN=C=P(C)(C)C", "N-methyl-1-(trimethyl-λ⁵-phosphanylidene)methanimine"),
        ("OC(=O)C1CCC(CC1)=C=PC", "4-[(methylphosphanylidene)methylidene]cyclohexane-1-carboxylic acid"),
        ("C1CCCCC1=C=C1CCCCC1", "1,1′-methanediylidenedicyclohexane"),
        ("O=C1CCCCC1=C=C1CCCCC1=O", "2,2′-methanediylidenedi(cyclohexan-1-one)"),
        ("CP(C)(C)(C)CCP(C)(C)(C)C", "(ethane-1,2-diyl)bis(tetramethyl-λ⁵-phosphane)"),
        ("CP(C)NCCCNP(C)C", "N,N′-(propane-1,3-diyl)bis(P,P-dimethylphosphinous amide)"),
        ("CP(=O)(C)NCCNP(=O)(C)C", "N,N′-(ethane-1,2-diyl)bis(P,P-dimethylphosphinic amide)"),
    ]);
}

/// Silyl groups end esters of the acids of sulfur, phosphorus, boron and arsenic, and the acids of
/// arsenic and antimony have the names the ending "-oric" and "-orous" give them (P-67.1.1.1).
#[test]
fn esters_of_silanols_and_acids_of_arsenic() {
    both(&[
        ("C[Si](C)(C)OS(=O)(=O)c1ccccc1", "trimethylsilyl benzenesulfonate"),
        ("C[Si](C)(C)OS(C)=O", "trimethylsilyl methanesulfinate"),
        ("C[Si](C)(C)OP(O[Si](C)(C)C)O[Si](C)(C)C", "tris(trimethylsilyl) phosphite"),
        ("C[Si](C)(C)OP(C)(C)=O", "trimethylsilyl dimethylphosphinate"),
        ("C[Si](C)(C)OP(C)C", "trimethylsilyl dimethylphosphinite"),
        ("CCOP(=O)(OCC)O[Si](C)(C)C", "diethyl trimethylsilyl phosphate"),
        ("C[Si](C)(C)OP(=O)(N(C)C)O[Si](C)(C)C", "bis(trimethylsilyl) N,N-dimethylphosphoramidate"),
        ("C[Si](C)(C)OB(O[Si](C)(C)C)O[Si](C)(C)C", "tris(trimethylsilyl) borate"),
        ("C[Si](C)(C)OB(C)O[Si](C)(C)C", "bis(trimethylsilyl) methylboronate"),
        ("C[Si](C)(C)OB(C)C", "trimethylsilyl dimethylborinate"),
        ("COB(OC)O[Si](C)(C)C", "dimethyl trimethylsilyl borate"),
        ("C[Si](C)(C)OB(O)c1ccccc1", "trimethylsilyl hydrogen phenylboronate"),
        ("C[Si](C)(C)O[As](O[Si](C)(C)C)O[Si](C)(C)C", "tris(trimethylsilyl) arsorite"),
        ("CCOP(=O)(OCC)O[Si](C)(C)OP(=O)(OCC)OCC", "tetraethyl dimethylsilanediyl bis(phosphate)"),
        ("CB(C)O[Si](C)(C)OB(C)C", "dimethylsilanediyl bis(dimethylborinate)"),
        ("CO[As](OC)OC", "trimethyl arsorite"),
        ("CO[As](=O)(OC)OC", "trimethyl arsorate"),
        ("CO[Sb](OC)OC", "trimethyl stiborite"),
        ("CCO[As](=O)(O)O", "ethyl dihydrogen arsorate"),
        ("CO[As](O)OC", "dimethyl hydrogen arsorite"),
        ("[Na+].[Na+].[Na+].[O-][As](=O)([O-])[O-]", "trisodium arsorate"),
        ("[Na+].[Na+].[Na+].[O-][As]([O-])[O-]", "trisodium arsorite"),
        ("[Na+].[Na+].CO[As](=O)([O-])[O-]", "disodium methyl arsorate"),
        ("[Na+].CO[As](=O)([O-])OC", "sodium dimethyl arsorate"),
        ("[Na+].CO[As](C)(=O)[O-]", "sodium methyl methylarsonate"),
        ("[Na+].CO[As](=O)([O-])O", "sodium methyl hydrogen arsorate"),
        ("[Na+].CO[As]([O-])OC", "sodium dimethyl arsorite"),
        ("[Na+].CCOP([O-])OCC", "sodium diethyl phosphite"),
        ("[Na+].CCO[P-](=O)OCC", "sodium diethyl phosphite"),
        ("[K+].COP(O)[O-]", "potassium methyl hydrogen phosphite"),
        ("[Na+].CP([O-])OC", "sodium methyl methylphosphonite"),
        ("[Li+].CC(C)(C)[P-](=O)C(C)(C)C", "lithium di-tert-butylphosphinite"),
        ("CC(=O)O[As](OC(C)=O)OC(C)=O", "acetic arsorous trianhydride"),
        ("O[As](=O)(O)O", "arsoric acid"),
        ("O[As](O)O", "arsorous acid"),
    ]);
}

/// Acyl groups of acids with two acid groups between two like acids (P-65.1.7), nitrogen on or
/// between acids of phosphorus, imines of phosphorus (P-74.2.1.2), cyanatidates (P-67.1.2.4).
#[test]
fn acyl_groups_and_nitrogen_between_acids() {
    both(&[
        ("OP(=O)(O)C(=O)P(=O)(O)O", "carbonylbis(phosphonic acid)"),
        ("CCOP(=O)(OCC)C(=O)P(=O)(OCC)OCC", "tetraethyl carbonylbis(phosphonate)"),
        ("OP(=O)(O)C(=O)C(=O)P(=O)(O)O", "oxalylbis(phosphonic acid)"),
        ("OP(=O)(O)C(=O)c1ccc(cc1)C(=O)P(=O)(O)O", "(benzene-1,4-dicarbonyl)bis(phosphonic acid)"),
        ("COP(=O)(OC)NCCNP(=O)(OC)OC", "tetramethyl N,N′-(ethane-1,2-diyl)bis(phosphoramidate)"),
        ("COP(=O)(OC)N1CCN(CC1)P(=O)(OC)OC", "tetramethyl (piperazine-1,4-diyl)bis(phosphonate)"),
        ("O=P(Cl)(Cl)NCCNP(=O)(Cl)Cl", "N,N′-(ethane-1,2-diyl)bis(phosphoramidic dichloride)"),
        ("CCOP(=O)(CP(=O)(OCC)SCC)SCC", "O,O′,S,S′-tetraethyl P,P′-methylenebis(phosphonothioate)"),
        ("COP(=O)(OC)SC(C)=O", "dimethyl (acetylsulfanyl)phosphonate"),
        ("[NH-]C(=O)CCC(=O)[NH-]", "butanedioylbis(azanide)"),
        ("CP(C)(=O)NO", "N-hydroxy-P,P-dimethylphosphinic amide"),
        ("CP(C)(=O)N=C(C)C", "P,P-dimethyl-N-(propan-2-ylidene)phosphinic amide"),
        ("CP(C)(=O)N=P(C)(C)C", "P,P-dimethyl-N-(trimethyl-λ⁵-phosphanylidene)phosphinic amide"),
        ("CP(C)(=O)N(C)[Si](C)(C)C", "N,P,P-trimethyl-N-(trimethylsilyl)phosphinic amide"),
        ("CP(C)(C)=NC", "N,P,P,P-tetramethyl-λ⁵-phosphanimine"),
        ("CCN=P(N1CCCC1)(N1CCCC1)N1CCCC1", "N-ethyl-P,P,P-tri(pyrrolidin-1-yl)-λ⁵-phosphanimine"),
        ("C[Si](C)(C)N=P(c1ccccc1)(c1ccccc1)c1ccccc1", "P,P,P-triphenyl-N-(trimethylsilyl)-λ⁵-phosphanimine"),
        ("CP(C)(C)=NCCN=P(C)(C)C", "N,N′-(ethane-1,2-diyl)bis(P,P,P-trimethyl-λ⁵-phosphanimine)"),
        ("CP(C)(C)=Nc1ccc(cc1)N=P(C)(C)C", "N,N′-(1,4-phenylene)bis(P,P,P-trimethyl-λ⁵-phosphanimine)"),
        ("C[As](C)(C)=NCCN=[As](C)(C)C", "N,N′-(ethane-1,2-diyl)bis(As,As,As-trimethyl-λ⁵-arsanimine)"),
        ("CP(C)(C)=NC(=O)N", "N-(trimethyl-λ⁵-phosphanylidene)urea"),
        ("CP(C)(C)=NC(=O)Nc1ccccc1", "N-phenyl-N′-(trimethyl-λ⁵-phosphanylidene)urea"),
        ("CN=P(C)(C)CCP(C)(C)=NC", "P,P′-(ethane-1,2-diyl)bis(N,P,P-trimethyl-λ⁵-phosphanimine)"),
        ("C[Si](C)(C)N=P(C)(C)CP(C)(C)=N[Si](C)(C)C", "P,P′-methylenebis[P,P-dimethyl-N-(trimethylsilyl)-λ⁵-phosphanimine]"),
        ("CCOC(=O)c1cnn(CCCn2cc(cn2)C(=O)OCC)c1", "diethyl 1,1′-(propane-1,3-diyl)bis(1H-pyrazole-4-carboxylate)"),
        ("CCO[PH2]=O", "ethyl phosphinate"),
        ("CCO[PH](=O)O", "ethyl hydrogen phosphonate"),
        ("COP(=O)(OC)OC#N", "dimethyl phosphorocyanatidate"),
        ("COP(=O)(OC)SC#N", "dimethyl phosphoro(thiocyanatidate)"),
        ("COP(=O)(OS(C)(=O)=O)CC(=O)O", "{[(methanesulfonyl)oxy](methoxy)phosphoryl}acetic acid"),
        ("OP(=O)(OP(=O)(O)N1CCOCC1)N1CCOCC1", "di(morpholin-4-yl)diphosphonic acid"),
        ("CCOP(=O)(OP(=O)(OCC)N1CCOCC1)c1ccccc1", "diethyl 1-(morpholin-4-yl)-3-phenyldiphosphonate"),
        ("OP(=O)(O)OP(=O)(O)OP(C)(C)=O", "[(1-hydroxy-3,3-dimethyl-1,3-dioxo-1λ⁵,3λ⁵-diphosphoxan-1-yl)oxy]phosphonic acid"),
        ("CCOP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)OP(=O)(O)O", "ethyl decahydrogen nonaphosphate"),
    ]);
}

/// Nuclides (P-82.2.1) and configurations (P-93.2.4) of the acids' own atoms.
#[test]
fn labels_and_configurations_at_phosphorus() {
    both(&[
        ("CCO[32P](=O)(O)O", "ethyl dihydrogen (³²P)phosphate"),
        ("CCOP(=O)(O)O[32P](=O)(O)O", "ethyl trihydrogen (3-³²P)diphosphate"),
        ("CCO[32P](=O)(O)OP(=O)(O)O", "ethyl trihydrogen (1-³²P)diphosphate"),
        ("CCOP(=O)(O)OP(=O)(O)O[32P](=O)(O)O", "ethyl tetrahydrogen (5-³²P)triphosphate"),
        ("CCO[P@](=S)(O)OP(=O)(O)O", "O¹-ethyl trihydrogen (1R)-1-thiodiphosphate"),
        ("CCO[P@@](=S)(O)OP(=O)(O)O", "O¹-ethyl trihydrogen (1S)-1-thiodiphosphate"),
        ("CCO[P@](=S)(O)OP(=O)(O)OP(=O)(O)O", "O¹-ethyl tetrahydrogen (1R)-1-thiotriphosphate"),
        ("C[P@](=O)(OC)O[P@](C)(=O)OC", "dimethyl (1R,3S)-1,3-dimethyldiphosphonate"),
        ("C[P@](=O)(OC)c1ccccc1", "methyl (S)-[methyl(phenyl)phosphinate]"),
        ("CO[P@](C)(=O)SC", "O,S-dimethyl (S)-(methylphosphonothioate)"),
        // (No configuration where "=O" and "OH" are on one atom.)
        ("CCO[P@](=O)(O)OP(=O)(O)O", "ethyl trihydrogen diphosphate"),
    ]);
    // Several nuclides, those of sulfur in place of oxygen, and a configuration beside them.
    both(&[
        ("CCO[33P](=O)(O)OP(=O)(O)O[32P](=O)(O)O", "ethyl tetrahydrogen (5-³²P,1-³³P)triphosphate"),
        ("CCO[P@](=S)(O)O[32P](=O)(O)O", "O¹-ethyl trihydrogen (1R)-(3-³²P)-1-thiodiphosphate"),
        ("[2H]C([2H])([2H])O[32P](=O)(O)OP(=O)(O)O", "(²H₃)methyl trihydrogen (1-³²P)diphosphate"),
        ("CCOP(=[35S])(O)OCC", "O,O-diethyl hydrogen (³⁵S)phosphorothioate"),
        ("CCOP(=[35S])(O)C", "O-ethyl hydrogen methyl(³⁵S)phosphonothioate"),
        ("CCOP(=[35S])(O)OP(=O)(O)OP(=O)(O)O", "O¹-ethyl tetrahydrogen 1-(³⁵S)thiotriphosphate"),
        ("CC[35S]P(=O)(O)OP(=O)(O)O", "S-ethyl trihydrogen (³⁵S)thiodiphosphate"),
    ]);
}

/// Half esters of thio acids with the hydrogen atoms they keep, ions of these acids beside a
/// carboxylic acid or its ester, and esters of thiosulfuric acid (P-67.1.3.1, P-67.1.3.2).
#[test]
fn half_esters_and_their_ions() {
    both(&[
        ("CCOP(=S)(O)O", "O-ethyl dihydrogen phosphorothioate"),
        ("CCOP(=O)(O)S", "O-ethyl O,S-dihydrogen phosphorothioate"),
        ("CCOP(=O)(OCC)[SeH]", "O,O-diethyl Se-hydrogen phosphoroselenoate"),
        ("[Na+].CCOP(=S)([O-])O", "sodium O-ethyl hydrogen phosphorothioate"),
        ("[Na+].CCOP(=O)([O-])S", "sodium O-ethyl S-hydrogen phosphorothioate"),
        ("[Na+].CCSP(O)[O-]", "sodium S-ethyl hydrogen phosphorothioite"),
        ("[Na+].CCS[As](=O)([O-])O", "sodium S-ethyl hydrogen arsorothioate"),
        ("[Na+].CCOP(=NC)([O-])O", "sodium ethyl hydrogen N-methylphosphorimidate"),
        ("[Na+].CCOP(=S)([O-])OCC(=O)O", "sodium O-(carboxymethyl) O-ethyl phosphorothioate"),
        ("[Na+].CP(=O)([O-])CCC(=O)O", "sodium (2-carboxyethyl)(methyl)phosphinate"),
        ("[Na+].COC(=O)COP([O-])OC", "sodium 2-methoxy-2-oxoethyl methyl phosphite"),
        ("[Na+].OC(=O)CCP(=O)([O-])O", "sodium hydrogen (2-carboxyethyl)phosphonate"),
        ("OC(=O)CCB([O-])O", "hydrogen (2-carboxyethyl)boronate"),
        ("[Na+].[O-]S(=O)(=O)SCc1ccccc1", "sodium S-benzyl sulfurothioate"),
        ("NCCSS(=O)(=O)O", "S-(2-aminoethyl) hydrogen sulfurothioate"),
        ("[NH3+]CCSS(=O)(=O)[O-]", "S-(2-azaniumylethyl) sulfurothioate"),
        ("CCOP(=S)(O)Oc1ccc(cc1)[N+](=O)[O-]", "O-ethyl O-(4-nitrophenyl) hydrogen phosphorothioate"),
        // The hydrogen atom that is left is on oxygen, or on the atom of its letter.
        ("[Na+].CCCP(=S)(O)[O-]", "sodium hydrogen propylphosphonothioate"),
        ("[Na+].CCCP(=O)(S)[O-]", "sodium S-hydrogen propylphosphonothioate"),
        ("[NH4+].CCC[As](=O)(S)[O-]", "ammonium S-hydrogen propylarsonothioate"),
        ("[Na+].[Na+].S=P([O-])([S-])c1ccccc1", "disodium phenylphosphonodithioate"),
        ("[O-]P([S-])c1ccccc1", "phenylphosphonothioite"),
        ("CP(=O)([S-])c1ccccc1", "methyl(phenyl)phosphinothioate"),
        ("[Na+].CP(=O)([S-])CCC(=O)O", "sodium (2-carboxyethyl)(methyl)phosphinothioate"),
        ("[Na+].CCCCSP([O-])CC=O", "sodium S-butyl (2-oxoethyl)phosphonothioite"),
        ("[K+].[K+].CN=P([O-])([O-])OCc1ccccc1", "dipotassium benzyl N-methylphosphorimidate"),
        ("[Li+].OC(=O)CCOP(=O)(O)[O-]", "lithium 2-carboxyethyl hydrogen phosphate"),
    ]);
}

/// A cationic nitrogen atom at a joint of rings keeps its double bond in the ring beside a
/// suffix, and boron rings next to one have their fusion names.
#[test]
fn cations_at_ring_joints() {
    both(&[
        ("[O-]C(=O)c1ccc2cccc[n+]2c1", "quinolizin-5-ium-3-carboxylate"),
        ("[O-]S(=O)(=O)c1ccc2cccc[n+]2c1", "quinolizin-5-ium-3-sulfonate"),
        ("Oc1ccc2cccc[n+]2c1", "3-hydroxy-5λ⁵-quinolizin-5-ylium"),
        ("C1(=CC=CC=C1)[B-]1(OC2=[N+](C=CC=C2)O1)C1=CC=CC=C1", "2,2-diphenyl-2H-[1,3,4,2]dioxazaborolo[4,5-a]pyridin-4-ium-2-uide"),
    ]);
}

/// Acyl groups on phosphorus and silicon and their amides as groups, and acylamino groups on an
/// onium centre.
#[test]
fn acyl_and_acylamino_groups_beside_phosphorus() {
    both(&[
        ("COP(=O)(OC)C(=O)c1ccc(cc1)C(=O)O", "4-[(dimethoxyphosphoryl)carbonyl]benzoic acid"),
        ("COP(=O)(OC)C(=O)NCC(=O)O", "[1-(dimethoxyphosphoryl)formamido]acetic acid"),
        ("OP(=O)(O)C(=O)NCC(=O)O", "(1-phosphonoformamido)acetic acid"),
        ("CC(=O)N[P+](C)(C)C", "acetamidotri(methyl)phosphanium"),
        ("CC(C)SP(C)(=O)CCC(=O)O", "3-{[(propan-2-yl)sulfanyl](methylphosphonoyl)}propanoic acid"),
    ]);
}

/// Ylides and onium ions with the charged atom in a ring, and ions with a double bond to oxygen
/// on their centre (P-73.8.2, P-74.2.1.1).
#[test]
fn ring_ylides_and_sulfoxonium_ions() {
    both(&[
        ("CC(=O)C=P1(C)CCCC1", "1-(1-methylphospholan-1-ium-1-yl)-2-oxopropan-1-ide"),
        ("[CH2-][P+]1(C)CCCC1", "(1-methylphospholan-1-ium-1-yl)methanide"),
        ("CCOC(=O)C=P1(c2ccccc2)CCCC1", "2-ethoxy-2-oxo-1-(1-phenylphospholan-1-ium-1-yl)ethan-1-ide"),
        ("[CH2-][S+]1CCCC1", "(thiolan-1-ium-1-yl)methanide"),
        ("C[P+]1(C)CCCC1", "1,1-dimethylphospholan-1-ium"),
        ("C[S+]1CCCC1", "1-methylthiolan-1-ium"),
        ("C[As+]1(C)CCCC1", "1,1-dimethylarsolan-1-ium"),
        ("[I-].C[S+](C)(C)=O", "trimethyl(oxo)-λ⁴-sulfanium iodide"),
        ("C[S+](C)(=O)CCO", "(2-hydroxyethyl)di(methyl)(oxo)-λ⁴-sulfanium"),
        ("C[S+](=O)(c1ccccc1)N(C)C", "(dimethylamino)(methyl)(oxo)(phenyl)-λ⁴-sulfanium"),
        ("C=S(C)(C)=O", "dimethyl(methylidene)-λ⁶-sulfanone"),
        ("[CH2-][S+](C)(C)=O", "dimethyl(methylidene)-λ⁶-sulfanone"),
        ("O=C([CH-][S+](C)(C)=O)c1ccccc1", "dimethyl(2-oxo-2-phenylethylidene)-λ⁶-sulfanone"),
        ("C(=P(c1ccccc1)(c1ccccc1)c1ccccc1)c1ccc(C=P(c2ccccc2)(c2ccccc2)c2ccccc2)cc1", "(1,4-phenylene)bis[(triphenylphosphaniumyl)methanide]"),
        ("C[N+](C)(C)CCOP(=O)([O-])O", "2-(trimethylazaniumyl)ethyl hydrogen phosphate"),
    ]);
}

/// Arsenic and antimony follow phosphorus, selenium and tellurium follow sulfur, and an ylide's
/// sulfur atom may stand in a group.
#[test]
fn kin_of_phosphorus_and_sulfur() {
    both(&[
        ("C[Se+](C)(C)=O", "trimethyl(oxo)-λ⁴-selanium"),
        ("C[Te+](C)C", "trimethyltellanium"),
        ("[O-]C(=O)C[Te+](C)C", "(dimethyltellaniumyl)acetate"),
        ("C[Se](C)(=O)=C", "dimethyl(methylidene)-λ⁶-selanone"),
        ("C[As](C)(C)=N[Si](C)(C)C", "As,As,As-trimethyl-N-(trimethylsilyl)-λ⁵-arsanimine"),
        ("C[As](C)(C)=NCCO", "2-[(trimethyl-λ⁵-arsanylidene)amino]ethan-1-ol"),
        ("CC(=O)N=[As](C)(C)C", "N-(trimethyl-λ⁵-arsanylidene)acetamide"),
        ("CC(=O)N=[Sb](C)(C)C", "N-(trimethyl-λ⁵-stibanylidene)acetamide"),
        ("CCOC(=O)N=[As](C)(C)C", "ethyl (trimethyl-λ⁵-arsanylidene)carbamate"),
        ("NC(=O)N=[As](C)(C)C", "N-(trimethyl-λ⁵-arsanylidene)urea"),
        ("CP(C)(CCP(C)(C)=Nc1ccccc1)=Nc1ccccc1", "P,P′-(ethane-1,2-diyl)bis(P,P-dimethyl-N-phenyl-λ⁵-phosphanimine)"),
        ("CC(=O)O[As](=O)(O)OC", "methyl hydrogen (acetyloxy)arsonate"),
        ("[Li+].O=[As](OC(C)=O)(OC1CCCCC1)[O-]", "lithium cyclohexyl (acetyloxy)arsonate"),
        ("[Na+].COP([O-])Cl", "sodium methyl phosphorochloridite"),
        ("[K+].[Sb]([O-])(Cl)OC", "potassium methyl stiborochloridite"),
        ("OC(=O)CS(C)(=O)=C", "[methyl(methylidene)(oxo)-λ⁶-sulfanyl]acetic acid"),
        ("OCCS(=C)C", "2-[methyl(methylidene)-λ⁴-sulfanyl]ethan-1-ol"),
        ("N#CCCS(C)=CC", "3-[ethylidene(methyl)-λ⁴-sulfanyl]propanenitrile"),
        ("[Na+].CCOP([O-])OCC", "sodium diethyl phosphite"),
        ("[Na+].CCOP([O-])(OCC)=S", "sodium O,O-diethyl phosphorothioate"),
        ("[Na+].CO[As]([O-])OC", "sodium dimethyl arsorite"),
        ("[Na+].[Na+].C[As](=O)([O-])[O-]", "disodium methylarsonate"),
    ]);
}

/// An inner salt is named on the acid of its anion, the cation being a group in it (P-74.1.3), and
/// an anion alone as its salts name it.
#[test]
fn ions_named_on_their_acid() {
    both(&[
        ("C[N+]1(C)CCC(CC1)OP(=O)([O-])OCCCC", "butyl 1,1-dimethylpiperidin-1-ium-4-yl phosphate"),
        ("[O-]P(=O)(O)OCC[n+]1ccccc1", "2-(pyridin-1-ium-1-yl)ethyl hydrogen phosphate"),
        ("[O-]P(=O)(OC)OCC[n+]1ccccc1", "methyl 2-(pyridin-1-ium-1-yl)ethyl phosphate"),
        ("C[n+]1cccc(c1)COP(=O)([O-])O", "(1-methylpyridin-1-ium-3-yl)methyl hydrogen phosphate"),
        ("C[n+]1cccc(c1)OP(=O)([O-])O", "1-methylpyridin-1-ium-3-yl hydrogen phosphate"),
        ("c1cc[n+](cc1)CCOP(=O)([O-])OP(=O)(O)OC", "O¹-methyl O³-[2-(pyridin-1-ium-1-yl)ethyl] hydrogen diphosphate"),
        ("C[P+](C)(C)CCOP(=O)([O-])OC", "methyl 2-(trimethylphosphaniumyl)ethyl phosphate"),
        ("C[N+](C)(C)CCOP(=O)([O-])OC", "methyl 2-(trimethylazaniumyl)ethyl phosphate"),
        ("c1cc[n+](cc1)CCOS(=O)(=O)[O-]", "2-(pyridin-1-ium-1-yl)ethyl sulfate"),
        ("C[N+](C)(C)CCOS(=O)(=O)[O-]", "2-(trimethylazaniumyl)ethyl sulfate"),
        ("c1cc[n+](cc1)CCP(=O)([O-])OC", "methyl [2-(pyridin-1-ium-1-yl)ethyl]phosphonate"),
        ("c1cc[n+](cc1)CCP(=O)([O-])O", "hydrogen [2-(pyridin-1-ium-1-yl)ethyl]phosphonate"),
        ("C[N+](C)(C)CCP(=O)([O-])O", "hydrogen [2-(trimethylazaniumyl)ethyl]phosphonate"),
        ("c1cc[n+](cc1)CCP(C)(=O)[O-]", "methyl[2-(pyridin-1-ium-1-yl)ethyl]phosphinate"),
        ("C[N+](C)(C)CCP(C)(=O)[O-]", "methyl[2-(trimethylazaniumyl)ethyl]phosphinate"),
        ("C[n+]1ccc(cc1)B(O)[O-]", "hydrogen (1-methylpyridin-1-ium-4-yl)boronate"),
        ("C[N+](C)(C)CCB(O)[O-]", "hydrogen [2-(trimethylazaniumyl)ethyl]boronate"),
        ("C[n+]1ccc(cc1)CP(=O)([O-])[O-]", "[(1-methylpyridin-1-ium-4-yl)methyl]phosphonate"),
        ("C[n+]1ccc(cc1)COP(=O)([O-])[O-]", "(1-methylpyridin-1-ium-4-yl)methyl phosphate"),
        ("C[n+]1ccc(cc1)COP([O-])(=S)OC", "O-methyl O-[(1-methylpyridin-1-ium-4-yl)methyl] phosphorothioate"),
        ("c1cc[n+](cc1)CC[As](=O)([O-])O", "hydrogen [2-(pyridin-1-ium-1-yl)ethyl]arsonate"),
        ("c1cc[n+](cc1)CCC(=O)[O-]", "3-(pyridin-1-ium-1-yl)propanoate"),
        ("[O-]P(=O)(O)OCC[n+]1ccc(cc1)C(N)=O", "2-(4-carbamoylpyridin-1-ium-1-yl)ethyl hydrogen phosphate"),
        ("C[N+]1(CCOP(=O)([O-])OCCCCCC)CCOCC1", "hexyl 2-(4-methylmorpholin-4-ium-4-yl)ethyl phosphate"),
        ("C[N+](C)(C)CCOP(=O)([O-])OCC[n+]1ccccc1", "2-(pyridin-1-ium-1-yl)ethyl 2-(trimethylazaniumyl)ethyl phosphate"),
        ("CCNP(=O)([O-])O", "hydrogen N-ethylphosphoramidate"),
        ("CCNP(=O)([O-])[O-]", "N-ethylphosphoramidate"),
        ("CCP(O)[O-]", "hydrogen ethylphosphonite"),
        ("CCP([O-])[O-]", "ethylphosphonite"),
        ("CCB(O)[O-]", "hydrogen ethylboronate"),
        ("CCB([O-])[O-]", "ethylboronate"),
        ("CCB(C)[O-]", "ethyl(methyl)borinate"),
        ("CCP(C)[O-]", "ethyl(methyl)phosphinite"),
        ("CC[As](=O)([O-])O", "hydrogen ethylarsonate"),
        ("CC[As](C)(=O)[O-]", "ethyl(methyl)arsinate"),
        ("COP([O-])(=S)OC", "O,O-dimethyl phosphorothioate"),
        ("CCOP(=O)([O-])N", "ethyl phosphoramidate"),
        ("CCNP(=O)(OC)[O-]", "methyl N-ethylphosphoramidate"),
        ("C[N+](C)(C)CCNP(=O)([O-])OC", "methyl N-[2-(trimethylazaniumyl)ethyl]phosphoramidate"),
        ("c1cc[n+](cc1)CCNP(=O)([O-])OC", "methyl N-[2-(pyridin-1-ium-1-yl)ethyl]phosphoramidate"),
        ("C[N+](C)(C)CCNP(=O)([O-])O", "hydrogen N-[2-(trimethylazaniumyl)ethyl]phosphoramidate"),
        ("C[N+](C)(C)CCB(C)[O-]", "methyl[2-(trimethylazaniumyl)ethyl]borinate"),
        ("C[N+](C)(C)CC[As](C)(=O)[O-]", "methyl[2-(trimethylazaniumyl)ethyl]arsinate"),
        ("C[N+](C)(C)CC[As](=O)(O)[O-]", "hydrogen [2-(trimethylazaniumyl)ethyl]arsonate"),
        ("C[N+](C)(C)CCOP([O-])(=S)OC", "O-methyl O-[2-(trimethylazaniumyl)ethyl] phosphorothioate"),
        ("C[N+](C)(C)CCSP(=O)([O-])OC", "O-methyl S-[2-(trimethylazaniumyl)ethyl] phosphorothioate"),
        ("C[NH2+]CCOP(=O)([O-])OC", "methyl 2-(methylazaniumyl)ethyl phosphate"),
        ("[NH3+]CCOP(=O)([O-])O", "2-azaniumylethyl hydrogen phosphate"),
        ("[NH3+]CCP(=O)([O-])O", "hydrogen (2-azaniumylethyl)phosphonate"),
        ("[NH3+]CP(C)(=O)[O-]", "(azaniumylmethyl)(methyl)phosphinate"),
        ("C1C[NH2+]CCN1CCOP(=O)([O-])O", "2-(piperazin-4-ium-1-yl)ethyl hydrogen phosphate"),
        ("C[N+](C)(C)CCOP(=O)([O-])OP(=O)([O-])OCC[N+](C)(C)C", "O¹,O³-bis[2-(trimethylazaniumyl)ethyl] diphosphate"),
        ("C[N+](C)(C)CCOP(=O)([O-])OP(=O)(O)O", "2-(trimethylazaniumyl)ethyl dihydrogen diphosphate"),
        ("C[S+](C)CCP(C)(=O)[O-]", "[2-(dimethylsulfaniumyl)ethyl](methyl)phosphinate"),
        ("C[P+](C)(C)CCP(=O)([O-])O", "hydrogen [2-(trimethylphosphaniumyl)ethyl]phosphonate"),
        ("C[P+](C)(C)CCS(=O)(=O)[O-]", "2-(trimethylphosphaniumyl)ethane-1-sulfonate"),
        ("C[n+]1ccc(cc1)NP(=O)([O-])OC", "methyl N-(1-methylpyridin-1-ium-4-yl)phosphoramidate"),
        ("[Na+].C[N+](C)(C)CCOP(=O)([O-])[O-]", "sodium 2-(trimethylazaniumyl)ethyl phosphate"),
        ("[Na+].c1cc[n+](cc1)CCOP(=O)([O-])[O-]", "sodium 2-(pyridin-1-ium-1-yl)ethyl phosphate"),
        ("[Na+].c1cc[n+](cc1)CCOP(=O)([O-])OP(=O)([O-])OC", "sodium O¹-methyl O³-[2-(pyridin-1-ium-1-yl)ethyl] diphosphate"),
        ("CCOB(O)[O-]", "ethyl hydrogen borate"),
        ("[Na+].CCOB(O)[O-]", "sodium ethyl hydrogen borate"),
        ("CCOB([O-])OCC", "diethyl borate"),
        ("[Na+].CCOP([O-])(=S)Oc1ccc(cc1)[N+](=O)[O-]", "sodium O-ethyl O-(4-nitrophenyl) phosphorothioate"),
        ("CCOP(O)(=S)Oc1ccc(cc1)[N+](=O)[O-]", "O-ethyl O-(4-nitrophenyl) hydrogen phosphorothioate"),
        ("COP(O)(=O)NCC[N+](=O)[O-]", "methyl hydrogen N-(2-nitroethyl)phosphoramidate"),
        ("[O-]P(=O)([O-])CCN(C)CCCP(=O)(O)O.[K+].[K+]", "dipotassium {2-[methyl(3-phosphonopropyl)amino]ethyl}phosphonate"),
    ]);
}

/// Hydroxylamine and oximes on acids of phosphorus: their oxygen begins a prefix (P-68.3.1.1.1.2).
#[test]
fn hydroxylamine_esters_of_such_acids() {
    both(&[
        ("NOP(C)(C)=O", "(aminooxy)di(methyl)-λ⁵-phosphanone"),
        ("NOP(=O)(OC)OC", "dimethyl (aminooxy)phosphonate"),
        ("CC(C)=NOP(=O)(OCC)OCC", "diethyl {[(propan-2-ylidene)amino]oxy}phosphonate"),
        ("CC(C)=NOP(C)(C)=O", "dimethyl{[(propan-2-ylidene)amino]oxy}-λ⁵-phosphanone"),
        ("CCOP(=S)(OCC)ON=C(C#N)c1ccccc1", "O,O-diethyl ({[(Ξ)-cyano(phenyl)methylidene]amino}oxy)phosphonothioate"),
        ("CN(C)OP(=O)(OC)OC", "dimethyl [(dimethylamino)oxy]phosphonate"),
    ]);
}

/// Older and everyday names of these compounds, each with the structure it is read as.
#[test]
fn older_names_of_these_compounds() {
    read_as(&[
        ("trimethylsulfoxonium iodide", "[I-].C[S+](C)(C)=O"),
        ("trimethyloxosulfonium bromide", "[Br-].C[S+](C)(C)=O"),
        ("diethylphosphoric acid", "CCOP(=O)(O)OCC"),
        ("bis(2-ethylhexyl)phosphoric acid", "CCCCC(CC)COP(=O)(O)OCC(CC)CCCC"),
        ("acetic (ethyl phosphoric) anhydride", "CCOP(=O)(O)OC(C)=O"),
        ("diethyl borate", "CCOB([O-])OCC"),
        ("phenylboronate", "[O-]B([O-])c1ccccc1"),
        ("dimethylsulfoxonium methylide", "C=S(C)(C)=O"),
        ("arsenic acid", "O[As](=O)(O)O"),
        ("arsenous acid", "O[As](O)O"),
        ("antimonic acid", "O[Sb](=O)(O)O"),
        ("triethyl arsenate", "CCO[As](=O)(OCC)OCC"),
        ("trimethyl arsenite", "CO[As](OC)OC"),
        ("triethyl antimonite", "CCO[Sb](OCC)OCC"),
        ("sodium dihydrogen arsenate", "[Na+].O[As](=O)(O)[O-]"),
        ("N-phenyltriphenylphosphinimine", "c1ccccc1N=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("triphenylphosphine imide", "N=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("N-(trimethylsilyl)triphenylphosphoranimine", "C[Si](C)(C)N=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("N,N'-ethylenebis(triphenylphosphinimine)", "c1ccccc1P(c1ccccc1)(c1ccccc1)=NCCN=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("N,N'-ethylenebis(stearamide)", "CCCCCCCCCCCCCCCCCC(=O)NCCNC(=O)CCCCCCCCCCCCCCCCC"),
        ("N,N'-hexamethylenebis(acetamide)", "CC(=O)NCCCCCCNC(C)=O"),
        ("4,4'-trimethylenedipyridine", "c1cnccc1CCCc1ccncc1"),
        ("adenosine 5'-O-(3-thiotriphosphate)", "Nc1ncnc2n(cnc12)[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)OP(=S)(O)O)[C@@H](O)[C@H]1O"),
        ("tetrabutyl pyrophosphate", "CCCCOP(=O)(OCCCC)OP(=O)(OCCCC)OCCCC"),
        ("pentasodium tripolyphosphate", "[Na+].[Na+].[Na+].[Na+].[Na+].[O-]P(=O)([O-])OP(=O)([O-])OP(=O)([O-])[O-]"),
        ("tetrasodium pyrophosphate", "[Na+].[Na+].[Na+].[Na+].[O-]P(=O)([O-])OP(=O)([O-])[O-]"),
        ("pyrosulfuric acid", "OS(=O)(=O)OS(=O)(=O)O"),
        ("pyrophosphoryl chloride", "ClP(Cl)(=O)OP(Cl)(Cl)=O"),
        ("octamethylpyrophosphoramide", "CN(C)P(=O)(N(C)C)OP(=O)(N(C)C)N(C)C"),
        ("O,O,O,O-tetraethyl dithiopyrophosphate", "CCOP(=S)(OCC)OP(=S)(OCC)OCC"),
        ("tris(trimethylsilyl) phosphite", "C[Si](C)(C)OP(O[Si](C)(C)C)O[Si](C)(C)C"),
        ("trimethylsilyl triflate", "C[Si](C)(C)OS(=O)(=O)C(F)(F)F"),
        ("diethyl phosphorocyanidate", "CCOP(=O)(C#N)OCC"),
        ("methylenetriphenylphosphorane", "C=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("(ethoxycarbonylmethylene)triphenylphosphorane", "CCOC(=O)C=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("hexaphenylcarbodiphosphorane", "c1ccccc1P(c1ccccc1)(c1ccccc1)=C=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("tetraethyl methylenediphosphonate", "CCOP(=O)(OCC)CP(=O)(OCC)OCC"),
        ("sulfur hexafluoride", "FS(F)(F)(F)(F)F"),
        // The groups of onium ions by their older words, with and without marks.
        ("(dimethylsulfonio)acetate", "C[S+](C)CC(=O)[O-]"),
        ("3-dimethylsulfoniopropanoate", "C[S+](C)CCC(=O)[O-]"),
        ("2-trimethylarsoniumylacetate", "C[As+](C)(C)CC(=O)[O-]"),
        ("4-trimethylammoniobutyrate", "C[N+](C)(C)CCCC(=O)[O-]"),
        ("2-(phenyliodonio)benzoate", "c1ccccc1[I+]c1ccccc1C(=O)[O-]"),
        ("trimethyltelluronium iodide", "C[Te+](C)C.[I-]"),
        ("trimethylselenoxonium iodide", "C[Se+](C)(C)=O.[I-]"),
        ("triphenylarsine imide", "N=[As](c1ccccc1)(c1ccccc1)c1ccccc1"),
        // Esters, oxides and salts in one word.
        ("dimethylmethylphosphonate", "CP(=O)(OC)OC"),
        ("diethylbenzylphosphonate", "CCOP(=O)(OCC)Cc1ccccc1"),
        ("diethylcyanomethylphosphonate", "CCOP(=O)(OCC)CC#N"),
        ("triethylphosphonoacetate", "CCOC(=O)CP(=O)(OCC)OCC"),
        ("tetraethylorthosilicate", "CCO[Si](OCC)(OCC)OCC"),
        ("triethylcitrate", "CCOC(=O)CC(O)(CC(=O)OCC)C(=O)OCC"),
        ("sodium dodecylsulfate", "[Na+].CCCCCCCCCCCCOS(=O)(=O)[O-]"),
        ("trimethylsulfonium methylsulfate", "C[S+](C)C.COS(=O)(=O)[O-]"),
        ("triphenylphosphineoxide", "O=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("methyltriphenylphosphoniumbromide", "[Br-].C[P+](c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("1,2-bis(diphenylphosphino)ethane dioxide", "O=P(c1ccccc1)(c1ccccc1)CCP(=O)(c1ccccc1)c1ccccc1"),
        ("phenyl phosphinic acid", "O=P(O)c1ccccc1"),
        ("diethyldithiophosphoric acid", "CCOP(=S)(S)OCC"),
        ("zinc diethyldithiophosphate", "[Zn+2].CCOP(=S)([S-])OCC.CCOP(=S)([S-])OCC"),
        ("tributyl phosphorotrithioate", "CCCCSP(=O)(SCCCC)SCCCC"),
        ("diethylphosphite", "CCOP(=O)OCC"),
        ("sodium diethylphosphite", "[Na+].CCOP([O-])OCC"),
        ("ethyl(methyl)phosphinate", "CCP(C)(=O)[O-]"),
        ("monosodium methyl arsonate", "[Na+].C[As](=O)(O)[O-]"),
        ("sodium diphenyl phosphinate", "[Na+].O=P([O-])(c1ccccc1)c1ccccc1"),
        ("sodium ethyl phosphonate", "[Na+].CCOP(=O)[O-]"),
        ("sodium S-ethyl thiosulfate", "[Na+].CCSS(=O)(=O)[O-]"),
        ("dimethylsulfonio(phenyl)methanide", "C[S+](C)[CH-]c1ccccc1"),
        ("triphenylarsineoxide", "O=[As](c1ccccc1)(c1ccccc1)c1ccccc1"),
        ("diethyl thiophosphoryl chloride", "CCOP(=S)(Cl)OCC"),
        ("BOP-Cl", "O=C1OCCN1P(=O)(Cl)N1CCOC1=O"),
    ]);
}

/// Units after the word of a chain without a number: amides and amines by their nitrogen atom,
/// acids as esters of the diol, rings with several places not at all.
#[test]
fn units_without_a_number() {
    read_as(&[
        ("ethylenebis(stearamide)", "CCCCCCCCCCCCCCCCCC(=O)NCCNC(=O)CCCCCCCCCCCCCCCCC"),
        ("methylenebisacrylamide", "C=CC(=O)NCNC(=O)C=C"),
        ("ethylenedimorpholine", "C1COCCN1CCN1CCOCC1"),
        ("ethylenedianiline", "c1ccccc1NCCNc1ccccc1"),
        ("ethylenediacetate", "CC(=O)OCCOC(C)=O"),
        ("ethylenebis(methacrylate)", "CC(=C)C(=O)OCCOC(=O)C(C)=C"),
        ("trimethylene dibromide", "BrCCCBr"),
        ("2,2'-ethylenedioxydiethanol", "OCCOCCOCCO"),
        ("ethylenebis(dithiocarbamate)", "[S-]C(=S)NCCNC(=S)[S-]"),
        ("1,1'-fumaroyldipiperidine", "O=C(/C=C/C(=O)N1CCCCC1)N1CCCCC1"),
        ("1,1'-maleoyldipiperidine", "O=C(/C=C\\C(=O)N1CCCCC1)N1CCCCC1"),
        ("diethyl O,O'-(ethane-1,2-diyl)bis(phosphonate)", "CCOP(=O)OCCOP(=O)OCC"),
        ("p-phenylenediacetic acid", "OC(=O)Cc1ccc(CC(=O)O)cc1"),
    ]);
    for name in ["ethylenebispiperidine", "methylenebis(pyridine)", "trimethylenebis(benzoic acid)"] {
        assert!(crate::apart::typed_name(name).is_err(), "{name}");
    }
}

/// Names as indexes of compounds have them, the parent first.
#[test]
fn names_of_an_index() {
    read_as(&[
        ("Phosphorothioic acid, O,O-diethyl O-(4-nitrophenyl) ester", "CCOP(=S)(OCC)Oc1ccc(cc1)[N+](=O)[O-]"),
        ("Phosphorothioic acid, O-ethyl O-(4-nitrophenyl) ester", "CCOP(O)(=S)Oc1ccc(cc1)[N+](=O)[O-]"),
        ("Phosphoric acid, 2,2-dichloroethenyl dimethyl ester", "COP(=O)(OC)OC=C(Cl)Cl"),
        ("Phosphoric acid, diethyl ester", "CCOP(=O)(O)OCC"),
        ("Phosphoric acid, diethyl ester, sodium salt (1:1)", "[Na+].CCOP(=O)([O-])OCC"),
        ("Phosphonic acid, P-methyl-, sodium salt (1:1)", "[Na+].CP(=O)(O)[O-]"),
        ("Phosphonic acid, P,P'-(1-hydroxyethylidene)bis-, sodium salt (1:2)", "[Na+].[Na+].CC(O)(P(=O)(O)[O-])P(=O)(O)[O-]"),
        ("Diphosphoric acid, P-ethyl ester", "CCOP(=O)(O)OP(=O)(O)O"),
        ("Diphosphoric acid, tetrasodium salt", "[Na+].[Na+].[Na+].[Na+].[O-]P(=O)([O-])OP(=O)([O-])[O-]"),
        ("Butanedioic acid, 1-ethyl ester", "CCOC(=O)CCC(=O)O"),
        ("Carbonic acid, 2,2-dichloroethyl methyl ester", "COC(=O)OCC(Cl)Cl"),
        ("Acetic acid, 2,4-dichlorophenyl ester", "CC(=O)Oc1ccc(Cl)cc1Cl"),
    ]);
}

/// Nucleotides by their abbreviations and usual names, with something in place of an oxygen atom,
/// a label or the letter of a phosphorus atom.
#[test]
fn nucleotides_by_their_usual_names() {
    const ADENOSINE: &str = "[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1O";
    let of_adenosine = |chain: &str| format!("{chain}OC{ADENOSINE}");
    let rows = [
        ("ATP", of_adenosine("OP(=O)(O)OP(=O)(O)OP(=O)(O)")),
        ("ATPγS", of_adenosine("OP(=S)(O)OP(=O)(O)OP(=O)(O)")),
        ("AMP-PNP", of_adenosine("OP(=O)(O)NP(=O)(O)OP(=O)(O)")),
        ("AMP-PCP", of_adenosine("OP(=O)(O)CP(=O)(O)OP(=O)(O)")),
        ("adenosine 5'-O-(3-thiotriphosphate)", of_adenosine("OP(=S)(O)OP(=O)(O)OP(=O)(O)")),
        ("[γ-32P]ATP", of_adenosine("O[32P](=O)(O)OP(=O)(O)OP(=O)(O)")),
        ("dGMP", "OP(=O)(O)OC[C@H]1O[C@@H](n2cnc3c(=O)[nH]c(N)nc32)C[C@@H]1O".to_string()),
        ("ddCTP", "OP(=O)(O)OP(=O)(O)OP(=O)(O)OC[C@@H]1CC[C@H](n2ccc(N)nc2=O)O1".to_string()),
    ];
    let rows: Vec<(&str, &str)> = rows.iter().map(|r| (r.0, r.1.as_str())).collect();
    read_as(&rows);
    // The two letters give two compounds, and the names have them.
    let own = |name: &str| crate::names::structure_names(&crate::apart::typed_name(name).unwrap()).0.unwrap();
    let (r, s) = (own("(Rp)-adenosine 5'-O-(1-thiotriphosphate)"), own("(Sp)-adenosine 5'-O-(1-thiotriphosphate)"));
    assert!(r.contains("(1R)-1-thiotriphosphate") && s.contains("(1S)-1-thiotriphosphate"), "{r}\n{s}");
}

/// Of several acids in a salt the one with the charge names it, and the word "hydrogen" counts the
/// hydrogen atoms of that one alone (P-41, P-65.6.2.3.2).
#[test]
fn salts_of_the_acid_with_the_charge() {
    both(&[
        ("[Na+].OB(O)CCOP(=O)([O-])O", "sodium 2-boronoethyl hydrogen phosphate"),
        ("[Na+].CCOP(=O)([O-])CC[As](=O)(O)O", "sodium ethyl (2-arsonoethyl)phosphonate"),
        ("[Na+].OP(=O)(O)CC(C)OP(=O)([O-])O", "sodium 1-phosphonopropan-2-yl hydrogen phosphate"),
        ("[Na+].[Na+].OP(=O)(O)OCCOP(=O)([O-])[O-]", "disodium 2-(phosphonooxy)ethyl phosphate"),
        ("[Na+].CCOP(=O)([O-])CP(=O)(OCC)OCC", "sodium ethyl [(diethoxyphosphoryl)methyl]phosphonate"),
        ("[Na+].OP(=O)(O)OCCOS(=O)(=O)[O-]", "sodium 2-(phosphonooxy)ethyl sulfate"),
        ("[Na+].O[As](=O)(O)CCB([O-])O", "sodium hydrogen (2-arsonoethyl)boronate"),
        ("[Na+].OB(O)CCB([O-])O", "sodium trihydrogen (ethane-1,2-diyl)bis(boronate)"),
        ("[Na+].OP(=O)(O)Oc1ccc(cc1)P(=S)([O-])O", "sodium hydrogen [4-(phosphonooxy)phenyl]phosphonothioate"),
        ("C[P+](C)(C)CCSP(=O)([O-])OC", "O-methyl S-[2-(trimethylphosphaniumyl)ethyl] phosphorothioate"),
        ("[Na+].P(=[Se])(O)([O-])SCC", "sodium S-ethyl hydrogen phosphoroselenothioate"),
        ("[Na+].OP([O-])O", "sodium dihydrogen phosphite"),
        ("[Na+].[Na+].[Na+].[O-]P([O-])[O-]", "trisodium phosphite"),
        ("[Na+].P(=O)([O-])(S)O", "sodium O,S-dihydrogen phosphorothioate"),
        ("[NH4+].O=S(=O)(S)[O-]", "ammonium hydrogen thiosulfate"),
        ("[K+].P(SCCCC)([S-])SCC", "potassium butyl ethyl phosphorotrithioite"),
    ]);
    // (Reading the ion of a boronic acid must not ask for the same ion again.)
    read_as(&[
        ("(ethane-1,2-diyl)bis(hydrogen boronate)", "OB([O-])CCB([O-])O"),
        ("disodium phosphite", "[Na+].[Na+].[O-][PH](=O)[O-]"),
        ("diammonium S-(4-carboxyphenyl) phosphorotrithioate", "[NH4+].[NH4+].P(=S)([S-])([O-])Sc1ccc(C(=O)O)cc1"),
        ("sodium dibutyl phosphorotrithioate", "[Na+].CCCCSP(=O)([S-])SCCCC"),
    ]);
}

/// Older and shorter names of acids, their salts and esters.
#[test]
fn acids_and_salts_under_older_names() {
    read_as(&[
        ("disodium phosphate", "[Na+].[Na+].OP(=O)([O-])[O-]"),
        ("sodium phosphate, dibasic, heptahydrate", "[Na+].[Na+].OP(=O)([O-])[O-].O.O.O.O.O.O.O"),
        ("4-methyl hydrogen 2-methylidenebutanedioate", "COC(=O)CC(=C)C(=O)O"),
        ("Phthalic acid, di-n-butyl ester", "CCCCOC(=O)c1ccccc1C(=O)OCCCC"),
        ("Phosphoric acid, 2-methylpropyl ester", "CC(C)COP(=O)(O)O"),
        ("Glycine, ethyl ester, hydrochloride", "CCOC(=O)CN.Cl"),
        ("p-nitrophenyl trihydrogen diphosphate", "OP(O)(=O)OP(=O)(O)Oc1ccc(cc1)[N+](=O)[O-]"),
        ("p,p'-methylenedianiline", "Nc1ccc(cc1)Cc1ccc(N)cc1"),
        ("P,P'-methylenebis(phosphonic acid)", "OP(O)(=O)CP(=O)(O)O"),
        ("diethylthiophosphonate", "CCOP(=S)OCC"),
        ("p-chlorophenylphosphonodithioate", "[S-]P([O-])(=S)c1ccc(Cl)cc1"),
        ("o-phenylenediaminetetraacetic acid", "OC(=O)CN(CC(=O)O)c1ccccc1N(CC(=O)O)CC(=O)O"),
        ("potassium phenyltrifluoroborate", "[K+].F[B-](F)(F)c1ccccc1"),
        ("methyl methanethiosulfonate", "CSS(C)(=O)=O"),
        ("potassium p-toluenethiosulfonate", "[K+].Cc1ccc(cc1)S(=O)(=O)[S-]"),
        ("N-benzyliminodiacetic acid", "OC(=O)CN(Cc1ccccc1)CC(=O)O"),
        ("dimethyl p-phenylenediacetate", "COC(=O)Cc1ccc(cc1)CC(=O)OC"),
        ("diethyl sodium sulfosuccinate", "[Na+].CCOC(=O)CC(C(=O)OCC)S(=O)(=O)[O-]"),
        ("4-toluenesulfinic acid", "Cc1ccc(cc1)S(=O)O"),
    ]);
}

/// Esters of a diol with one acid group, which close a ring, under the diol's older word; index
/// names of salts with a metal of two charges; and names in which a group takes every free place.
#[test]
fn rings_salts_and_filled_places() {
    read_as(&[
        ("ethylene sulfite", "O=S1OCCO1"),
        ("trimethylene sulfate", "O=S1(=O)OCCCO1"),
        ("methyl ethylene phosphate", "COP1(=O)OCCO1"),
        ("ethylene ethyl phosphate", "CCOP1(=O)OCCO1"),
        ("ethylene chlorophosphite", "ClP1OCCO1"),
        ("o-phenylene phosphorochloridate", "O=P1(Cl)Oc2ccccc2O1"),
        ("ethylene phenylphosphonate", "O=P1(c2ccccc2)OCCO1"),
        ("ethylene diacetate", "CC(=O)OCCOC(C)=O"),
        ("Acetic acid, calcium salt (2:1)", "[Ca+2].CC(=O)[O-].CC(=O)[O-]"),
        ("Phosphoric acid, diethyl ester, calcium salt (2:1)", "[Ca+2].CCOP(=O)([O-])OCC.CCOP(=O)([O-])OCC"),
        ("tetramethyl[2,2′-bipyrimidine]-5,5′-dicarboxylic acid", "Cc1nc(nc(C)c1C(=O)O)-c1nc(C)c(C(=O)O)c(C)n1"),
        ("hexafluoro-2,2'-bipyrimidine", "Fc1nc(nc(F)c1F)-c1nc(F)c(F)c(F)n1"),
        ("диэтилтетраметил[2,2′-бипиримидин]-5,5′-дикарбоксилат", "Cc1nc(nc(C)c1C(=O)OCC)-c1nc(C)c(C(=O)OCC)c(C)n1"),
        ("диэтилгидрофосфит", "CCOP(O)OCC"),
        ("метил(фенил)фосфинат", "CP(=O)([O-])c1ccccc1"),
    ]);
    // (Two acids to one calcium ion leave a hydrogen atom that this name does not say.)
    assert!(crate::apart::typed_name("Butanedioic acid, calcium salt (2:1)").is_err());
    assert!(crate::apart::typed_name("dimethyl-2,2'-bipyrimidine").is_err());
    assert!(crate::apart::typed_name("catechol sulfate").is_err());
}

/// Index names of esters, which say the places of their groups, and older names of chains with
/// the number in front.
#[test]
fn places_in_index_names_and_older_chains() {
    read_as(&[
        ("[2,2'-Bipyridine]-4,4'-dicarboxylic acid, 4,4'-dimethyl ester", "COC(=O)c1ccnc(c1)-c1cc(ccn1)C(=O)OC"),
        ("[1,1'-Biphenyl]-3,4'-dicarboxylic acid, 4'-methyl ester", "COC(=O)c1ccc(cc1)-c1cccc(c1)C(=O)O"),
        ("1,2,4,5-Benzenetetracarboxylic acid, 1,4-dimethyl ester", "COC(=O)c1cc(C(=O)O)c(cc1C(=O)O)C(=O)OC"),
        ("1,2,4-Benzenetricarboxylic acid, 1,2-diethyl 4-methyl ester", "CCOC(=O)c1ccc(cc1C(=O)OCC)C(=O)OC"),
        ("1,4-dimethyl dihydrogen benzene-1,2,4,5-tetracarboxylate", "COC(=O)c1cc(C(=O)O)c(cc1C(=O)O)C(=O)OC"),
        ("Benzoic acid, 4,4'-oxybis-, 1,1'-diethyl ester", "CCOC(=O)c1ccc(cc1)Oc1ccc(cc1)C(=O)OCC"),
        ("Benzoic acid, 2,2'-dithiobis-, dimethyl ester", "COC(=O)c1ccccc1SSc1ccccc1C(=O)OC"),
        ("2-Butenedioic acid (2Z)-, 1,4-dibutyl ester", "CCCCOC(=O)/C=C\\C(=O)OCCCC"),
        ("Boric acid (H3BO3), trimethyl ester", "COB(OC)OC"),
        ("9-Octadecenoic acid (9Z)-, methyl ester", "CCCCCCCC/C=C\\CCCCCCCC(=O)OC"),
        ("(Z,Z)-9,12-octadecadienoic acid", "CCCCC/C=C\\C/C=C\\CCCCCCCC(=O)O"),
        ("5,8,11,14,17-eicosapentaenoic acid", "CCC=CCC=CCC=CCC=CCC=CCCCC(=O)O"),
        ("9-octadecenamide", "CCCCCCCCC=CCCCCCCCC(N)=O"),
    ]);
    // (Two of four like groups, or of three unlike ones: which?)
    assert!(crate::apart::typed_name("1,2,4,5-Benzenetetracarboxylic acid, dimethyl ester").is_err());
    assert!(crate::apart::typed_name("1,2,4-Benzenetricarboxylic acid, dimethyl ester").is_err());
}

/// Unlike letters or words of the double bonds of a chain, whose numbers stand behind them.
#[test]
fn letters_of_polyenes_without_numbers() {
    read_as(&[
        ("ethyl (E,Z)-2,4-decadienoate", "CCCCC/C=C\\C=C\\C(=O)OCC"),
        ("2,4-Decadienoic acid, ethyl ester, (E,Z)-", "CCCCC/C=C\\C=C\\C(=O)OCC"),
        ("trans,cis-2,6-nonadienal", "CC/C=C\\CC/C=C/C=O"),
        ("trans-2,cis-6-nonadienal", "CC/C=C\\CC/C=C/C=O"),
        ("cis-9,trans-11-octadecadienoic acid", "CCCCCC/C=C/C=C\\CCCCCCCC(=O)O"),
        ("(Z,E)-9,12-tetradecadienyl acetate", "CC(=O)OCCCCCCCC/C=C\\C/C=C/C"),
        ("(E,Z)-N-isobutyl-2,4-decadienamide", "CCCCC/C=C\\C=C\\C(=O)NCC(C)C"),
        ("(Z,E)-3,7,11-trimethyl-2,6,10-dodecatrien-1-ol", "OC/C=C(/C)CC/C=C(C)/CCC=C(C)C"),
        ("all-cis-5,8,11,14-eicosatetraenoic acid", "CCCCC/C=C\\C/C=C\\C/C=C\\C/C=C\\CCCC(=O)O"),
        ("all-trans-3,7,11-trimethyl-2,6,10-dodecatrien-1-ol", "OC/C=C(C)/CC/C=C(C)/CCC=C(C)C"),
    ]);
    // (With its configuration, which `same_structure` does not look at.)
    for (name, own) in [("(E,Z)-2,4-decadienoic acid", "(2E,4Z)-deca-2,4-dienoic acid"), ("(Z,E,E)-2,4,6-octatrienoic acid", "(2Z,4E,6E)-octa-2,4,6-trienoic acid")] {
        let d = crate::apart::typed_name(name).unwrap();
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(own), "{name}");
    }
}

/// Two or more acids in an ion: the one with the charge names it, or of several with charges the
/// one that the neutral compound is named on (P-41, P-65.6.2.3).
#[test]
fn ions_of_two_unlike_acids() {
    both(&[
        ("[Na+].[Na+].OP(=O)(O)CCOP(=O)([O-])OP(=O)([O-])O", "disodium 2-phosphonoethyl hydrogen diphosphate"),
        ("[Na+].OB(O)CCOP(=O)([O-])OP(=O)(O)O", "sodium 2-boronoethyl dihydrogen diphosphate"),
        ("[K+].CP(=O)([O-])CCOS(=O)(=O)O", "potassium methyl[2-(sulfooxy)ethyl]phosphinate"),
        ("[Na+].OB(O)CCSS(=O)(=O)[O-]", "sodium S-(2-boronoethyl) sulfurothioate"),
        ("[Na+].OS(=O)(=O)CCSS(=O)(=O)[O-]", "sodium S-(2-sulfoethyl) sulfurothioate"),
        ("[Na+].[Na+].OP(=O)(O)CCNP(=O)([O-])[O-]", "disodium N-(2-phosphonoethyl)phosphoramidate"),
        ("[Na+].[Na+].OP(=O)(O)NCCNP(=O)([O-])[O-]", "disodium N-[2-(phosphonoamino)ethyl]phosphoramidate"),
        ("[Na+].[Na+].OP(=O)([O-])NCCNP(=O)([O-])O", "disodium dihydrogen N,N′-(ethane-1,2-diyl)bis(phosphoramidate)"),
        ("[Na+].[Na+].OP(=O)(O)CCSP(=O)([O-])[O-]", "disodium S-(2-phosphonoethyl) phosphorothioate"),
        ("[Na+].OP(=O)(O)CCOP([O-])OCCP(=O)(O)O", "sodium bis(2-phosphonoethyl) phosphite"),
        ("[K+].OP(=O)(O)NCCOP(O)[O-]", "potassium 2-(phosphonoamino)ethyl hydrogen phosphite"),
        ("[Ca+2].CCOP([O-])O.CCOP([O-])O", "calcium bis(ethyl hydrogen phosphite)"),
        ("[Na+].[Na+].[Na+].O=P([O-])([O-])CCS(=O)(=O)[O-]", "trisodium 2-phosphonatoethane-1-sulfonate"),
        ("[Na+].[Na+].[Na+].[Na+].O=P([O-])([O-])Oc1ccc(COP(=O)([O-])[O-])cc1", "tetrasodium 4-[(phosphonatooxy)methyl]phenyl phosphate"),
        ("[Na+].[Na+].[Na+].[Na+].[Na+].O=P([O-])([O-])OCCOP(=O)([O-])OP(=O)([O-])[O-]", "pentasodium 2-(phosphonatooxy)ethyl diphosphate"),
        ("OS(=O)(=O)OCc1ccc(OS(=O)(=O)O)cc1", "4-[(sulfooxy)methyl]phenyl hydrogen sulfate"),
        ("CC(C)OS(=O)(=O)OCCCCOS(=O)OC", "4-[(methoxysulfinyl)oxy]butyl propan-2-yl sulfate"),
    ]);
    // (A group on a metal, with an acid group of its own.)
    both(&[("OC(=O)c1ccccc1[Hg]Cl", "(2-carboxyphenyl)chloridomercury(II)"), ("OC(=O)c1ccccc1[Hg]c1ccccc1C(O)=O", "bis(2-carboxyphenyl)mercury(II)")]);
    // (Where the acids are alike and each has a charge, the name does not say which of them has the
    // hydrogen atom.)
    for smi in ["[Na+].[Na+].[Na+].CC(OP(=O)([O-])O)COP(=O)([O-])[O-]", "[Na+].[Na+].[Na+].CC(OP(=O)([O-])[O-])COP(=O)([O-])O"] {
        let own = crate::names::structure_names(&crate::formats::parse_smiles(smi).unwrap()).0;
        assert_eq!(own.as_deref(), Some("trisodium hydrogen propane-1,2-diyl bis(phosphate)"), "{smi}");
    }
}

/// The numbering of a row of acid atoms does not depend on the end the drawing starts from: like
/// groups at both ends have their letters in order.
#[test]
fn rows_of_acid_atoms_drawn_from_either_end() {
    both(&[
        ("CCSP(=O)(O)OP(=S)(O)OCC", "O¹,S³-diethyl dihydrogen 1,3-dithiodiphosphate"),
        ("CCOP(=S)(O)OP(=O)(O)SCC", "O¹,S³-diethyl dihydrogen 1,3-dithiodiphosphate"),
        ("CCSP(=O)(O)OP(=O)(S)OCC", "O¹,S³-diethyl S¹-hydrogen hydrogen 1,3-dithiodiphosphate"),
        ("CCOP(=O)(S)OP(=O)(O)SCC", "O¹,S³-diethyl S¹-hydrogen hydrogen 1,3-dithiodiphosphate"),
        ("CCSP(=O)(O)OP(=S)(O)OP(=S)(O)OCC", "O¹,S⁵-diethyl trihydrogen 1,3,5-trithiotriphosphate"),
        ("CCOP(=S)(O)OP(=S)(O)OP(=O)(O)SCC", "O¹,S⁵-diethyl trihydrogen 1,3,5-trithiotriphosphate"),
    ]);
}

/// Two like radicals or ions on one middle group: the unit is the radical's own parent, and its
/// name has the number of the atom that is joined where it has more than one (P-71.4, P-73.5.1).
#[test]
fn like_radicals_on_one_middle_group() {
    let rows = [
        ("[c]1ccc(cc1)-c1ccc(cc1)-c1cc[c]cc1", "[1¹,2¹:2⁴,3¹-terphenyl]-1⁴,3⁴-diyl"),
        ("[c]1ccccc1-c1cccc(c1)-c1[c]cccc1", "[1¹,2¹:2³,3¹-terphenyl]-1²,3²-diyl"),
        ("COc1cc(cc[c]1)-c1cccc(c1C)-c1cc[c]c(OC)c1", "1³,3³-dimethoxy-2²-methyl[1¹,2¹:2³,3¹-terphenyl]-1⁴,3⁴-diyl"),
        ("[c]1ccc(cc1)Oc1cc[c]cc1", "4,4′-oxydiphenyl"),
        ("[c]1cccc(c1)CCc1c[c]ccc1", "3,3′-(ethane-1,2-diyl)diphenyl"),
        ("COc1cc(cc[c]1)Oc1cc[c]c(OC)c1", "4,4′-oxybis(2-methoxyphenyl)"),
        ("[c]1ccc(cc1)SSc1cc[c]cc1", "4,4′-disulfanediyldiphenyl"),
        ("[CH2]Cc1ccc(cc1)C[CH2]", "2,2′-(1,4-phenylene)diethyl"),
        ("C[CH]c1ccc(cc1)[CH]C", "1,1′-(1,4-phenylene)diethyl"),
        ("C[C](C)c1cccc(c1)[C](C)C", "2,2′-(1,3-phenylene)di(propan-2-yl)"),
        ("Cl[CH]c1ccc(cc1)[CH]Cl", "(1,4-phenylene)bis(chloromethyl)"),
        ("[CH2]c1ccc(cc1)Oc1ccc([CH2])cc1", "[oxydi(4,1-phenylene)]dimethyl"),
        ("[O]c1ccc(cc1)Oc1ccc([O])cc1", "[oxydi(4,1-phenylene)]bis(oxyl)"),
        ("[NH]CCOCC[NH]", "[oxydi(ethane-2,1-diyl)]bis(aminyl)"),
        ("C[N]c1ccc(cc1)[N]C", "N,N′-(1,4-phenylene)dimethanaminyl"),
        ("C[P]c1ccc(cc1)[P]C", "(1,4-phenylene)bis(methylphosphanyl)"),
        ("C[P-]c1ccc(cc1)[P-]C", "(1,4-phenylene)bis(methylphosphanide)"),
        ("C[C-](C)c1cccc(c1)[C-](C)C", "2,2′-(1,3-phenylene)di(propan-2-ide)"),
        ("[SiH2]CC[SiH2]", "(ethane-1,2-diyl)disilyl"),
        ("[SiH3]", "silyl"),
        ("[NH]N", "hydrazinyl"),
    ];
    for (smi, name) in rows {
        let d = crate::formats::parse_smiles(smi).unwrap();
        assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(name), "{smi}");
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(crate::iupac::same_with_dots(&back, &d), "{name}: {}", crate::formats::write_smiles(&back));
    }
    // (With groups on the one atom of the parent the units are joined by that atom.)
    for (name, smi) in [("(1,4-phenylene)bis(methylaminyl)", "C[N]c1ccc(cc1)[N]C"), ("(ethane-1,2-diyl)bis(methylphosphanyl)", "C[P]CC[P]C"), ("(1,4-phenylene)disilanyl", "[SiH2]c1ccc(cc1)[SiH2]")] {
        let back = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} is not read"));
        assert!(crate::iupac::same_with_dots(&back, &crate::formats::parse_smiles(smi).unwrap()), "{name}: {}", crate::formats::write_smiles(&back));
    }
}

/// A double bond that states nothing has its "Ξ", also where the layout sets the only group of
/// one end in line with it.
#[test]
fn unstated_double_bonds_in_a_crowded_drawing() {
    for smi in ["CC(C)(C)C(=O)OCOP(=O)(CCC=C(CO)C)Oc1c(cccc1C(C)C)C(C)C", "C(C(C)(C)C)(=O)OCOP(=O)(CCC=C(CO)C)OC1=C(C=CC=C1C(C)C)C(C)C"] {
        let own = crate::names::structure_names(&crate::formats::parse_smiles(smi).unwrap()).0.unwrap();
        assert!(own.contains("(3Ξ)-5-hydroxy-4-methylpent-3-en-1-yl"), "{smi}: {own}");
    }
    // Drawn so by hand: 2-methylbut-2-en-1-ol with its chain straight.
    let mut d = crate::formats::parse_smiles("CC=C(C)CO").unwrap();
    let (a, b) = (d.atoms[1].pos, d.atoms[2].pos);
    d.atoms[0].pos = a + (a - b);
    for x in &mut d.bonds {
        x.stereo = crate::doc::Stereo::None;
    }
    assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some("(2Ξ)-2-methylbut-2-en-1-ol"));
}

/// Older names of glycols, unsaturated thiols, anhydrides and salts, and index names of salts with
/// metals of two charges.
#[test]
fn glycols_older_acids_and_salts_of_an_index() {
    read_as(&[
        ("2-propenethiol", "C=CCS"),
        ("2-propenesulfonyl chloride", "C=CCS(=O)(=O)Cl"),
        ("allyl 2-propenethiosulfinate", "C=CCS(=O)SCC=C"),
        ("N-benzyliminodiacetic anhydride", "O=C1CN(Cc2ccccc2)CC(=O)O1"),
        ("EDTA dianhydride", "O=C1CN(CCN2CC(=O)OC(=O)C2)CC(=O)O1"),
        ("propylene sulfate", "CC1COS(=O)(=O)O1"),
        ("1,3-butylene glycol", "CC(O)CCO"),
        ("trimethylene carbonate", "O=C1OCCCO1"),
        ("disodium ethane-1,2-diyl bis(sulfate)", "[Na+].[Na+].[O-]S(=O)(=O)OCCOS(=O)(=O)[O-]"),
        ("calcium diethyl ethane-1,2-diyl bis(phosphate)", "[Ca+2].CCOP([O-])(=O)OCCOP(OCC)(=O)[O-]"),
        ("Nitric acid, calcium salt (2:1)", "[Ca+2].[O-][N+](=O)[O-].[O-][N+](=O)[O-]"),
        ("Phosphoric acid, monophenyl ester, disodium salt", "[Na+].[Na+].[O-]P(=O)([O-])Oc1ccccc1"),
        ("Phosphorous acid, diethyl ester", "CCO[PH](=O)OCC"),
        ("Acetic acid, zinc salt, dihydrate", "[Zn+2].CC(=O)[O-].CC(=O)[O-].O.O"),
        ("Acetic acid, copper(2+) salt, monohydrate", "[Cu+2].CC(=O)[O-].CC(=O)[O-].O"),
        ("Methanesulfonothioic acid, S-methyl ester", "CSS(C)(=O)=O"),
        ("L-Lysine, monohydrochloride", "Cl.NCCCC[C@H](N)C(=O)O"),
        ("dicalcium phosphate dihydrate", "[Ca+2].OP(=O)([O-])[O-].O.O"),
        ("monocalcium phosphate", "[Ca+2].OP(=O)(O)[O-].OP(=O)(O)[O-]"),
        ("potassium acid phthalate", "[K+].OC(=O)c1ccccc1C(=O)[O-]"),
        ("disodium methanearsonate", "[Na+].[Na+].C[As](=O)([O-])[O-]"),
        ("4-aminobenzenearsonic acid", "O[As](=O)(O)c1ccc(N)cc1"),
        ("1-butaneboronic acid", "CCCCB(O)O"),
        ("sodium tetrakis(4-fluorophenyl)borate", "[Na+].Fc1ccc(cc1)[B-](c1ccc(F)cc1)(c1ccc(F)cc1)c1ccc(F)cc1"),
        ("гидрофосфат динатрия", "[Na+].[Na+].OP(=O)([O-])[O-]"),
        ("фосфат тринатрия", "[Na+].[Na+].[Na+].[O-]P(=O)([O-])[O-]"),
        ("этил гидромалонат", "CCOC(=O)CC(=O)O"),
        ("метилгидросукцинат", "COC(=O)CCC(=O)O"),
    ]);
    let d = crate::apart::typed_name("dibenzoyl-L-tartaric acid").unwrap();
    assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some("(2R,3R)-2,3-bis(benzoyloxy)butanedioic acid"));
}

/// Letters of more than one byte before the word of an acid: such a name may be read or not, but the
/// program goes on.
#[test]
fn greek_letters_before_an_acid() {
    for acid in ["arsonate", "borate", "boronate", "phosphinic acid", "iminodiacetate", "iminodiacetic anhydride", "phosphorothioate", "hydrogen phosphite", "bis(phosphate)", "methylphosphonate"] {
        for front in ["α,β-dimethyl ", "α-methyl ", "sodium α,β-dimethyl ", "α", "‴ ", "λ⁵-"] {
            let name = format!("{front}{acid}");
            let _ = crate::apart::typed_name(&name);
            let _ = crate::apart::typed_name(&format!("{name} "));
        }
    }
    for name in ["ßBenzenamine, 4,4'-methylenebis[N,N-dimethyl-", "αAcetic acid, 2-chloro-, ethyl ester", "Acetic acid, αS-ethyl ester", "λPhosphoric acid, sodium salt (1:2)"] {
        let _ = crate::apart::typed_name(name);
    }
}

/// Where a language has no words for one of these names, it keeps the name it had for the
/// structure before, in its own words.
#[test]
fn other_languages_keep_their_names() {
    let mut wrong = Vec::new();
    for code in ["ru", "de", "fr", "es", "pt-BR", "ja", "ko", "zh-CN"] {
        for smi in ["CP(C)(C)=C(C)C", "FS(F)(F)(F)(F)c1ccccc1", "CCOP(=O)(O)OP(=O)(O)O", "CP(C)(C)=C=P(C)(C)C", "C[P+](C)(C)O", "Nc1ccc(cc1)Nc1ccc(N)cc1"] {
            let d = crate::formats::parse_smiles(smi).unwrap();
            let name = || crate::names::structure_names(&d);
            let english = name().0.unwrap();
            let own = crate::localname::names(crate::localname::grammar(code), name).0.unwrap_or_default();
            if own.is_empty() || own == english {
                wrong.push(format!("{code} {smi}: {own}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Esters that keep hydrogen atoms of their acid: "mono" says so, and a class name "… acid …
/// ester". Elsewhere "mono" says no more than the name does without it.
#[test]
fn half_esters_and_the_word_mono() {
    read_as(&[
        ("monopropyl phosphate", "CCCOP(=O)(O)O"),
        ("mono-n-pentyl phosphate", "CCCCCOP(=O)(O)O"),
        ("mono(3-methylbutyl) phenylphosphonate", "CC(C)CCOP(=O)(O)c1ccccc1"),
        ("monopropyl phenyl phosphonate", "CCCOP(=O)(O)c1ccccc1"),
        ("monopropyl phosphonate", "CCCO[PH](=O)O"),
        ("monobutyl phosphite", "CCCCO[PH](=O)O"),
        ("monohexyl sulfate", "CCCCCCOS(=O)(=O)O"),
        ("monopropyl carbonate", "CCCOC(=O)O"),
        ("monopropyl diphosphate", "CCCOP(=O)(O)OP(=O)(O)O"),
        ("monomethyl propylboronate", "COB(O)CCC"),
        // (Without a letter both esters are drawn, with "and/or" between them.)
        ("monoethyl phosphorothioate", "CCOP(=S)(O)O.CCSP(=O)(O)O"),
        ("mono-O-ethyl phosphorothioate", "CCOP(=S)(O)O"),
        ("monoethyl butylpropanedioate", "CCOC(=O)C(CCCC)C(=O)O"),
        ("monopropyl hydrogen sulfate", "CCCOS(=O)(=O)O"),
        ("monoethyl monopropyl phosphate", "CCOP(=O)(O)OCCC"),
        ("phosphoric acid dipropyl ester", "CCCOP(=O)(O)OCCC"),
        ("phosphoric acid tripropyl ester", "CCCOP(=O)(OCCC)OCCC"),
        ("sulfuric acid monopropyl ester", "CCCOS(=O)(=O)O"),
        ("malonic acid monopropyl ester", "CCCOC(=O)CC(=O)O"),
        ("propylsulfuric acid", "CCCOS(=O)(=O)O"),
        ("monopropylphosphoric acid", "CCCOP(=O)(O)O"),
        ("моногексилфосфат", "CCCCCCOP(=O)(O)O"),
        ("пропилсерная кислота", "CCCOS(=O)(=O)O"),
        // The metal counts the hydrogen atoms that are gone.
        ("disodium monopropyl phosphate", "[Na+].[Na+].CCCOP(=O)([O-])[O-]"),
        ("sodium monoethyl propylphosphonate", "[Na+].CCOP(=O)([O-])CCC"),
        ("sodium monopropyl terephthalate", "[Na+].CCCOC(=O)c1ccc(cc1)C(=O)[O-]"),
        // Without the word it is the ion.
        ("propyl phosphate", "CCCOP(=O)([O-])[O-]"),
        ("monochlorocyclohexane", "ClC1CCCCC1"),
        ("monobromoacetamide", "NC(=O)CBr"),
        ("monopropylhydrazine", "CCCNN"),
        ("monoethyl hydrazine", "CCNN"),
        ("monopropylaniline", "CCCNc1ccccc1"),
        ("potassium monofluorophosphate", "[K+].[K+].[O-]P(=O)([O-])F"),
        ("монопропиланилин", "CCCNc1ccccc1"),
        ("моно(3-метилбутил)фталат", "CC(C)CCOC(=O)c1ccccc1C(=O)O"),
        ("моно(3-метилбутил)фосфат", "CC(C)CCOP(=O)(O)O"),
        ("монопропилгидромалонат", "CCCOC(=O)CC(=O)O"),
        // A metal with its charge is no group, and all groups there may be are no half ester.
        ("copper(II) monopropyl phosphate", "[Cu+2].CCCOP(=O)([O-])[O-]"),
        ("Diphenyl monopropyl phosphate", "CCCOP(=O)(Oc1ccccc1)Oc1ccccc1"),
        ("di(3-methylbutyl) monophenyl phosphate", "CC(C)CCOP(=O)(OCCC(C)C)Oc1ccccc1"),
        ("Phosphoric Acid Di(3-methylbutyl) Ester", "CC(C)CCOP(=O)(O)OCCC(C)C"),
        ("phthalic acid bis-(3-methylbutyl) ester", "CC(C)CCOC(=O)c1ccccc1C(=O)OCCC(C)C"),
        ("Hexanedioic acid, di(3-methylbutyl) ester", "CC(C)CCOC(=O)CCCCC(=O)OCCC(C)C"),
        // Without a number the ester of both carboxy groups, and of phosphorus the half ester.
        ("phthalic acid propyl ester", "CCCOC(=O)c1ccccc1C(=O)OCCC"),
        ("пропиловый эфир малоновой кислоты", "CCCOC(=O)CC(=O)OCCC"),
        ("phosphoric acid propyl ester", "CCCOP(=O)(O)O"),
        ("phosphorous acid monopropyl ester", "CCCO[PH](=O)O"),
        // The group on arsenic, as in use.
        ("monopropyl arsonate", "CCC[As](=O)([O-])[O-]"),
        ("monopropylarsonic acid", "CCC[As](=O)(O)O"),
        ("sodium monopropyl malonate", "[Na+].CCCOC(=O)CC(=O)[O-]"),
        // The number of anions against the one charge of the metal.
        ("aluminium tris(monopropyl phosphate)", "[Al+3].CCCOP(=O)(O)[O-].CCCOP(=O)(O)[O-].CCCOP(=O)(O)[O-]"),
        ("magnesium bis(propyl phosphate)", "[Mg+2].CCCOP(=O)(O)[O-].CCCOP(=O)(O)[O-]"),
    ]);
    // Which of several unlike acid groups has the ester, or the place of a group, is not said.
    for name in [
        "monomethyl itaconate", "monoethyl citrate", "monobutyl sulfosuccinate", "monoacetylmorphine", "N-monomethyl-L-arginine", "monomethyllysine", "sodium monopropyl itaconate", "potassium monopropyl malate",
        "ethylmethylsulfuric acid", "calcium tris(bromoacetate)",
    ] {
        assert!(crate::apart::typed_name(name).is_err(), "{name} is read");
    }
}

/// A group of a chain that has no number in an everyday name is at the end of the chain, and rows
/// of "ethoxy" hang together end to end. Some names in trade mean another place.
#[test]
fn groups_at_the_end_of_a_chain() {
    read_as(&[
        ("isobutoxyethanol", "CC(C)COCCO"),
        ("tris(propoxyethyl) phosphate", "CCCOCCOP(=O)(OCCOCCC)OCCOCCC"),
        ("sulfobutyl methacrylate", "CC(=C)C(=O)OCCCCS(=O)(=O)O"),
        ("tris(carboxypropyl)phosphine", "OC(=O)CCCP(CCCC(=O)O)CCCC(=O)O"),
        ("isothiocyanatoethyl acrylate", "C=CC(=O)OCCN=C=S"),
        ("piperidinopropanesulfonic acid", "OS(=O)(=O)CCCN1CCCCC1"),
        ("cyclohexylaminoethanesulfonic acid", "OS(=O)(=O)CCNC1CCCCC1"),
        ("potassium bromoethanesulfonate", "[K+].[O-]S(=O)(=O)CCBr"),
        ("propoxyethoxyethanol", "CCCOCCOCCO"),
        ("methoxyethoxyethoxyethyl acetate", "COCCOCCOCCOC(C)=O"),
        ("bis(chloroethoxyethyl) phthalate", "ClCCOCCOC(=O)c1ccccc1C(=O)OCCOCCCl"),
        ("methoxyethyl benzoate", "COCCOC(=O)c1ccccc1"),
        ("butoxypropanol", "CCCCOCC(C)O"),
        ("butoxypropylamine", "CCCCOCCCN"),
        ("propyl cellosolve", "CCCOCCO"),
        ("Метоксипропилацетат", "COCC(C)OC(C)=O"),
        ("рибозо-5-фосфат", "O=C[C@H](O)[C@H](O)[C@H](O)COP(=O)(O)O"),
        ("fructose-2,6-bisphosphate", "OC[C@@]1(OP(=O)(O)O)O[C@H](COP(=O)(O)O)[C@@H](O)[C@@H]1O"),
    ]);
}

/// Compounds with one centre named on the hydride, amides in one word, the hydrogen of an acid salt
/// without its space, and the halides of thiophosphoric acid.
#[test]
fn names_of_drawing_programs_and_joined_words() {
    read_as(&[
        ("1,1-dibutylphosphanamine", "CCCCP(CCCC)N"),
        ("N-ethyl-1,1-dipropylphosphinamine", "CCCP(CCC)NCC"),
        ("1-chloro-N,N,N',N'-tetraethylphosphanediamine", "CCN(CC)P(Cl)N(CC)CC"),
        ("N,N,N',N',N″,N″-hexaethylphosphanetriamine", "CCN(CC)P(N(CC)CC)N(CC)CC"),
        ("1,1-dibromo-N,N-dibutylphosphanamine", "CCCCN(CCCC)P(Br)Br"),
        ("dibutylphosphanol", "CCCCP(CCCC)O"),
        ("butylphosphanediol", "CCCCP(O)O"),
        ("1,1,1-tributyl-N-phenyl-λ5-phosphanimine", "CCCCP(CCCC)(CCCC)=Nc1ccccc1"),
        ("N,1,1,1-tetraethyl-λ5-phosphanimine", "CCN=P(CC)(CC)CC"),
        ("1,1'-(propane-1,3-diyl)bis(1,1-diethyl-N-phenyl-λ5-phosphanimine)", "CCP(CC)(CCCP(CC)(CC)=Nc1ccccc1)=Nc1ccccc1"),
        ("P,P-dibutylphosphinamide", "CCCCP(N)(=O)CCCC"),
        ("N-benzyl-P,P-dibutylphosphinamide", "CCCCP(=O)(CCCC)NCc1ccccc1"),
        ("P,P-dibutylphosphinothioamide", "CCCCP(N)(=S)CCCC"),
        ("hexaethylphosphoramide", "CCN(CC)P(=O)(N(CC)CC)N(CC)CC"),
        ("hexaethylphosphorus triamide", "CCN(CC)P(N(CC)CC)N(CC)CC"),
        ("tributylphosphoramide", "CCCCNP(=O)(NCCCC)NCCCC"),
        ("N,N-dibutyl-1,1,1-trimethylstannanamine", "CCCCN(CCCC)[Sn](C)(C)C"),
        ("1,1-dibutylarsanamine", "CCCC[As](CCCC)N"),
        ("1,1,1-tributylsilanol", "CCCC[Si](CCCC)(CCCC)O"),
        ("1,1-dibutylsilanediol", "CCCC[Si](CCCC)(O)O"),
        ("N-butyl-P-ethylphosphonamidate", "CCCCNP(=O)(CC)[O-]"),
        ("N-butyl-N-propylcarbamate", "CCCCN(CCC)C(=O)[O-]"),
        ("n-butyl N-propylcarbamate", "CCCCOC(=O)NCCC"),
        ("methyl hydrogensulfate", "COS(=O)(=O)O"),
        ("propyl hydrogenphthalate", "CCCOC(=O)c1ccccc1C(=O)O"),
        ("potassium hydrogentartrate", "[K+].OC(C(O)C(=O)[O-])C(=O)O"),
        ("N-butylbenzaldimine", "CCCCN=Cc1ccccc1"),
        ("N-(dibutylphosphinoyl)-4-chlorobenzaldimine", "CCCCP(=O)(CCCC)N=Cc1ccc(Cl)cc1"),
        ("N-phenyl-3,5-dichlorosalicylaldimine", "Oc1c(Cl)cc(Cl)cc1C=Nc1ccccc1"),
        ("thiophosphoryl chloride", "S=P(Cl)(Cl)Cl"),
        ("P,P-дибутилфосфинамид", "CCCCP(N)(=O)CCCC"),
        ("1,1-дибутилфосфанамин", "CCCCP(CCCC)N"),
        ("гексаэтилфосфорамид", "CCN(CC)P(=O)(N(CC)CC)N(CC)CC"),
        ("N-бутилсалицилальдимин", "CCCCN=Cc1ccccc1O"),
        ("тиофосфорилхлорид", "S=P(Cl)(Cl)Cl"),
    ]);
}

/// Groups of chains and rings with the number in front of the whole name, and halides of
/// phosphorus and sulfur under the names of the trade.
#[test]
fn older_groups_of_chains_and_halides_of_the_trade() {
    read_as(&[
        ("2-hexyl benzoate", "CCCCC(C)OC(=O)c1ccccc1"),
        ("1-ethoxy-2-butyl acetate", "CCOCC(CC)OC(C)=O"),
        ("bis(1-bromo-2-propyl) ether", "CC(CBr)OC(C)CBr"),
        ("4-(2-pentyl)phenol", "CCCC(C)c1ccc(O)cc1"),
        ("N-(1-phenoxy-2-propyl)benzamide", "CC(COc1ccccc1)NC(=O)c1ccccc1"),
        ("di-2-butyl phthalate", "CCC(C)OC(=O)c1ccccc1C(=O)OC(C)CC"),
        ("tris(1-bromo-2-propyl) phosphate", "CC(CBr)OP(=O)(OC(C)CBr)OC(C)CBr"),
        ("2-(4-bromophenyl)-2-propyl acetate", "CC(=O)OC(C)(C)c1ccc(Br)cc1"),
        ("2-pentylmagnesium bromide", "CCCC(C)[Mg]Br"),
        ("hexafluoro-2-propyl benzoate", "FC(F)(F)C(OC(=O)c1ccccc1)C(F)(F)F"),
        // (The numbers of a ring, of a longer chain and of an acid stay what they are.)
        ("1-butyl 2-methyl benzene-1,2-dicarboxylate", "CCCCOC(=O)c1ccccc1C(=O)OC"),
        ("1-propyl 4-methyl 2-chlorobutanedioate", "CCCOC(=O)C(Cl)CC(=O)OC"),
        ("2-propylphenol", "CCCc1ccccc1O"),
        ("methyl 2-butyl-4-chlorobenzoate", "CCCCc1cc(Cl)ccc1C(=O)OC"),
        ("tris(1-aziridinyl)phosphine oxide", "O=P(N1CC1)(N1CC1)N1CC1"),
        ("N-(3-oxetanyl)benzamide", "O=C(NC1COC1)c1ccccc1"),
        ("4-(5-tetrazolyl)phenol", "Oc1ccc(cc1)c1nnn[nH]1"),
        ("butylphosphonyl dichloride", "CCCCP(=O)(Cl)Cl"),
        ("butylthiophosphonyl dichloride", "CCCCP(=S)(Cl)Cl"),
        ("dibutylphosphine chloride", "CCCCP(CCCC)Cl"),
        ("butylphosphine dichloride", "CCCCP(Cl)Cl"),
        ("tributylphosphine dibromide", "CCCCP(CCCC)(CCCC)(Br)Br"),
        ("chlorodipropylphosphite", "CCCOP(Cl)OCCC"),
        ("dibutyl phosphoryl azide", "CCCCOP(=O)(OCCCC)N=[N+]=[N-]"),
        ("4-(dibutylthiophosphinoyl)phenol", "CCCCP(=S)(CCCC)c1ccc(O)cc1"),
        ("dibutylthiophosphinoyl chloride", "CCCCP(=S)(CCCC)Cl"),
        ("3-(dibutylthiophosphino)phenol", "CCCCP(=S)(CCCC)c1cccc(O)c1"),
        ("3-[bis(butylthio)phosphino]phenol", "CCCCSP(SCCCC)c1cccc(O)c1"),
        ("phosphorous pentachloride", "ClP(Cl)(Cl)(Cl)Cl"),
        ("phosphorus acid", "OP(O)O"),
        ("thionyl bromide", "BrS(Br)=O"),
        ("carbonyl fluoride", "FC(F)=O"),
    ]);
}

/// Signs of two and three bytes ("′", "β", "é") where a name is cut, and numbers that a chain does
/// not have: such names are read or refused, without an error on the way.
#[test]
fn signs_of_several_bytes_and_numbers_too_large_do_no_harm() {
    read_as(&[
        ("ribose 5'-phosphate", "O=C[C@H](O)[C@H](O)[C@H](O)COP(=O)(O)O"),
        ("2-deoxyribose 5′-phosphate", "O=CC[C@H](O)[C@H](O)COP(=O)(O)O"),
    ]);
    for name in [
        "sucrose 6'-phosphate",
        "trehalose 6′-phosphate",
        "lactose 3'-sulfate",
        "glucose β-phosphate",
        "α-D-glucose α-phosphate",
        "2-deoxy-D-ribose 5'-triphosphate",
        "α(4-fluorophenyl)(phenyl)ethanedione",
        "p-é-toluenesulfonic acid",
        "п-β-толуолсульфокислота",
        "1-(acetyldisulfan-3-yl)propan-1-one",
        "4-(trisilan-4-yl)benzoic acid",
        "2-(diphosphan-3-yl)phenol",
    ] {
        assert!(crate::names::typed_name(name).is_err(), "{name} is read");
    }
}

/// Salts that keep hydrogen where it is not known which group has it (drawn as H⁺), those that
/// share it between two anions, and the salts of half esters with more than one acid group
/// (P-65.6.2.3.1, P-65.6.3.3.5).
#[test]
fn hydrogen_of_acid_salts_drawn_apart() {
    let named = |rows: &[(&str, &str)]| {
        for &(smi, want) in rows {
            let d = crate::formats::parse_smiles(smi).unwrap();
            assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some(want), "{smi}");
        }
    };
    named(&[
        ("[Na+].[H+].[O-]C(=O)CCc1ccccc1C(=O)[O-]", "sodium hydrogen 2-(2-carboxylatoethyl)benzoate"),
        ("[K+].[Na+].[H+].[O-]C(=O)CC(CC(=O)[O-])C(=O)[O-]", "potassium sodium hydrogen propane-1,2,3-tricarboxylate"),
        ("[K+].[H+].COC(=O)CC(O)(CC(=O)[O-])C(=O)[O-]", "potassium hydrogen 2-hydroxy-2-(2-methoxy-2-oxoethyl)butanedioate"),
        ("[Na+].[H+].[O-]C(=O)CCC(=O)[O-]", "sodium hydrogen butanedioate"),
        ("[Na+].[H+].[O-]C(=O)c1ccc(cc1)S(=O)(=O)[O-]", "sodium hydrogen 4-sulfonatobenzoate"),
        ("[Na+].[H+].CCC(=O)[O-].CCC(=O)[O-]", "sodium hydrogen dipropanoate"),
        ("[Sb+3].[H+].[H+].[H+].[O-]C(=O)CC(=O)[O-].[O-]C(=O)CC(=O)[O-].[O-]C(=O)CC(=O)[O-]", "antimony tris(hydrogen propanedioate)"),
    ]);
    // With the hydrogen atom on its group, that group is a prefix.
    both(&[
        ("[Na+].OC(=O)CCc1ccccc1C(=O)[O-]", "sodium 2-(2-carboxyethyl)benzoate"),
        ("[Na+].[O-]C(=O)CCc1ccccc1C(=O)O", "sodium 3-(2-carboxyphenyl)propanoate"),
    ]);
    read_as(&[
        ("sodium hydrogen 2-(2-carboxylatoethyl)benzoate", "[Na+].[O-]C(=O)CCc1ccccc1C(=O)O"),
        ("potassium hydrogen 4-sulfonatobenzoate", "[K+].[O-]S(=O)(=O)c1ccc(cc1)C(=O)O"),
        ("disodium hydrogen 4-(phosphonatomethyl)benzoate", "[Na+].[Na+].[O-]P(=O)([O-])Cc1ccc(cc1)C(=O)O"),
        ("sodium hydrogen dipropanoate", "[Na+].CCC(=O)[O-].CCC(=O)O"),
        ("potassium trihydrogen diethanedioate", "[K+].OC(=O)C(=O)[O-].OC(=O)C(=O)O"),
        ("potassium 3-methyl hydrogen 2-hydroxypropane-1,2,3-tricarboxylate", "[K+].COC(=O)CC(O)(CC(=O)[O-])C(=O)O"),
        ("disodium 1-methyl propane-1,2,3-tricarboxylate", "[Na+].[Na+].COC(=O)CC(CC(=O)[O-])C(=O)[O-]"),
        ("potassium 4-methyl 2-ethylbutanedioate", "[K+].COC(=O)CC(CC)C(=O)[O-]"),
        ("1-methyl hydrogen 3-nitrophthalate", "COC(=O)c1cccc([N+](=O)[O-])c1C(=O)O"),
        ("S-ethyl hydrogen butanebis(thioate)", "CCSC(=O)CCC(=O)S"),
        ("ethyl hydrogen butanebis(dithioate)", "CCSC(=S)CCC(=S)S"),
        ("disodium dihydrogen ethylenediaminetetraacetate", "[Na+].[Na+].OC(=O)CN(CC(=O)[O-])CCN(CC(=O)[O-])CC(=O)O"),
        ("trisodium EDTA", "[Na+].[Na+].[Na+].OC(=O)CN(CC(=O)[O-])CCN(CC(=O)[O-])CC(=O)[O-]"),
    ]);
}

/// The anions of alcohols, phenols and thiols are counted in their salts, and the metal needs no
/// charge in its name (P-63.8.1).
#[test]
fn alkoxides_and_thiolates_are_counted() {
    both(&[
        ("[Ti+4].CC[O-].CC[O-].CC[O-].CC[O-]", "titanium tetraethoxide"),
        ("[Mg+2].CC[O-].CC[O-]", "magnesium diethoxide"),
        ("[Al+3].CC(C)[O-].CC(C)[O-].CC(C)[O-]", "aluminium tri(propan-2-olate)"),
        ("[Sn+4].CC(C)(C)[O-].CC(C)(C)[O-].CC(C)(C)[O-].CC(C)(C)[O-]", "tin tetra-tert-butoxide"),
        ("[Zn+2].CCC[S-].CCC[S-]", "zinc bis(propane-1-thiolate)"),
        ("[Ba+2].OCC[O-].OCC[O-]", "barium bis(2-hydroxyethan-1-olate)"),
        ("[Cu+2].[O-]c1ccc(Br)cc1.[O-]c1ccc(Br)cc1", "copper bis(4-bromophenolate)"),
        ("[Mg+2].CC[O-].[Cl-]", "magnesium chloride ethoxide"),
        ("[Na+].CC[O-]", "sodium ethoxide"),
    ]);
    read_as(&[
        ("titanium(IV) ethoxide", "[Ti+4].CC[O-].CC[O-].CC[O-].CC[O-]"),
        ("titanium(IV) tetraethoxide", "[Ti+4].CC[O-].CC[O-].CC[O-].CC[O-]"),
        ("magnesium ethoxide", "[Mg+2].CC[O-].CC[O-]"),
        ("tin tetrakis(tert-butoxide)", "[Sn+4].CC(C)(C)[O-].CC(C)(C)[O-].CC(C)(C)[O-].CC(C)(C)[O-]"),
    ]);
}

/// Two or more acids of sulfur, selenium or tellurium in one compound: the senior kind is the
/// suffix, with all that are like it, and the others are prefixes (P-65.3.1, P-65.3.2).
#[test]
fn several_replaced_acids_of_sulfur() {
    both(&[
        ("OS(=O)(=O)CCCS(=O)(=O)S", "3-(sulfanylsulfonyl)propane-1-sulfonic acid"),
        ("OS(=O)(=O)CCCS(=S)(=S)S", "3-(trithiosulfo)propane-1-sulfonic acid"),
        ("SS(=O)(=O)CCCS(=O)(=O)S", "propane-1,3-disulfonothioic S-acid"),
        ("SS(=S)(=S)CCCS(=S)(=S)S", "propane-1,3-disulfonotrithioic acid"),
        ("SS(=O)(=O)c1cccc(c1)S(=S)(=S)S", "3-(trithiosulfo)benzene-1-sulfonothioic S-acid"),
        ("OS(=O)CCCS(=O)(=O)S", "3-sulfinopropane-1-sulfonothioic S-acid"),
        ("OC(=O)C(O)CCS(=S)S", "4-(dithiosulfino)-2-hydroxybutanoic acid"),
        ("OC(=O)C(C)CS(=O)(=O)S", "2-methyl-3-(sulfanylsulfonyl)propanoic acid"),
        ("OOS(=O)(=O)CCCS(=O)(=O)OO", "propane-1,3-disulfonoperoxoic acid"),
        ("O[Se](=O)(=O)CCC[Se](=O)(=O)O", "propane-1,3-diselenonic acid"),
        ("OS(=O)(=O)CCC[Se](=O)(=O)O", "3-selenonopropane-1-sulfonic acid"),
        ("OS(=O)CCC[Se](=O)O", "3-seleninopropane-1-sulfinic acid"),
        ("NS(=O)(=S)CCCS(N)(=O)=S", "propane-1,3-disulfonothioamide"),
        ("CSS(=O)(=O)CCCS(=O)(=O)SC", "S,S-dimethyl propane-1,3-disulfonothioate"),
        ("OC(=O)CCC[Se](=O)(=O)O", "4-selenonobutanoic acid"),
    ]);
    read_as(&[
        ("propane-1,3-disulfonothioic acid", "SS(=O)(=O)CCCS(=O)(=O)S"),
        ("S,S′-dimethyl propane-1,3-disulfonothioate", "CSS(=O)(=O)CCCS(=O)(=O)SC"),
    ]);
}

/// A thio acid and another acid group in one ion: the group with the charge is the suffix, and a
/// second one with a charge is a prefix ending in "ato" (P-41, P-72.6.1).
#[test]
fn ions_of_a_thio_acid_and_another_acid() {
    both(&[
        ("[Na+].OC(=O)CCCC(=O)[S-]", "sodium 4-carboxybutanethioate"),
        ("[Na+].OC(=O)c1cccc(c1)C(=O)[S-]", "sodium 3-carboxybenzene-1-carbothioate"),
        ("[Na+].OC(=O)c1cccc(c1)C(=S)[S-]", "sodium 3-carboxybenzene-1-carbodithioate"),
        ("[Na+].OC(=O)CCCS(=O)(=O)[S-]", "sodium 3-carboxypropane-1-sulfonothioate"),
        ("[Na+].OS(=O)(=O)c1cccc(c1)C(=O)[S-]", "sodium 3-sulfobenzene-1-carbothioate"),
        ("[Na+].SS(=O)(=O)c1cccc(c1)C(=O)[O-]", "sodium 3-(sulfanylsulfonyl)benzoate"),
        ("[Na+].[Na+].[O-]C(=O)c1cccc(c1)C(=O)[S-]", "disodium 3-(carbothioato)benzoate"),
        ("[Na+].[Na+].[O-]C(=O)c1cccc(c1)S(=O)(=O)[S-]", "disodium 3-(sulfonothioato)benzoate"),
        ("[Na+].[Na+].[O-]S(=O)(=O)c1cccc(c1)C(=O)[S-]", "disodium 3-sulfonatobenzene-1-carbothioate"),
        ("[Na+].[Na+].[O-]C(=O)CCC[Se](=O)(=O)[O-]", "disodium 4-selenonatobutanoate"),
        ("[Na+].[Na+].[S-]S(=O)(=O)CCCS(=O)(=O)[S-]", "disodium propane-1,3-disulfonothioate"),
    ]);
    // The same ion with the charge drawn on oxygen has the same name.
    let d = crate::formats::parse_smiles("[Na+].[Na+].[O-]C(=O)c1cccc(c1)C(=S)[O-]").unwrap();
    assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some("disodium 3-(carbothioato)benzoate"));
}

/// Astatine is a halogen: "astato", with its nuclides.
#[test]
fn astatine_as_a_substituent() {
    both(&[
        ("[At]c1ccccc1", "astatobenzene"),
        ("[At]c1ccccc1C(=O)O", "2-astatobenzoic acid"),
        ("[At]CCBr", "1-astato-2-bromoethane"),
        ("NC(=N)NCc1ccc([At])cc1", "N-[(4-astatophenyl)methyl]guanidine"),
    ]);
    read_as(&[
        ("3-astatobenzylguanidine", "NC(=N)NCc1cccc([At])c1"),
        ("N-succinimidyl 3-astatobenzoate", "O=C(ON1C(=O)CCC1=O)c1cccc([At])c1"),
    ]);
}

#[test]
fn esters_of_chains_of_silicon_and_tin() {
    both(&[
        ("CC(=O)O[Si](C)(C)O[Si](C)(C)OC(C)=O", "1,1,3,3-tetramethyldisiloxane-1,3-diyl diacetate"),
        ("CC(=O)O[Si](C)(C)O[Si](C)(C)C", "pentamethyldisiloxanyl acetate"),
        ("CC(=O)O[Sn](CC)(CC)O[Sn](CC)(CC)Cl", "3-chloro-1,1,3,3-tetraethyldistannoxanyl acetate"),
        ("CC(=O)O[Sn](C)(C)[Si](C)(C)C", "dimethyl(trimethylsilyl)stannyl acetate"),
        ("CC(=O)O[Si](C)(C)Cl", "chlorodi(methyl)silyl acetate"),
        ("C[Bi](C)OC(=O)CC", "dimethylbismuthanyl propanoate"),
        ("C[Bi](C)OC(=O)O[Bi](C)C", "bis(dimethylbismuthanyl) carbonate"),
    ]);
    // The groups that fill all the places left have no numbers in older names.
    read_as(&[
        ("1,3-dichlorotetraethyldistannoxane", "CC[Sn](Cl)(CC)O[Sn](Cl)(CC)CC"),
        ("1,3-diacetoxytetramethyldisiloxane", "CC(=O)O[Si](C)(C)O[Si](C)(C)OC(C)=O"),
    ]);
}

#[test]
fn unlike_esters_of_replaced_acids() {
    both(&[
        ("COC(=S)CC(=N)SC", "O-methyl 3-imino-3-(methylsulfanyl)propanethioate"),
        ("COC(=S)C(=N)OC", "O-methyl imino(methoxy)ethanethioate"),
        ("COC(=S)CCC(=S)SC", "O-methyl 4-(methylsulfanyl)-4-sulfanylidenebutanethioate"),
        ("CSC(=S)CCC(=N)SC", "methyl 4-imino-4-(methylsulfanyl)butane(dithioate)"),
        ("COC(=S)c1ccc(cc1)C(=N)OC", "O-methyl 4-(C-methoxycarbonimidoyl)benzene-1-carbothioate"),
    ]);
}

#[test]
fn nitrogen_on_sulfur_and_selenium_in_groups() {
    both(&[
        ("CNSCC(=O)O", "[(methylamino)sulfanyl]acetic acid"),
        ("CN(C)Sc1ccc(cc1)C(=O)O", "4-[(dimethylamino)sulfanyl]benzoic acid"),
        ("CN[Se]c1ccccc1C(=O)O", "2-[(methylamino)selanyl]benzoic acid"),
        ("CC(=O)N[Se]c1ccccc1", "N-(phenylselanyl)acetamide"),
        ("CC(C)N[Se]c1ccccc1", "N-(phenylselanyl)propan-2-amine"),
        ("CC(C)=NSc1ccccc1", "N-(phenylsulfanyl)propan-2-imine"),
        ("CSN=C1CCC(CC1)C(=O)O", "4-[(methylsulfanyl)imino]cyclohexane-1-carboxylic acid"),
        ("CNSCNON=C(CC)S", "N-[({[(methylamino)sulfanyl]methyl}amino)oxy]propanimidothioic acid"),
    ]);
}

/// Two or three like groups on one atom: the letters of the nitrogen atoms go on with primes and
/// have the number of the place (P-62.2.4.1.2, P-66.1.1.3.1.2, P-66.4.1.4.2).
#[test]
fn letters_of_like_groups_on_one_atom() {
    both(&[
        ("CCNC1(CCCCC1)NC", "N¹-ethyl-N′¹-methylcyclohexane-1,1-diamine"),
        ("CNCCC(C)(NC)NCC", "N³-ethyl-N¹,N′³-dimethylbutane-1,3,3-triamine"),
        ("CCNCNC", "N-ethyl-N′-methylmethanediamine"),
        ("CNC(=O)C1(CC1)C(=O)N(C)CC", "N¹-ethyl-N¹,N′¹-dimethylcyclopropane-1,1-dicarboxamide"),
        ("CNC(=O)C1(CCCCC1)C(=O)N", "N¹-methylcyclohexane-1,1-dicarboxamide"),
        ("CNC(=O)C(CC(=O)NC)C(=O)NCC", "N¹-ethyl-N′¹,N²-dimethylethane-1,1,2-tricarboxamide"),
        ("CCNS(=O)(=O)C1(CCCC1)S(=O)(=O)NC", "N¹-ethyl-N′¹-methylcyclopentane-1,1-disulfonamide"),
        ("CCNC(=N)C1(CCCC1)C(=N)N(C)C", "N′′¹-ethyl-N¹,N¹-dimethylcyclopentane-1,1-dicarboximidamide"),
        ("CCN=C(N)C1(CCCC1)C(=N)N(C)C", "N′′′¹-ethyl-N¹,N¹-dimethylcyclopentane-1,1-dicarboximidamide"),
        ("CN(C)NC(=O)C1(CCCC1)C(=O)NNC", "N′¹,N′¹,N′′′¹-trimethylcyclopentane-1,1-dicarbohydrazide"),
        ("CN=C(NN)C(=N)NN", "N′′¹-methylethanediimidohydrazide"),
        ("CNC(=O)C(C(=O)NC)C(=O)NC", "N,N′,N′′-trimethylmethanetricarboxamide"),
    ]);
    read_as(&[
        ("N,N'-dimethylcyclopropane-1,1-dicarboxamide", "CNC(=O)C1(CC1)C(=O)NC"),
        ("N-methylpiperidine-4,4-dicarboxamide", "CNC(=O)C1(CCNCC1)C(N)=O"),
        ("N1-methyl-N1'-phenylcyclopropane-1,1-dicarboxamide", "CNC(=O)C1(CC1)C(=O)Nc1ccccc1"),
        ("1-N-methyl-1-N'-phenylcyclopropane-1,1-dicarboxamide", "CNC(=O)C1(CC1)C(=O)Nc1ccccc1"),
        ("N1,N′4-dihydroxybenzene-1,4-dicarboximidic acid", "ON=C(O)c1ccc(cc1)C(O)=NO"),
    ]);
}

/// The way of writing in which the number of the place stands before the letter.
#[test]
fn numbers_before_letters() {
    read_as(&[
        ("6-chloro-4-N-ethyl-2-N-propan-2-yl-1,3,5-triazine-2,4-diamine", "CCNc1nc(Cl)nc(NC(C)C)n1"),
        ("2-N,2-N-dimethylpropane-1,2-diamine", "CC(CN)N(C)C"),
        ("4-N-methyl-1-N-phenylbenzene-1,4-dicarboxamide", "CNC(=O)c1ccc(cc1)C(=O)Nc1ccccc1"),
        ("4-N-methylaminobenzoic acid", "CNc1ccc(cc1)C(=O)O"),
        ("1-O-ethyl 4-O-methyl butanedioate", "CCOC(=O)CCC(=O)OC"),
        ("2-O-benzyl 1-O-tert-butyl pyrrolidine-1,2-dicarboxylate", "CC(C)(C)OC(=O)N1CCCC1C(=O)OCc1ccccc1"),
        ("5-O-methyl 3-O-propan-2-yl 2,6-dimethyl-1,4-dihydropyridine-3,5-dicarboxylate", "COC(=O)C1=C(C)NC(C)=C(C1)C(=O)OC(C)C"),
    ]);
}

/// The suffixes whose carbon atom stands outside the parent, on hydrides of silicon, phosphorus
/// and their kin (P-65.1.2.2.2, P-66.1.1.1.1.3, P-66.6.1.1.3): a group on a single atom has no
/// number where the suffix has no nitrogen atom that could hold it.
#[test]
fn carbon_suffixes_on_hydrides() {
    both(&[
        ("C[GeH2]C(=O)O", "methylgermanecarboxylic acid"),
        ("CCCC[Sn](CCCC)(CCCC)C(=O)O", "tributylstannanecarboxylic acid"),
        ("CP(C)C(=O)O", "dimethylphosphanecarboxylic acid"),
        ("CP(C)C=O", "dimethylphosphanecarbaldehyde"),
        ("C[Si](C)(C)C#N", "trimethylsilanecarbonitrile"),
        ("C[Si](C)(C)C(N)=O", "1,1,1-trimethylsilanecarboxamide"),
        ("CN(C)C(=O)P(c1ccccc1)c1ccccc1", "N,N-dimethyl-P,P-diphenylphosphanecarboxamide"),
        ("CNC(=S)P(c1ccccc1)c1ccccc1", "N-methyl-P,P-diphenylphosphanecarbothioamide"),
        ("CC(=O)NC(=O)[Si](C)(C)C", "N-acetyl-1,1,1-trimethylsilanecarboxamide"),
        ("C[Si](C)(C)C(N)=[Se]", "1,1,1-trimethylsilanecarboselenoamide"),
        ("CC[SiH](C(=O)O)C(=O)O", "ethylsilanedicarboxylic acid"),
        ("OC(=O)[SiH2]O[SiH2]C(=O)O", "disiloxane-1,3-dicarboxylic acid"),
        ("C[Si](C)(O[Si](C)(C)C(=O)O)C(=O)O", "1,1,3,3-tetramethyldisiloxane-1,3-dicarboxylic acid"),
        ("C[Si](C)(C)[Si](C)(C)C(=O)O", "1,1,2,2,2-pentamethyldisilane-1-carboxylic acid"),
        ("OC(=O)CC[Si](C)(C)C(=O)O", "(2-carboxyethyl)di(methyl)silanecarboxylic acid"),
        ("COC(=O)C[Si](C)(C)C(=O)OC", "methyl (2-methoxy-2-oxoethyl)di(methyl)silanecarboxylate"),
        ("COC(=O)CNNC(=O)OC", "methyl 2-(2-methoxy-2-oxoethyl)hydrazine-1-carboxylate"),
        ("COC(=S)P(C)C", "O-methyl dimethylphosphanecarbothioate"),
        ("CSC(=S)[Si](C)(C)C", "methyl trimethylsilanecarbodithioate"),
        ("CN=C(OC)P(C)C", "methyl N,P,P-trimethylphosphanecarboximidate"),
        ("[Na+].CP(C)C(=S)[S-]", "sodium dimethylphosphanecarbodithioate"),
        ("CNNN(C)N(C)C=O", "1,2,4-trimethyltetraazane-1-carbaldehyde"),
        // (Phosphorus with an oxygen atom is the centre of an acid of its own.)
        ("CP(C)(=O)C(=O)O", "(dimethylphosphinoyl)formic acid"),
    ]);
    read_as(&[
        ("P,P-dimethylphosphanecarboxylic acid", "CP(C)C(=O)O"),
        ("1,1,1-trimethylsilanecarboxylic acid", "C[Si](C)(C)C(=O)O"),
        ("tetramethyldisiloxane-1,3-dicarboxylic acid", "C[Si](C)(O[Si](C)(C)C(=O)O)C(=O)O"),
        ("4-phenylselenosemicarbazide", "NNC(=[Se])Nc1ccccc1"),
        ("benzaldehyde selenosemicarbazone", "NC(=[Se])NN=Cc1ccccc1"),
    ]);
}

/// Their acyl groups (P-65.1.7.2.2, P-66.1.1.4.2.1).
#[test]
fn acyl_groups_of_hydrides() {
    both(&[
        ("OC(=O)c1ccc(cc1)C(=O)[Si](C)(C)C", "4-(trimethylsilanecarbonyl)benzoic acid"),
        ("OC(=O)c1ccc(cc1)C(=O)P(C)C", "4-(dimethylphosphanecarbonyl)benzoic acid"),
        ("OC(=O)c1ccc(cc1)NC(=O)[Si](C)(C)C", "4-(1,1,1-trimethylsilanecarboxamido)benzoic acid"),
        ("OC(=O)c1ccc(cc1)N(C)C(=O)P(C)C", "4-(N,P,P-trimethylphosphanecarboxamido)benzoic acid"),
        ("OC(=O)c1ccc(cc1)C(=S)[GeH3]", "4-(germanecarbothioyl)benzoic acid"),
        ("OC(=O)c1ccc(cc1)C(=O)[SiH2]O[SiH3]", "4-(disiloxanecarbonyl)benzoic acid"),
        ("OC(=O)c1ccc(cc1)C(=O)N=N", "4-[(Ξ)-diazenecarbonyl]benzoic acid"),
        ("OC(=O)CCC(=O)[Si](C)(C)C", "4-oxo-4-(trimethylsilyl)butanoic acid"),
    ]);
    read_as(&[("1-(trimethylsilanecarbonyl)piperidine", "C[Si](C)(C)C(=O)N1CCCCC1"), ("3-(germanecarbonyl)propanoic acid", "OC(=O)CCC(=O)[GeH3]")]);
}

/// Formazan as a parent and as a group (P-68.3.1.3.5): its numbers run along –N=N–C(–)=N–N<, it
/// takes suffixes, and its two double bonds have a configuration.
#[test]
fn formazans_as_parents_and_groups() {
    both(&[
        ("CNN=CN=NC", "(1Ξ,3Ξ)-1,5-dimethylformazan"),
        ("c1ccccc1/N=N/C(=N\\Nc1ccccc1)/C", "(1E,3Z)-3-methyl-1,5-diphenylformazan"),
        ("CCOC(=O)C(N=NC)=NNC", "ethyl (1Ξ,3Ξ)-1,5-dimethylformazan-3-carboxylate"),
        ("CNC(=O)C(N=Nc1ccccc1)=NNc1ccccc1", "(1Ξ,3Ξ)-N-methyl-1,5-diphenylformazan-3-carboxamide"),
        ("[K+].[O-]C(=O)C(N=Nc1ccccc1)=NNc1ccccc1", "potassium (1Ξ,3Ξ)-1,5-diphenylformazan-3-carboxylate"),
        ("NC(=O)NN=CN=NC", "(1Ξ,3Ξ)-1-methylformazan-5-carboxamide"),
        ("OC(=O)c1cccc(c1)NN=C(C)N=Nc1ccccc1", "3-[(1Ξ,3Ξ)-3-methyl-1-phenylformazan-5-yl]benzoic acid"),
        ("OC(=O)CC(C)=NN=CN=NC", "(3Ξ)-3-[(1Ξ,3Ξ)-1-methylformazan-5-ylidene]butanoic acid"),
        ("OC(=O)c1cccc(c1)NN=C(C)N=Nc1cccc(c1)C(=O)O", "3,3′-[(1Ξ,3Ξ)-3-methylformazan-1,5-diyl]dibenzoic acid"),
        ("CNN=C(N=NC)c1ccc(cc1)C(N=NC)=NNC", "(1Ξ,1′Ξ,3Ξ,3′Ξ)-3,3′-(1,4-phenylene)bis(1,5-dimethylformazan)"),
        ("OC(=O)c1ccc(cc1)NNNc1ccc(cc1)C(=O)O", "4,4′-(triazane-1,3-diyl)dibenzoic acid"),
        // A chain of carbon with a senior suffix takes its two arms as groups.
        ("OC(=O)CC(N=Nc1ccccc1)=NNc1ccccc1", "(3Ξ)-3-[(Ξ)-phenyldiazenyl]-3-(phenylhydrazinylidene)propanoic acid"),
    ]);
    read_as(&[
        ("triphenylformazan", "c1ccccc1NN=C(c1ccccc1)N=Nc1ccccc1"),
        ("1,5-diphenyl-3-formazancarboxylic acid", "OC(=O)C(N=Nc1ccccc1)=NNc1ccccc1"),
        ("3-chloro-1,5-diphenylformazan", "ClC(N=Nc1ccccc1)=NNc1ccccc1"),
        ("1,5-diphenylformazan-3-thiol", "SC(N=Nc1ccccc1)=NNc1ccccc1"),
        ("formazylbenzene", "c1ccccc1NN=C(c1ccccc1)N=Nc1ccccc1"),
        ("2,3,5-triphenyltetrazolium chloride", "[Cl-].c1ccccc1C2=NN([N+](=N2)c2ccccc2)c2ccccc2"),
        ("1,4-dimethyl-1,2,4-triazolium iodide", "[I-].CN1N=C[N+](C)=C1"),
    ]);
}

/// Imidic and hydrazonic acids of diazene and hydrazine, their sulfur acids, esters, halides and
/// amidines (P-65.1.3, P-68.3.1.2.4), and the same of carbonic acid (P-65.2.1).
#[test]
fn imidic_acids_of_nitrogen_hydrides() {
    both(&[
        ("CN=NC(S)=NNC", "(Ξ,1Ξ)-N,2-dimethyldiazenecarbohydrazonothioic acid"),
        ("CN=NC(OCC)=NC", "ethyl (1Ξ)-N,2-dimethyldiazenecarboximidate"),
        ("CN=NC(N)=NNC", "(Ξ,1Ξ)-N′,2-dimethyldiazenecarbohydrazonamide"),
        ("CN=NC(Cl)=NNC", "(Ξ,1Ξ)-N,2-dimethyldiazenecarbohydrazonoyl chloride"),
        ("NNC(=N)SCC", "ethyl hydrazinecarboximidothioate"),
        ("CNNC(=NC)SC", "methyl N,2-dimethylhydrazine-1-carboximidothioate"),
        ("CC(C)=NNC(=N)SC", "methyl 2-(propan-2-ylidene)hydrazine-1-carboximidothioate"),
        ("CCSC(N)=NN", "ethyl (Ξ)-carbamohydrazonothioate"),
        ("CSC(N)=NN=C(C)C", "methyl (Ξ)-N′-(propan-2-ylidene)carbamohydrazonothioate"),
        ("CNC(S)=NN", "(Ξ)-N-methylcarbamohydrazonothioic acid"),
        ("CSC(SC)=NN=C(C)C", "dimethyl N-(propan-2-ylidene)carbonohydrazonodithioate"),
        ("CCOC(O)=N", "ethyl hydrogen carbonimidate"),
        ("CCOC(S)=N", "O-ethyl S-hydrogen carbonimidothioate"),
        ("CSC(=N)Nc1nccs1", "methyl N-(1,3-thiazol-2-yl)carbamimidothioate"),
    ]);
    read_as(&[
        ("N-hydroxydiazenecarboximidic acid", "OC(N=N)=NO"),
        ("N-phenyldiazenecarboximidoyl chloride", "ClC(N=N)=Nc1ccccc1"),
        ("S-methylisothiosemicarbazide", "CSC(=N)NN"),
        ("4-phenyl-S-benzylisothiosemicarbazide", "NNC(SCc1ccccc1)=Nc1ccccc1"),
        ("S-methylthiosemicarbazide", "CSC(=N)NN"),
    ]);
}

/// Amines, their ions and thiols of silicon, germanium, tin and lead, one atom or a chain of them
/// (P-62.2.1.3, P-68.2.5, P-73.1.2.1).
#[test]
fn nitrogen_and_sulfur_on_silicon_and_its_kin() {
    both(&[
        ("N[SiH2][SiH3]", "disilanamine"),
        ("N[SiH2]O[SiH3]", "disiloxanamine"),
        ("CN(C)[Si](C)(C)[Si](C)(C)C", "N,N,1,1,2,2,2-heptamethyldisilan-1-amine"),
        ("C[Si](C)(O[Si](C)(C)N)N", "1,1,3,3-tetramethyldisiloxane-1,3-diamine"),
        ("CN(C)[Si](C)(C)[Si](C)(C)N(C)C", "N¹,N¹,N²,N²,1,1,2,2-octamethyldisilane-1,2-diamine"),
        ("C=N[SiH2][SiH3]", "N-disilanylmethanimine"),
        ("CN(C)[Sn](C)(C)C", "N,N,1,1,1-pentamethylstannanamine"),
        ("N[SiH2][SiH2]O", "2-aminodisilan-1-ol"),
        ("O[SiH2][SiH2]O", "disilane-1,2-diol"),
        ("S[SiH2][SiH3]", "disilanethiol"),
        ("[SiH3]S", "silanethiol"),
        ("C[SiH](S)S", "methylsilanedithiol"),
        ("C[Ge](C)(C)S", "trimethylgermanethiol"),
        ("C[Si](C)(C)[SeH]", "trimethylsilaneselenol"),
        ("[NH3+][SiH3]", "silanaminium"),
        ("C[N+](C)(C)[Si](C)(C)C", "N,N,N,1,1,1-hexamethylsilanaminium"),
        ("C[N+](C)(C)B", "N,N,N-trimethylboranaminium"),
        ("[NH3+][SiH2][SiH2][NH3+]", "disilane-1,2-bis(aminium)"),
        ("C[N+](C)(C)[Si](C)(C)[N+](C)(C)C", "N,N,N,N′,N′,N′,1,1-octamethylsilanebis(aminium)"),
        ("C[Si](C)(C)[P+](c1ccccc1)(c1ccccc1)c1ccccc1", "triphenyl(trimethylsilyl)phosphanium"),
        ("C[S+](C)[Si](C)(C)C", "dimethyl(trimethylsilyl)sulfanium"),
        ("C[P+](C)(C)B(C)C", "(dimethylboranyl)tri(methyl)phosphanium"),
        ("CC(=O)N[SiH2][SiH3]", "N-disilanylacetamide"),
        ("CC(=O)NB(C)C", "N-(dimethylboranyl)acetamide"),
        ("CS(=O)(=O)N[Ge](C)(C)C", "N-(trimethylgermyl)methanesulfonamide"),
        ("C[Si](C)(C)N=O", "trimethyl(nitroso)silane"),
        ("CC[Ge](CC)(CC)[N+](=O)[O-]", "triethyl(nitro)germane"),
        ("CP(C)[N+](=O)[O-]", "dimethyl(nitro)phosphane"),
    ]);
    read_as(&[("1,1,1-trimethylsilanethiol", "C[Si](C)(C)S"), ("N,N-dimethyltrimethylsilylamine", "CN(C)[Si](C)(C)C"), ("methylsilanebis(aminium)", "C[SiH]([NH3+])[NH3+]")]);
}

/// Silyl groups and their kin end the esters of thio acids as they do those of the oxygen ones
/// (P-65.6.3.1.2), on the atom that the letter says; a substituted alkyl group stands in
/// brackets after it. And chains of unlike chalcogen atoms (P-63.3.1).
#[test]
fn silyl_groups_on_sulfur_and_mixed_chalcogen_chains() {
    both(&[
        ("CC(=O)S[Si](C)(C)C", "S-(trimethylsilyl) ethanethioate"),
        ("CC(=S)O[Si](C)(C)C", "O-(trimethylsilyl) ethanethioate"),
        ("CC(=S)S[Si](C)(C)C", "trimethylsilyl ethane(dithioate)"),
        ("CC(=O)[Se][Si](C)(C)C", "Se-(trimethylsilyl) ethaneselenoate"),
        ("c1ccccc1C(=O)S[Sn](CCCC)(CCCC)CCCC", "S-(tributylstannyl) benzenecarbothioate"),
        ("COC(=O)S[Si](C)(C)C", "O-methyl S-(trimethylsilyl) carbonothioate"),
        ("CS(=O)(=O)S[Si](C)(C)C", "S-(trimethylsilyl) methanesulfonothioate"),
        ("CCOP(=O)(OCC)S[Si](C)(C)C", "O,O-diethyl S-(trimethylsilyl) phosphorothioate"),
        ("C[Si](C)(C)SC(=O)CCC(=O)S[Si](C)(C)C", "S,S-bis(trimethylsilyl) butanebis(thioate)"),
        ("C[SiH2]OC(=O)O[SiH2]C", "bis(methylsilyl) carbonate"),
        ("C[SiH2]OS(=O)(=O)O[SiH2]C", "bis(methylsilyl) sulfate"),
        ("CC(=O)SCC(F)(F)F", "S-(2,2,2-trifluoroethyl) ethanethioate"),
        ("CC(=S)OCCl", "O-(chloromethyl) ethanethioate"),
        ("CS(=O)(=O)SC(F)(F)F", "S-(trifluoromethyl) methanesulfonothioate"),
        ("C1(=CC=CC=C1)S[Se]C1=CC=CC=C1", "[(phenylselanyl)sulfanyl]benzene"),
        ("CC[Se][Te]C", "[(methyltellanyl)selanyl]ethane"),
        ("OC(=O)CC[Se][Te]C", "3-[(methyltellanyl)selanyl]propanoic acid"),
        ("C[Se][Si](C)(C)C", "trimethyl(methylselanyl)silane"),
        ("C[Te][Te][Si](C)(C)C", "trimethyl(methylditellanyl)silane"),
    ]);
    read_as(&[("S-trimethylsilyl ethanethioate", "CC(=O)S[Si](C)(C)C"), ("[(phenylsulfanyl)selanyl]benzene", "C1(=CC=CC=C1)S[Se]C1=CC=CC=C1")]);
}

/// Hydroxylamine, whose oxygen atom takes suffixes (P-68.3.1.1.1.4), and diazene, whose one
/// suffix has no number (P-68.3.1.3.4).
#[test]
fn suffixes_on_hydroxylamine_and_diazene() {
    both(&[
        ("CNOC(=O)O", "N-methylhydroxylamine-O-carboxylic acid"),
        ("CCOC(=O)ON(C)C", "ethyl N,N-dimethylhydroxylamine-O-carboxylate"),
        ("CC(C)=NOC(=O)OC", "methyl N-(propan-2-ylidene)hydroxylamine-O-carboxylate"),
        ("NOC#N", "hydroxylamine-O-carbonitrile"),
        ("NOC(N)=S", "hydroxylamine-O-carbothioamide"),
        ("NOC(=O)Cl", "hydroxylamine-O-carbonyl chloride"),
        ("CN(C)OS(=O)(=O)O", "N,N-dimethylhydroxylamine-O-sulfonic acid"),
        ("[K+].NOS(=O)(=O)[O-]", "potassium hydroxylamine-O-sulfonate"),
        ("NOS(N)(=O)=O", "hydroxylamine-O-sulfonamide"),
        ("NOC(C)=O", "1-(aminooxy)ethan-1-one"),
        ("CN=NC#N", "(Ξ)-methyldiazenecarbonitrile"),
        ("CCOC(=O)N=Nc1ccc(Cl)cc1", "ethyl (Ξ)-(4-chlorophenyl)diazenecarboxylate"),
        ("NC(=O)N=Nc1ccc(Cl)cc1", "(1Ξ)-2-(4-chlorophenyl)diazenecarboxamide"),
        ("CNC(=S)N=NC", "(1Ξ)-N,2-dimethyldiazenecarbothioamide"),
    ]);
    read_as(&[("2-methyldiazene-1-carboxamide", "CN=NC(N)=O"), ("phenyldiazene-1-carbonitrile", "N#CN=Nc1ccccc1")]);
}

/// A name that leaves out the number of a group, of a suffix or of a double bond is read where
/// only one compound can have it (P-14.3.4) or everybody means the same one; otherwise the
/// number is asked for.
#[test]
fn names_that_leave_out_a_number() {
    for name in [
        "dibromobutane", "dichloropropane", "bromochloroethane", "diphenylethane", "tetramethylethane", "bromoundecene", "chloropropene", "hexanediol", "propanediol", "diaminopropane", "hexenol", "hexenal",
        "bromohexanoic acid", "hydroxydecanoic acid", "ethyl bromobutyrate", "chloropropionaldehyde", "bromobutanone", "phenylethanol", "dichloropropanol", "mercaptopropionic acid", "butanediol dinitrate",
        "tripropoxyethylamine", "methylpentane", "hexanone", "pentanedione", "hexadiene", "methylpropanamide", "дибромбутан",
    ] {
        assert!(matches!(crate::apart::typed_name(name), Err(true)), "{name}");
    }
    for name in ["dibromobutanane", "hexenolal"] {
        assert!(matches!(crate::apart::typed_name(name), Err(false)), "{name}");
    }
    read_as(&[
        // Every place filled, or all places alike.
        ("pentafluoroethane", "FC(F)(F)C(F)F"),
        ("tetramethylethylene", "CC(C)=C(C)C"),
        ("chloropentafluoroethane", "FC(F)(F)C(F)(F)Cl"),
        ("mercaptosuccinic acid", "OC(=O)CC(S)C(=O)O"),
        ("chloroacetaldehyde", "ClCC=O"),
        ("propanetriol", "OCC(O)CO"),
        ("propadiene", "C=C=C"),
        ("butadiene", "C=CC=C"),
        // At the end of a chain.
        ("bromobutane", "CCCCBr"),
        ("diaminobutane", "NCCCCN"),
        ("hexanediamine", "NCCCCCCN"),
        ("propanedithiol", "SCCCS"),
        ("hexanediol diacrylate", "C=CC(=O)OCCCCCCOC(=O)C=C"),
        ("butanediol diglycidyl ether", "C1OC1COCCCCOCC1CO1"),
        ("mercaptoundecanoic acid", "OC(=O)CCCCCCCCCCS"),
        ("sodium mercaptoundecanoate", "[Na+].[O-]C(=O)CCCCCCCCCCS"),
        ("aminocaprylic acid", "OC(=O)CCCCCCCN"),
        ("maleimidopropionic acid", "OC(=O)CCN1C(=O)C=CC1=O"),
        ("ethyl phenylvalerate", "CCOC(=O)CCCCc1ccccc1"),
        // Known by these short names.
        ("diaminobutyric acid", "NCCC(N)C(=O)O"),
        ("dimercaptosuccinic acid", "OC(=O)C(S)C(S)C(=O)O"),
        ("dimethoxypropane", "CC(C)(OC)OC"),
        ("butanetriol", "OCCC(O)CO"),
        ("dichloroethyl ether", "ClCCOCCCl"),
        ("difluoroethyl acetate", "CC(=O)OCC(F)F"),
        ("tetrafluoropropanol", "OCC(F)(F)C(F)F"),
        ("dichlorotrifluoroethane", "FC(F)(F)C(Cl)Cl"),
        ("diphenylhexatriene", "C(=CC=CC=Cc1ccccc1)c1ccccc1"),
        ("dimethyl ketoglutarate", "COC(=O)CCC(=O)C(=O)OC"),
        ("octyl cyanoacrylate", "C=C(C#N)C(=O)OCCCCCCCC"),
        ("(carbethoxyethylidene)triphenylphosphorane", "CCOC(=O)C(C)=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
    ]);
    // The groups of an ester: free where the acid groups are alike, and a protecting group on
    // nitrogen.
    for name in ["ethyl methyl 2-methylbutanedioate", "ethyl dihydrogen citrate", "methyl hydrogen itaconate", "methyl hydrogen 3-nitrophthalate", "sodium methyl 2-methylbutanedioate"] {
        assert!(matches!(crate::apart::typed_name(name), Err(true)), "{name}");
    }
    read_as(&[
        ("ethyl methyl pyridine-3,5-dicarboxylate", "CCOC(=O)c1cncc(c1)C(=O)OC"),
        ("tert-butyl methyl pyrrolidine-1,2-dicarboxylate", "CC(C)(C)OC(=O)N1CCCC1C(=O)OC"),
        ("1-ethyl dihydrogen citrate", "CCOC(=O)CC(O)(C(=O)O)CC(=O)O"),
        ("2-ethyl dihydrogen citrate", "CCOC(=O)C(O)(CC(=O)O)CC(=O)O"),
        ("1-ethyl hydrogen 2-methylbutanedioate", "CCOC(=O)C(C)CC(=O)O"),
    ]);
}

/// Two acyl groups joined by two chalcogen atoms, one of them that of a carbonate; the esters
/// and ions of peroxysulfuric acid and its kin; and these acids as groups on another one.
#[test]
fn peroxy_anhydrides_and_peroxysulfates() {
    both(&[
        ("CCOC(=O)OOC(C)=O", "acetic (ethyl carbonic) peroxyanhydride"),
        ("CCOC(=O)OOC(=O)c1ccccc1", "benzoic (ethyl carbonic) peroxyanhydride"),
        ("CCOC(=O)SSC(=O)N1CCCC1", "(ethyl carbonic) pyrrolidine-1-carboxylic dithioperoxyanhydride"),
        ("CCOC(=O)[Se][Se]C(C)=O", "acetic (ethyl carbonic) diselenoperoxyanhydride"),
        ("COOS(=O)(=O)O", "OO-methyl hydrogen sulfuroperoxoate"),
        ("COOS(=O)(=O)OC", "O,OO-dimethyl sulfuroperoxoate"),
        ("COS(=O)(=O)OO", "O-methyl OO-hydrogen sulfuroperoxoate"),
        ("[K+].CC(C)(C)OOS(=O)(=O)[O-]", "potassium OO-tert-butyl sulfuroperoxoate"),
        ("[K+].CC(C)(C)OOP(=O)([O-])O", "potassium OO-tert-butyl hydrogen phosphoroperoxoate"),
        ("[K+].OOP([O-])(O)=O", "potassium dihydrogen phosphoroperoxoate"),
        ("CSSS(=O)(=O)O", "SS-methyl hydrogen sulfuro(dithioperoxoate)"),
        ("COSS(=O)(=O)O", "SO-methyl hydrogen sulfuro(thioperoxoate)"),
        ("CSOS(=O)(=O)O", "OS-methyl hydrogen sulfuro(thioperoxoate)"),
        ("[Na+].CSSS(=O)(=O)[O-]", "sodium SS-methyl sulfuro(dithioperoxoate)"),
        ("C[Se]S(=O)(=O)O", "Se-methyl hydrogen sulfuroselenoate"),
        ("OC(=O)CSSS(=O)(=O)O", "(sulfodisulfanyl)acetic acid"),
        ("OC(=O)COOS(=O)(=O)O", "(sulfoperoxy)acetic acid"),
        ("OC(=O)CSSP(=O)(O)O", "(phosphonodisulfanyl)acetic acid"),
        ("OC(=O)CSSS(C)(=O)=O", "[(methanesulfonyl)disulfanyl]acetic acid"),
        ("OC(=O)COOP(=O)(OCC)OCC", "[(diethoxyphosphoryl)peroxy]acetic acid"),
    ]);
}

/// A complex ion in a salt has its oxidation number, or the number of its charge, and no number
/// for how many there are; and so has the ion of a metallocene.
#[test]
fn salts_of_complexes() {
    both(&[
        ("[Co+3]([NH3])([NH3])([NH3])([NH3])([NH3])[NH3].[Cl-].[Cl-].[Cl-]", "hexaamminecobalt(III) chloride"),
        ("[K+].[K+].Cl[Pt-2](Cl)(Cl)Cl", "potassium tetrachloridoplatinate(II)"),
        ("[Cu+2]([NH3])([NH3])([NH3])[NH3].[O-]S(=O)(=O)[O-]", "tetraamminecopper(II) sulfate"),
        ("CCCC[N+](CCCC)(CCCC)CCCC.Cl[Au-](Cl)(Cl)Cl", "N,N,N-tributylbutan-1-aminium tetrachloridoaurate(III)"),
        ("CCCCN1C=C[N+](C)=C1.CCCCN1C=C[N+](C)=C1.Cl[Pd-2](Cl)(Cl)Cl", "1-butyl-3-methyl-1H-imidazol-3-ium tetrachloridopalladate(II)"),
        ("[NH3][Ag+][NH3].[O-]C(=O)c1ccccc1", "diamminesilver(I) benzoate"),
        ("[K+].[O-][Mn](=O)(=O)=O", "potassium permanganate"),
        ("[Fe+3].[CH-]1C=CC=C1.[CH-]1C=CC=C1.F[P-](F)(F)(F)(F)F", "bis(η⁵-cyclopentadienyl)iron(1+) hexafluorophosphate"),
    ]);
    read_as(&[
        ("hexaamminecobalt(III) tris(benzoate)", "[Co+3]([NH3])([NH3])([NH3])([NH3])([NH3])[NH3].[O-]C(=O)c1ccccc1.[O-]C(=O)c1ccccc1.[O-]C(=O)c1ccccc1"),
        ("1-ethyl-3-methylimidazolium tetrachloroferrate(III)", "CCN1C=C[N+](C)=C1.Cl[Fe-](Cl)(Cl)Cl"),
        ("ferrocenium hexafluorophosphate", "[Fe+3].[CH-]1C=CC=C1.[CH-]1C=CC=C1.F[P-](F)(F)(F)(F)F"),
    ]);
    let d = crate::formats::parse_smiles("CCCC[N+](CCCC)(CCCC)CCCC.Cl[Au-](Cl)(Cl)Cl").unwrap();
    for (language, want) in [("ru", "тетрахлоридоаурат(III) N,N,N-трибутилбутан-1-аминия"), ("de", "N,N,N-Tributylbutan-1-aminiumtetrachloridoaurat(III)")] {
        let own = crate::localname::names(crate::localname::grammar(language), || crate::names::structure_names(&d)).0;
        assert_eq!(own.as_deref(), Some(want), "{language}");
    }
}

/// Unlike groups on acid groups of a multiplied acid that are not all alike have the numbers of
/// these, with the marks of the units; so have the acids of a mixed anhydride.
#[test]
fn unlike_groups_on_a_multiplied_acid() {
    both(&[
        ("CCOC(=O)CN(CC(=O)OCC)CCN(CC(=O)OC)CC(=O)OC", "1,1′-diethyl 1″,1‴-dimethyl 2,2′,2″,2‴-(ethane-1,2-diyldinitrilo)tetraacetate"),
        ("CCOC(=O)CN(CC(=O)OC)CCN(CC(=O)OC)CC(=O)OCC", "1,1″-diethyl 1′,1‴-dimethyl 2,2′,2″,2‴-(ethane-1,2-diyldinitrilo)tetraacetate"),
        ("CCOC(=O)CN(CC(=O)OC)CCN(CC(=O)OC)CC(=O)OC", "ethyl trimethyl 2,2′,2″,2‴-(ethane-1,2-diyldinitrilo)tetraacetate"),
        ("CCOC(=O)Cc1ccc(C)c(CC(=O)OC)c1", "1-ethyl 1′-methyl 2,2′-(4-methyl-1,3-phenylene)diacetate"),
        ("CCOC(=O)Cc1cccc(CC(=O)OC)c1", "ethyl methyl 2,2′-(1,3-phenylene)diacetate"),
        ("CC(=O)OC(=O)CN(CC(=O)OC(C)=O)CCN(CC(=O)OC(C)=O)CC(=O)OC(C)=O", "tetraacetic 2,2′,2″,2‴-(ethane-1,2-diyldinitrilo)tetraacetic tetraanhydride"),
        ("CC(=O)OC(=O)CN(CC(=O)OC(C)=O)CCN(CC(=O)OC(=O)CC)CC(=O)OC(=O)CC", "1,1′-diacetic 1″,1‴-dipropanoic 2,2′,2″,2‴-(ethane-1,2-diyldinitrilo)tetraacetic tetraanhydride"),
        ("C[Bi](C)OC(=O)OC", "dimethylbismuthanyl methyl carbonate"),
    ]);
    read_as(&[
        ("1-ethyl 1'-methyl 4,4'-oxydibenzoate", "CCOC(=O)c1ccc(cc1)Oc1ccc(cc1)C(=O)OC"),
        ("1-tert-butyl 1'-methyl 4,4'-methylenedi(piperidine-1-carboxylate)", "CC(C)(C)OC(=O)N1CCC(CC1)CC1CCN(CC1)C(=O)OC"),
    ]);
    for name in ["diethyl dimethyl 2,2′,2″,2‴-(ethane-1,2-diyldinitrilo)tetraacetate", "ethyl methyl 2,2′-(4-methyl-1,3-phenylene)diacetate"] {
        assert!(matches!(crate::apart::typed_name(name), Err(true)), "{name}");
    }
}

/// Rings and groups that leave out a number: asked for, or the one that everybody means.
#[test]
fn rings_that_leave_out_a_number() {
    for name in [
        "bromochloroferrocene", "dibromoferrocene", "ferrocenedicarboxylic acid", "bromoferrocenecarboxylic acid", "piperidinone", "pyridinone", "cyclohexanedione", "4-methylcyclohexenone", "octenylbenzene",
        "hexenyl acetate",
    ] {
        assert!(matches!(crate::apart::typed_name(name), Err(true)), "{name}");
    }
    read_as(&[
        ("cyclohexenone", "O=C1C=CCCC1"),
        ("pyrrolidinone", "O=C1CCCN1"),
        ("N-methylpyrrolidinone", "CN1CCCC1=O"),
        ("octenylsuccinic anhydride", "CCCCCC=CCC1CC(=O)OC1=O"),
        ("decamethylferrocene", "CC1=C(C)[C-](C)C(C)=C1C.CC1=C(C)[C-](C)C(C)=C1C.[Fe+2]"),
        ("dimethyl2-oxo-2-phenylethylphosphonate", "COP(=O)(OC)CC(=O)c1ccccc1"),
    ]);
}
