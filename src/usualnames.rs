//! Usual names of drugs, natural products, dyes, solvents, reagents and inorganic compounds, in
//! English and in Russian, and the letters that stand for some of them. They are read and never
//! given: Formula writes the systematic name, or a usual name that the rules keep
//! (`compounds`).

use std::collections::HashMap;
use std::sync::OnceLock;

/// The names in English, the compound and the names in Russian. The compound is a name that the
/// reader takes or, after "smi:", its structure. Several names have semicolons between them;
/// they are in small letters, the Russian ones with "е" for "ё" and "иод" for "йод".
const NAMES: &[(&str, &str, &str)] = &[
    // Rings, hydrocarbons, solvents.
    ("acenaphthene", "1,2-dihydroacenaphthylene", "аценафтен"), ("phenalene;perinaphthene", "1H-phenalene", "фенален"), ("anthrone", "anthracen-9(10H)-one", "антрон"),
    ("phenanthrenequinone;9,10-phenanthrenequinone;phenanthraquinone;9,10-phenanthraquinone", "phenanthrene-9,10-dione", "фенантренхинон;9,10-фенантренхинон"),
    ("β-carboline;norharmane;norharman", "9H-pyrido[3,4-b]indole", "β-карболин;норгарман"), ("2-indolinone", "1,3-dihydro-2H-indol-2-one", "2-индолинон"),
    ("skatole;skatol", "3-methyl-1H-indole", "скатол"), ("gramine", "1-(1H-indol-3-yl)-N,N-dimethylmethanamine", "грамин"),
    ("1,2-benzisoxazole;benzisoxazole", "1,2-benzoxazole", "1,2-бензизоксазол;бензизоксазол"),
    ("1,2-benzisothiazole;benzisothiazole", "1,2-benzothiazole", "1,2-бензизотиазол;бензизотиазол"),
    ("benzodioxole;methylenedioxybenzene;1,2-methylenedioxybenzene", "2H-1,3-benzodioxole", "бензодиоксол;метилендиоксибензол;1,2-метилендиоксибензол"),
    ("quinaldine", "2-methylquinoline", "хинальдин"), ("lepidine", "4-methylquinoline", "лепидин"), ("2-pyrone;α-pyrone", "2H-pyran-2-one", "2-пирон;α-пирон"),
    ("4-pyrone;γ-pyrone", "4H-pyran-4-one", "4-пирон;γ-пирон"),
    ("n-vinylpyrrolidone;n-vinyl-2-pyrrolidone;vinylpyrrolidone", "1-ethenylpyrrolidin-2-one", "N-винилпирролидон;N-винил-2-пирролидон;винилпирролидон"),
    ("flavanone", "2-phenyl-2,3-dihydro-4H-1-benzopyran-4-one", "флаванон"), ("dihydropyran", "3,4-dihydro-2H-pyran", "дигидропиран"),
    ("hexamethyleneimine;hexamethylenimine", "azepane", "гексаметиленимин"), ("triethylenediamine;diazabicyclooctane", "1,4-diazabicyclo[2.2.2]octane", "триэтилендиамин"),
    ("diazabicycloundecene", "1,8-diazabicyclo[5.4.0]undec-7-ene", ""), ("pseudocumene", "1,2,4-trimethylbenzene", ""), ("hemimellitene", "1,2,3-trimethylbenzene", "гемимеллитол"),
    ("cymene", "1-methyl-4-(propan-2-yl)benzene", ""), ("cyclopentadiene", "cyclopenta-1,3-diene", "циклопентадиен"), ("α-naphthol", "naphthalen-1-ol", ""),
    ("β-naphthol", "naphthalen-2-ol", ""), ("α-naphthylamine", "naphthalen-1-amine", ""), ("β-naphthylamine", "naphthalen-2-amine", ""),
    ("benzalacetone;benzylideneacetone", "4-phenylbut-3-en-2-one", ""), ("benzalacetophenone", "1,3-diphenylprop-2-en-1-one", ""), ("carbodiimide", "methanediimine", "карбодиимид"),
    ("picryl chloride", "2-chloro-1,3,5-trinitrobenzene", "пикрилхлорид"), ("ethyl picrate", "2-ethoxy-1,3,5-trinitrobenzene", "этилпикрат"),
    ("menthyl acetate", "5-methyl-2-(propan-2-yl)cyclohexyl acetate", "ментилацетат"), ("bornyl acetate", "rel-(1R,2S,4R)-1,7,7-trimethylbicyclo[2.2.1]heptan-2-yl acetate", "борнилацетат"),
    ("myrcene;β-myrcene", "7-methyl-3-methylideneocta-1,6-diene", "мирцен"), ("squalene", "(6E,10E,14E,18E)-2,6,10,15,19,23-hexamethyltetracosa-2,6,10,14,18,22-hexaene", "сквален"),
    ("squalane", "2,6,10,15,19,23-hexamethyltetracosane", "сквалан"), ("α-pinene", "2,6,6-trimethylbicyclo[3.1.1]hept-2-ene", ""),
    ("β-pinene", "6,6-dimethyl-2-methylidenebicyclo[3.1.1]heptane", "β-пинен"), ("terpineol;α-terpineol", "2-(4-methylcyclohex-3-en-1-yl)propan-2-ol", "терпинеол;α-терпинеол"),
    ("thujone", "4-methyl-1-(propan-2-yl)bicyclo[3.1.0]hexan-3-one", "туйон"), ("monoglyme", "1,2-dimethoxyethane", ""), ("triglyme", "2,5,8,11-tetraoxadodecane", ""),
    ("ethylene chloride", "1,2-dichloroethane", ""), ("ethylene bromide", "1,2-dibromoethane", "бромистый этилен"),
    ("glycerol monostearate;glyceryl monostearate;monostearin", "2,3-dihydroxypropyl octadecanoate", "моностеарат глицерина;моностеарин"),
    ("performic acid", "methaneperoxoic acid", "надмуравьиная кислота"),
    ("trifluoroperacetic acid;trifluoroperoxyacetic acid", "trifluoroethaneperoxoic acid", "трифторнадуксусная кислота;трифторперуксусная кислота"),
    ("diethyl homophthalate", "ethyl 2-(2-ethoxy-2-oxoethyl)benzoate", "диэтилгомофталат"), ("dimethyl homophthalate", "methyl 2-(2-methoxy-2-oxoethyl)benzoate", "диметилгомофталат"),
    ("dehydroacetic acid", "3-acetyl-6-methyl-2H-pyran-2,4(3H)-dione", "дегидроацетовая кислота;дегидрацетовая кислота"),
    ("erythorbic acid;isoascorbic acid", "smi:C([C@H]([C@@H]1C(=C(C(=O)O1)O)O)O)O", "эриторбиновая кислота;изоаскорбиновая кислота"),
    ("gibberellic acid", "smi:C[C@@]12[C@H](C=C[C@@]3([C@@H]1[C@@H]([C@]45[C@H]3CC[C@](C4)(C(=C)C5)O)C(=O)O)OC2=O)O", "гибберелловая кислота"),
    ("folic acid;pteroylglutamic acid", "smi:C1=CC(=CC=C1C(=O)N[C@@H](CCC(=O)O)C(=O)O)NCC2=CN=C3C(=N2)C(=O)NC(=N3)N", "фолиевая кислота"),
    ("cholic acid", "smi:C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1([C@H](C[C@H]3[C@H]2[C@@H](C[C@H]4[C@@]3(CC[C@H](C4)O)C)O)O)C", "холевая кислота"),
    ("lactide", "3,6-dimethyl-1,4-dioxane-2,5-dione", ""), ("β-carotene", "smi:CC1=C(C(CCC1)(C)C)/C=C/C(=C/C=C/C(=C/C=C/C=C(/C=C/C=C(/C=C/C2=C(CCCC2(C)C)C)\\C)\\C)/C)/C", "β-каротин"),
    // Reagents.
    ("diphosgene", "trichloromethyl carbonochloridate", ""), ("ethoxalyl chloride", "ethyl chloro(oxo)acetate", "этоксалилхлорид"),
    ("carbobenzoxy chloride;carbobenzyloxy chloride", "benzyl carbonochloridate", "карбобензоксихлорид"), ("diethyl pyrocarbonate", "diethyl dicarbonate", ""),
    ("dicumyl peroxide", "smi:CC(C)(C1=CC=CC=C1)OOC(C)(C)C2=CC=CC=C2", "перекись дикумила;пероксид дикумила;дикумилпероксид"),
    ("hünig's base;hunig's base;hünig base;hunig base", "N-ethyl-N-(propan-2-yl)propan-2-amine", ""),
    ("p-nosyl chloride;4-nosyl chloride", "4-nitrobenzene-1-sulfonyl chloride", "п-нозилхлорид;4-нозилхлорид"),
    ("o-nosyl chloride;2-nosyl chloride", "2-nitrobenzene-1-sulfonyl chloride", "о-нозилхлорид;2-нозилхлорид"), ("brosyl chloride", "4-bromobenzene-1-sulfonyl chloride", "брозилхлорид"),
    ("dess-martin periodinane;dess-martin reagent", "smi:CC(=O)OI1(C2=CC=CC=C2C(=O)O1)(OC(=O)C)OC(=O)C", "периодинан десса-мартина;реагент десса-мартина;реактив десса-мартина"),
    ("iodosobenzene;iodosylbenzene", "smi:O=Ic1ccccc1", "иодозобензол;иодозилбензол"), ("iodoxybenzene;iodylbenzene", "smi:O=I(=O)c1ccccc1", "иодоксибензол;иодилбензол"),
    ("2-iodosobenzoic acid;o-iodosobenzoic acid;2-iodosylbenzoic acid", "smi:OC(=O)c1ccccc1I=O", "2-иодозобензойная кислота;о-иодозобензойная кислота;2-иодозилбензойная кислота"),
    ("2-iodoxybenzoic acid;o-iodoxybenzoic acid;2-iodylbenzoic acid", "smi:C1=CC=C(C(=C1)C(=O)O)I(=O)=O", "2-иодоксибензойная кислота;о-иодоксибензойная кислота"),
    ("ceric ammonium nitrate;ammonium cerium(iv) nitrate;ammonium ceric nitrate", "smi:[NH4+].[NH4+].[N+](=O)([O-])[O-].[N+](=O)([O-])[O-].[N+](=O)([O-])[O-].[N+](=O)([O-])[O-].[N+](=O)([O-])[O-].[N+](=O)([O-])[O-].[Ce+4]", ""),
    ("tetrakis(triphenylphosphine)palladium;tetrakis(triphenylphosphane)palladium;palladium tetrakis(triphenylphosphine)", "tetrakis(triphenylphosphine)palladium(0)", "тетракис(трифенилфосфин)палладий"),
    ("nickelocene", "bis(η⁵-cyclopentadienyl)nickel", "никелоцен"), ("cobaltocene", "bis(η⁵-cyclopentadienyl)cobalt", "кобальтоцен"),
    ("ruthenocene", "bis(η⁵-cyclopentadienyl)ruthenium", "рутеноцен"),
    ("titanocene dichloride;bis(cyclopentadienyl)titanium dichloride", "smi:C12C3C4C5C1[Ti]23451234(Cl)(Cl)C5C1C2C3C45", "титаноцендихлорид;дихлорид титаноцена"),
    ("zirconocene dichloride;bis(cyclopentadienyl)zirconium dichloride", "smi:C12C3C4C5C1[Zr]23451234(Cl)(Cl)C5C1C2C3C45", "цирконоцендихлорид;дихлорид цирконоцена"),
    ("dicobalt octacarbonyl;octacarbonyldicobalt", "smi:O#C[Co]12(C#O)(C#O)C(=O)[Co]1(C#O)(C#O)(C#O)C2=O", "октакарбонил дикобальта;октакарбонилдикобальт"),
    // Inorganic compounds.
    ("hydrobromic acid", "smi:Br", ""), ("hydroiodic acid;hydriodic acid", "smi:I", ""), ("hydrofluoric acid", "smi:F", ""),
    ("chlorosulfonic acid;chlorosulfuric acid", "smi:OS(Cl)(=O)=O", "хлорсульфоновая кислота"), ("fluorosulfonic acid;fluorosulfuric acid", "smi:OS(F)(=O)=O", "фторсульфоновая кислота"),
    ("tetrafluoroboric acid;fluoroboric acid;fluoboric acid", "smi:[H+].F[B-](F)(F)F", "тетрафторборная кислота;борфтористоводородная кислота"),
    ("hexafluorophosphoric acid", "smi:[H+].F[P-](F)(F)(F)(F)F", "гексафторфосфорная кислота"),
    ("hexafluorosilicic acid;fluorosilicic acid;fluosilicic acid", "smi:[H+].[H+].F[Si-2](F)(F)(F)(F)F", "гексафторкремниевая кислота;кремнефтористоводородная кислота"),
    ("pyrophosphoric acid", "diphosphoric acid", "пирофосфорная кислота"), ("hypophosphorous acid", "phosphinic acid", "фосфорноватистая кислота"),
    ("chromic acid", "smi:O[Cr](O)(=O)=O", "хромовая кислота"), ("dichromic acid", "smi:O[Cr](=O)(=O)O[Cr](O)(=O)=O", "двухромовая кислота;дихромовая кислота"),
    ("permanganic acid", "smi:O[Mn](=O)(=O)=O", "марганцовая кислота"), ("cyanogen;dicyanogen", "smi:N#CC#N", "дициан"), ("cyanogen chloride", "smi:ClC#N", "хлорциан"),
    ("cyanogen bromide", "smi:BrC#N", "бромциан;бромистый циан"), ("cyanogen iodide", "smi:IC#N", "иодциан;иодистый циан"),
    ("carbonyl sulfide;carbon oxysulfide", "smi:O=C=S", "сероокись углерода;карбонилсульфид"), ("nitrosyl chloride", "smi:ClN=O", "нитрозилхлорид;хлористый нитрозил"),
    ("nitrosyl bromide", "smi:BrN=O", "нитрозилбромид;бромистый нитрозил"), ("calcium carbide", "smi:[Ca+2].[C-]#[C-]", "карбид кальция"),
    ("sodium tetraborate", "smi:B1(OB2OB(OB(O1)O2)[O-])[O-].[Na+].[Na+]", "тетраборат натрия"),
    ("sodium tetraborate decahydrate;borax", "smi:B1(OB2OB(OB(O1)O2)[O-])[O-].O.O.O.O.O.O.O.O.O.O.[Na+].[Na+]", "бура;тетраборат натрия декагидрат;декагидрат тетрабората натрия"),
    ("potassium ferricyanide;potassium hexacyanoferrate(iii);potassium hexacyanidoferrate(iii);tripotassium hexacyanidoferrate(iii)", "smi:[K+].[K+].[K+].N#C[Fe-3](C#N)(C#N)(C#N)(C#N)C#N", "красная кровяная соль;железосинеродистый калий;феррицианид калия;гексацианоферрат(III) калия"),
    ("potassium ferrocyanide;potassium hexacyanoferrate(ii);potassium hexacyanidoferrate(ii);tetrapotassium hexacyanidoferrate(ii)", "smi:[K+].[K+].[K+].[K+].N#C[Fe-4](C#N)(C#N)(C#N)(C#N)C#N", "желтая кровяная соль;железистосинеродистый калий;ферроцианид калия;гексацианоферрат(II) калия"),
    ("nitronium tetrafluoroborate", "smi:O=[N+]=O.F[B-](F)(F)F", "тетрафторборат нитрония"), ("nitrosonium tetrafluoroborate", "smi:N#[O+].F[B-](F)(F)F", "тетрафторборат нитрозония"),
    ("urea nitrate", "smi:NC(N)=O.O[N+](=O)[O-]", "нитрат мочевины;азотнокислая мочевина"), ("hydroxylamine oxalate", "smi:NO.NO.OC(=O)C(O)=O", "оксалат гидроксиламина"),
    ("adenine sulfate", "smi:C1=NC2=NC=NC(=C2N1)N.C1=NC2=NC=NC(=C2N1)N.OS(=O)(=O)O", "сульфат аденина"),
    ("atropine sulfate", "smi:CN1C2CCC1CC(C2)OC(=O)C(CO)c1ccccc1.CN1C2CCC1CC(C2)OC(=O)C(CO)c1ccccc1.OS(O)(=O)=O", "атропина сульфат;сульфат атропина"),
    ("nickel tetracarbonyl;nickel carbonyl", "tetracarbonylnickel(0)", "карбонил никеля;тетракарбонил никеля"),
    ("iron pentacarbonyl;pentacarbonyliron", "pentacarbonyliron(0)", "пентакарбонил железа"),
    ("chromium hexacarbonyl;hexacarbonylchromium;chromium carbonyl", "hexacarbonylchromium(0)", "гексакарбонил хрома"),
    ("molybdenum hexacarbonyl;hexacarbonylmolybdenum", "hexacarbonylmolybdenum(0)", "гексакарбонил молибдена"),
    ("tungsten hexacarbonyl;hexacarbonyltungsten", "hexacarbonyltungsten(0)", "гексакарбонил вольфрама"), ("diborane;diborane(6)", "smi:[BH2]1[H][BH2][H]1", "диборан"),
    // Alkaloids, vitamins, hormones, drugs, pesticides.
    ("papaverine", "1-[(3,4-dimethoxyphenyl)methyl]-6,7-dimethoxyisoquinoline", "папаверин"),
    ("strychnine", "smi:C1CN2CC3=CCO[C@H]4CC(=O)N5[C@H]6[C@H]4[C@H]3C[C@H]2[C@@]61C7=CC=CC=C75", "стрихнин"),
    ("camptothecin", "smi:CC[C@@]1(C2=C(COC1=O)C(=O)N3CC4=CC5=CC=CC=C5N=C4C3=C2)O", "камптотецин"), ("berberine", "smi:COC1=C(C2=C[N+]3=C(C=C2C=C1)C4=CC5=C(C=C4CC3)OCO5)OC", "берберин"),
    ("colchicine", "smi:CC(=O)N[C@H]1CCC2=CC(=C(C(=C2C3=CC=C(C(=O)C=C13)OC)OC)OC)OC", "колхицин"),
    ("yohimbine", "smi:COC(=O)[C@H]1[C@H](CC[C@@H]2[C@@H]1C[C@H]3C4=C(CCN3C2)C5=CC=CC=C5N4)O", "йохимбин"),
    ("reserpine", "smi:CO[C@H]1[C@@H](C[C@@H]2CN3CCC4=C([C@H]3C[C@@H]2[C@@H]1C(=O)OC)NC5=C4C=CC(=C5)OC)OC(=O)C6=CC(=C(C(=C6)OC)OC)OC", "резерпин"),
    ("paclitaxel;taxol", "smi:CC1=C2[C@H](C(=O)[C@@]3([C@H](C[C@@H]4[C@]([C@H]3[C@@H]([C@@](C2(C)C)(C[C@@H]1OC(=O)[C@@H]([C@H](C5=CC=CC=C5)NC(=O)C6=CC=CC=C6)O)O)OC(=O)C7=CC=CC=C7)(CO4)OC(=O)C)O)C)OC(=O)C", "паклитаксел;таксол"),
    ("artemisinin", "smi:C[C@@H]1CC[C@H]2[C@H](C(=O)O[C@H]3[C@@]24[C@H]1CC[C@](O3)(OO4)C)C", "артемизинин"),
    ("rutin;rutoside", "smi:C[C@H]1[C@@H]([C@H]([C@H]([C@@H](O1)OC[C@@H]2[C@H]([C@@H]([C@H]([C@@H](O2)OC3=C(OC4=CC(=CC(=C4C3=O)O)O)C5=CC(=C(C=C5)O)O)O)O)O)O)O)O", "рутин;рутозид"),
    ("lycopene", "smi:CC(=CCC/C(=C/C=C/C(=C/C=C/C(=C/C=C/C=C(/C=C/C=C(/C=C/C=C(/CCC=C(C)C)\\C)\\C)\\C)/C)/C)/C)C", "ликопин"),
    ("lutein", "smi:CC1=C(C(C[C@@H](C1)O)(C)C)/C=C/C(=C/C=C/C(=C/C=C/C=C(\\C)/C=C/C=C(\\C)/C=C/[C@H]2C(=C[C@@H](CC2(C)C)O)C)/C)/C", "лютеин"),
    ("estrone", "smi:C[C@]12CC[C@H]3[C@H]([C@@H]1CCC2=O)CCC4=C3C=CC(=C4)O", "эстрон"),
    ("cortisone", "smi:C[C@]12CCC(=O)C=C1CC[C@@H]3[C@@H]2C(=O)C[C@]4([C@H]3CC[C@@]4(C(=O)CO)O)C", "кортизон"),
    ("prednisolone", "smi:C[C@]12C[C@@H]([C@H]3[C@H]([C@@H]1CC[C@@]2(C(=O)CO)O)CCC4=CC(=O)C=C[C@]34C)O", "преднизолон"),
    ("dexamethasone", "smi:C[C@@H]1C[C@H]2[C@@H]3CCC4=CC(=O)C=C[C@@]4([C@]3([C@H](C[C@@]2([C@]1(C(=O)CO)O)C)O)F)C", "дексаметазон"),
    ("digoxin", "smi:C[C@@H]1[C@H]([C@H](C[C@@H](O1)O[C@@H]2[C@H](O[C@H](C[C@@H]2O)O[C@@H]3[C@H](O[C@H](C[C@@H]3O)O[C@H]4CC[C@]5([C@@H](C4)CC[C@@H]6[C@@H]5C[C@H]([C@]7([C@@]6(CC[C@@H]7C8=CC(=O)OC8)O)C)O)C)C)C)O)O", "дигоксин"),
    ("carnitine", "smi:C[N+](C)(C)CC(CC(=O)[O-])O", "карнитин"), ("glutathione", "smi:C(CC(=O)N[C@@H](CS)C(=O)NCC(=O)O)[C@@H](C(=O)O)N", "глутатион"),
    ("inositol", "cyclohexane-1,2,3,4,5,6-hexol", "инозит;инозитол"), ("phenacetin", "N-(4-ethoxyphenyl)acetamide", "фенацетин"),
    ("aminopyrine;aminophenazone;amidopyrine", "smi:CC1=C(C(=O)N(N1C)C2=CC=CC=C2)N(C)C", "амидопирин;аминофеназон;пирамидон"),
    ("metamizole;metamizol", "smi:CC1=C(C(=O)N(N1C)C2=CC=CC=C2)N(C)CS(=O)(=O)O", "метамизол"),
    ("metamizole sodium;dipyrone;analgin", "smi:CC1=C(C(=O)N(N1C)C2=CC=CC=C2)N(C)CS(=O)(=O)[O-].[Na+]", "анальгин;метамизол натрия"),
    ("barbital;barbitone", "5,5-diethyl-1,3-diazinane-2,4,6-trione", "барбитал;веронал"),
    ("phenobarbital;phenobarbitone", "5-ethyl-5-phenyl-1,3-diazinane-2,4,6-trione", "фенобарбитал;люминал"), ("phenazepam", "smi:C1C(=O)NC2=C(C=C(C=C2)Br)C(=N1)C3=CC=CC=C3Cl", "феназепам"),
    ("carbamazepine", "5H-dibenzo[b,f]azepine-5-carboxamide", "карбамазепин"), ("phenytoin;diphenylhydantoin", "5,5-diphenylimidazolidine-2,4-dione", "фенитоин;дифенин"),
    ("piracetam", "(2-oxopyrrolidin-1-yl)acetamide", "пирацетам"), ("phenibut", "4-amino-3-phenylbutanoic acid", "фенибут"), ("ketamine", "smi:CNC1(CCCCC1=O)C2=CC=CC=C2Cl", "кетамин"),
    ("tramadol", "rac-(1R,2R)-2-[(dimethylamino)methyl]-1-(3-methoxyphenyl)cyclohexan-1-ol", "трамадол"),
    ("drotaverine", "smi:CCOC1=C(C=C(C=C1)/C=C\\2/C3=CC(=C(C=C3CCN2)OCC)OCC)OCC", "дротаверин"), ("ketorolac", "smi:C1CN2C(=CC=C2C(=O)C3=CC=CC=C3)C1C(=O)O", "кеторолак"),
    ("nimesulide", "smi:CS(=O)(=O)NC1=C(C=C(C=C1)[N+](=O)[O-])OC2=CC=CC=C2", "нимесулид"), ("meloxicam", "smi:CC1=CN=C(S1)NC(=O)C2=C(C3=CC=CC=C3S(=O)(=O)N2C)O", "мелоксикам"),
    ("ampicillin", "smi:CC1([C@@H](N2[C@H](S1)[C@@H](C2=O)NC(=O)[C@@H](C3=CC=CC=C3)N)C(=O)O)C", "ампициллин"),
    ("tetracycline", "smi:C[C@@]1([C@H]2C[C@H]3[C@@H](C(=O)C(=C([C@]3(C(=O)C2=C(C4=C1C=CC=C4O)O)O)O)C(=O)N)N(C)C)O", "тетрациклин"),
    ("sulfadiazine", "4-amino-N-(pyrimidin-2-yl)benzene-1-sulfonamide", "сульфадиазин"), ("fluconazole", "smi:C1=CC(=C(C=C1F)F)C(CN2C=NC=N2)(CN3C=NC=N3)O", "флуконазол"),
    ("chloropyramine", "smi:CN(C)CCN(CC1=CC=C(C=C1)Cl)C2=CC=CC=N2", "супрастин;хлоропирамин"), ("loratadine", "smi:CCOC(=O)N1CCC(=C2C3=C(CCC4=C2N=CC=C4)C=C(C=C3)Cl)CC1", "лоратадин"),
    ("ranitidine", "smi:CN/C(=C\\[N+](=O)[O-])/NCCSCC1=CC=C(O1)CN(C)C", "ранитидин"), ("nifedipine", "smi:CC1=C(C(C(=C(N1)C)C(=O)OC)C2=CC=CC=C2[N+](=O)[O-])C(=O)OC", "нифедипин"),
    ("amlodipine", "smi:CCOC(=O)C1=C(NC(=C(C1C2=CC=CC=C2Cl)C(=O)OC)C)COCCN", "амлодипин"), ("enalapril", "smi:CCOC(=O)[C@H](CCC1=CC=CC=C1)N[C@@H](C)C(=O)N2CCC[C@H]2C(=O)O", "эналаприл"),
    ("lisinopril", "smi:C1C[C@H](N(C1)C(=O)[C@H](CCCCN)N[C@@H](CCC2=CC=CC=C2)C(=O)O)C(=O)O", "лизиноприл"), ("furosemide", "smi:C1=COC(=C1)CNC2=CC(=C(C=C2C(=O)O)S(=O)(=O)N)Cl", "фуросемид"),
    ("atorvastatin", "smi:CC(C)C1=C(C(=C(N1CC[C@H](C[C@H](CC(=O)O)O)O)C2=CC=C(C=C2)F)C3=CC=CC=C3)C(=O)NC4=CC=CC=C4", "аторвастатин"),
    ("simvastatin", "smi:CCC(C)(C)C(=O)O[C@H]1C[C@H](C=C2[C@H]1[C@H]([C@H](C=C2)C)CC[C@@H]3C[C@H](CC(=O)O3)O)C", "симвастатин"),
    ("sildenafil", "smi:CCCC1=NN(C2=C1N=C(NC2=O)C3=C(C=CC(=C3)S(=O)(=O)N4CCN(CC4)C)OCC)C", "силденафил"), ("cyclophosphamide", "smi:C1CNP(=O)(OC1)N(CCCl)CCCl", "циклофосфамид;циклофосфан"),
    ("nitroglycerin;nitroglycerine", "propane-1,2,3-triyl trinitrate", "нитроглицерин"), ("glyphosate", "smi:C(C(=O)O)NCP(=O)(O)O", "глифосат"),
    ("atrazine", "smi:CCNC1=NC(=NC(=N1)Cl)NC(C)C", "атразин"), ("malathion", "smi:CCOC(=O)CC(C(=O)OCC)SP(=S)(OC)OC", "карбофос;малатион"),
    ("atp;adenosine triphosphate;adenosine 5'-triphosphate", "smi:C1=NC(=C2C(=N1)N(C=N2)[C@H]3[C@@H]([C@@H]([C@H](O3)COP(=O)(O)OP(=O)(O)OP(=O)(O)O)O)O)N", "атф;аденозинтрифосфат;аденозинтрифосфорная кислота"),
    // Dyes and indicators.
    ("indigo", "smi:O=C1c2ccccc2N/C1=C1/Nc2ccccc2C1=O", "индиго"), ("isoindigo", "smi:O=C1Nc2ccccc2/C1=C1\\C(=O)Nc2ccccc12", "изоиндиго"), ("bianthrone", "smi:O=C1c2ccccc2C(=C2c3ccccc3C(=O)c3ccccc23)c2ccccc12", "биантрон"), ("indigo carmine", "smi:[Na+].[Na+].O=C1c2cc(ccc2N/C1=C1/Nc2ccc(cc2C1=O)S([O-])(=O)=O)S([O-])(=O)=O", "индигокармин"),
    // Two like rings, or more, joined to each other.
    ("bipyridine;bipyridyl", "2,2'-bipyridine", "бипиридин;бипиридил"), ("bipyrimidine", "2,2'-bipyrimidine", "бипиримидин"), ("bithiophene", "2,2'-bithiophene", "битиофен"),
    ("binaphthyl", "1,1'-binaphthalene", "бинафтил"), ("1,1'-bi-2-naphthol", "[1,1'-binaphthalene]-2,2'-diol", "бинол"), ("binam", "[1,1'-binaphthalene]-2,2'-diamine", ""), ("nicotelline", "3,2':4',3''-terpyridine", "никотеллин"),
    ("bianthronyl;10,10'-bianthronyl;dianthronyl", "smi:O=C1c2ccccc2C(c2ccccc12)C1c2ccccc2C(=O)c2ccccc12", "биантронил"),
    ("indirubin", "smi:O=C1Nc2ccccc2/C1=C1/Nc2ccccc2C1=O", "индирубин"), ("anatabine", "smi:C1C=CCN[C@@H]1C2=CN=CC=C2", "анатабин"), ("anabaseine", "smi:C1CCN=C(C1)C2=CN=CC=C2", "анабазеин"),
    ("diphenic acid", "[1,1'-biphenyl]-2,2'-dicarboxylic acid", "дифеновая кислота"), ("ellagic acid", "smi:C1=C2C3=C(C(=C1O)O)OC(=O)C4=CC(=C(C(=C43)OC2=O)O)O", "эллаговая кислота"),
    ("hexahydroxydiphenic acid", "smi:C1=C(C(=C(C(=C1O)O)O)C2=C(C(=C(C=C2C(=O)O)O)O)O)C(=O)O", "гексагидроксидифеновая кислота"),
    ("magnolol", "smi:C=CCC1=CC(=C(C=C1)O)C2=C(C=CC(=C2)CC=C)O", "магнолол"), ("honokiol", "smi:C=CCC1=CC(=C(C=C1)O)C2=CC(=C(C=C2)O)CC=C", "хонокиол"),
    ("dehydrodieugenol;dieugenol", "smi:COC1=CC(=CC(=C1O)C2=C(C(=CC(=C2)CC=C)OC)O)CC=C", "дегидродиэвгенол;диэвгенол"),
    ("amentoflavone", "smi:C1=CC(=CC=C1C2=CC(=O)C3=C(O2)C(=C(C=C3O)O)C4=C(C=CC(=C4)C5=CC(=O)C6=C(C=C(C=C6O5)O)O)O)O", "аментофлавон"),
    ("cupressuflavone", "smi:C1=CC(=CC=C1C2=CC(=O)C3=C(O2)C(=C(C=C3O)O)C4=C(C=C(C5=C4OC(=CC5=O)C6=CC=C(C=C6)O)O)O)O", "купрессуфлавон"),
    ("agathisflavone", "smi:C1=CC(=CC=C1C2=CC(=O)C3=C(O2)C=C(C(=C3O)C4=C(C=C(C5=C4OC(=CC5=O)C6=CC=C(C=C6)O)O)O)O)O", "агатисфлавон"),
    ("robustaflavone", "smi:C1=CC(=CC=C1C2=CC(=O)C3=C(O2)C=C(C(=C3O)C4=C(C=CC(=C4)C5=CC(=O)C6=C(C=C(C=C6O5)O)O)O)O)O", "робустафлавон"),
    ("hinokiflavone", "smi:C1=CC(=CC=C1C2=CC(=O)C3=C(O2)C=C(C(=C3O)OC4=CC=C(C=C4)C5=CC(=O)C6=C(C=C(C=C6O5)O)O)O)O", "хинокифлавон"),
    ("skyrin", "smi:CC1=CC2=C(C(=C1)O)C(=O)C3=C(C=C(C(=C3C2=O)C4=C5C(=C(C=C4O)O)C(=O)C6=C(C5=O)C=C(C=C6O)C)O)O", "скирин"),
    ("dicoumarol;dicumarol;bishydroxycoumarin", "3,3'-methylenebis(4-hydroxy-2H-1-benzopyran-2-one)", "дикумарол;дикумарин"),
    ("chimonanthine", "smi:CN1CC[C@@]2([C@H]1NC3=CC=CC=C32)[C@@]45CCN([C@@H]4NC6=CC=CC=C56)C", "химонантин"),
    ("folicanthine", "smi:CN1CCC2(C1N(C3=CC=CC=C32)C)C45CCN(C4N(C6=CC=CC=C56)C)C", "фоликантин"),
    ("cuproine;cuproin;biquinoline;biquinolyl", "2,2'-biquinoline", "купроин;бихинолин"), ("bicinchoninic acid", "[2,2'-biquinoline]-4,4'-dicarboxylic acid", "бицинхониновая кислота"),
    ("bathocuproine;bathocuproin", "2,9-dimethyl-4,7-diphenyl-1,10-phenanthroline", "батокупроин"), ("diphenoquinone;4,4'-diphenoquinone", "smi:O=C1C=CC(C=C1)=C1C=CC(=O)C=C1", "дифенохинон"),
    ("ethyl viologen", "smi:CC[N+]1=CC=C(C=C1)C1=CC=[N+](CC)C=C1", "этилвиологен"),
    ("bifonazole", "1-[([1,1'-biphenyl]-4-yl)(phenyl)methyl]-1H-imidazole", "бифоназол"), ("benzyl viologen", "smi:C1=CC=C(C=C1)C[N+]2=CC=C(C=C2)C3=CC=[N+](C=C3)CC4=CC=CC=C4", "бензилвиологен"),
    ("fluorescein", "smi:C1=CC=C2C(=C1)C(=O)OC23C4=C(C=C(C=C4)O)OC5=C3C=CC(=C5)O", "флуоресцеин;флюоресцеин"),
    ("eosin;eosin y", "smi:C1=CC=C(C(=C1)C2=C3C=C(C(=O)C(=C3OC4=C(C(=C(C=C24)Br)[O-])Br)Br)Br)C(=O)[O-].[Na+].[Na+]", "эозин"),
    ("erythrosine;erythrosin b", "smi:[Na+].[Na+].[O-]C(=O)C1=CC=CC=C1C1=C2C=C(I)C(=O)C(I)=C2OC2=C(I)C([O-])=C(I)C=C12", "эритрозин"),
    ("rhodamine b", "smi:CCN(CC)C1=CC2=C(C=C1)C(=C3C=CC(=[N+](CC)CC)C=C3O2)C4=CC=CC=C4C(=O)O.[Cl-]", "родамин б;родамин b;родамин c"),
    ("methyl orange", "smi:CN(C)C1=CC=C(C=C1)N=NC2=CC=C(C=C2)S(=O)(=O)[O-].[Na+]", "метиловый оранжевый;метилоранж"),
    ("methyl red", "2-{[4-(dimethylamino)phenyl]diazenyl}benzoic acid", "метиловый красный"),
    ("methylene blue", "smi:CN(C)C1=CC2=C(C=C1)N=C3C=CC(=[N+](C)C)C=C3S2.[Cl-]", "метиленовый синий;метиленовый голубой;метиленовая синь"),
    ("malachite green", "smi:CN(C)C1=CC=C(C=C1)C(=C2C=CC(=[N+](C)C)C=C2)C3=CC=CC=C3.[Cl-]", "малахитовый зеленый;малахитовая зелень"),
    ("brilliant green", "smi:CCN(CC)C1=CC=C(C=C1)C(=C2C=CC(=[N+](CC)CC)C=C2)C3=CC=CC=C3.OS(=O)(=O)[O-]", "бриллиантовый зеленый"),
    ("crystal violet;gentian violet", "smi:CN(C)C1=CC=C(C=C1)C(=C2C=CC(=[N+](C)C)C=C2)C3=CC=C(C=C3)N(C)C.[Cl-]", "кристаллический фиолетовый;кристаллвиолет;генцианвиолет"),
    ("congo red", "smi:C1=CC=C2C(=C1)C(=CC(=C2N)N=NC3=CC=C(C=C3)C4=CC=C(C=C4)N=NC5=C(C6=CC=CC=C6C(=C5)S(=O)(=O)[O-])N)S(=O)(=O)[O-].[Na+].[Na+]", "конго красный"),
    ("neutral red", "smi:CC1=CC2=NC3=C(C=C(C=C3)N(C)C)N=C2C=C1N.Cl", "нейтральный красный"), ("acridine orange", "smi:CN(C)C1=CC2=C(C=C1)C=C3C=CC(=CC3=N2)N(C)C", "акридиновый оранжевый"),
    ("murexide", "smi:C1(=C(NC(=O)NC1=O)[O-])N=C2C(=O)NC(=O)NC2=O.[NH4+]", "мурексид"),
    ("eriochrome black t", "smi:C1=CC=C2C(=C1)C=CC(=C2O)N=NC3=C4C=CC(=CC4=C(C=C3O)S(=O)(=O)[O-])[N+](=O)[O-].[Na+]", "эриохром черный т"),
    ("thymolphthalein", "smi:CC1=CC(=C(C=C1C2(C3=CC=CC=C3C(=O)O2)C4=CC(=C(C=C4C)O)C(C)C)C(C)C)O", "тимолфталеин"),
    ("phenol red;phenolsulfonphthalein", "smi:C1=CC=C2C(=C1)C(OS2(=O)=O)(C3=CC=C(C=C3)O)C4=CC=C(C=C4)O", "феноловый красный"),
    ("thymol blue", "smi:CC1=CC(=C(C=C1C2(C3=CC=CC=C3S(=O)(=O)O2)C4=CC(=C(C=C4C)O)C(C)C)C(C)C)O", "тимоловый синий"),
    ("bromothymol blue;bromthymol blue", "smi:CC1=C(C=C(C(=C1Br)O)C(C)C)C2(C3=CC=CC=C3S(=O)(=O)O2)C4=C(C(=C(C(=C4)C(C)C)O)Br)C", "бромтимоловый синий"),
    ("bromophenol blue;bromphenol blue", "smi:C1=CC=C2C(=C1)C(OS2(=O)=O)(C3=CC(=C(C(=C3)Br)O)Br)C4=CC(=C(C(=C4)Br)O)Br", "бромфеноловый синий"),
    ("bromocresol green;bromcresol green", "smi:CC1=C(C(=C(C=C1C2(C3=CC=CC=C3S(=O)(=O)O2)C4=CC(=C(C(=C4C)Br)O)Br)Br)O)Br", "бромкрезоловый зеленый"),
    // Letters that stand for solvents and reagents.
    ("dma", "N,N-dimethylacetamide", "дма"), ("dcm", "dichloromethane", ""), ("dce", "1,2-dichloroethane", ""), ("tfe", "2,2,2-trifluoroethan-1-ol", ""),
    ("hfip", "1,1,1,3,3,3-hexafluoropropan-2-ol", ""), ("mek", "butan-2-one", ""), ("mibk", "4-methylpentan-2-one", ""), ("dmpu", "1,3-dimethyl-1,3-diazinan-2-one", ""),
    ("nmm", "4-methylmorpholine", ""), ("nmo", "4-methylmorpholine 4-oxide", ""), ("tmeda", "N,N,N',N'-tetramethylethane-1,2-diamine", ""), ("dabco", "1,4-diazabicyclo[2.2.2]octane", ""),
    ("dbn", "1,5-diazabicyclo[4.3.0]non-5-ene", ""), ("tfaa", "trifluoroacetic anhydride", ""), ("aibn", "azobisisobutyronitrile", ""), ("diad", "diisopropyl azodicarboxylate", ""),
    ("dead", "diethyl azodicarboxylate", ""), ("dibal;dibal-h;dibalh", "smi:CC(C)C[AlH]CC(C)C", ""), ("ddq", "smi:C(#N)C1=C(C(=O)C(=C(C1=O)Cl)Cl)C#N", ""),
    ("mcpba;m-cpba", "3-chlorobenzene-1-carboperoxoic acid", "мцпбк"), ("tbaf", "smi:CCCC[N+](CCCC)(CCCC)CCCC.[F-]", ""), ("tbab", "smi:CCCC[N+](CCCC)(CCCC)CCCC.[Br-]", ""),
    ("tbai", "smi:CCCC[N+](CCCC)(CCCC)CCCC.[I-]", ""), ("hmds", "smi:C[Si](C)(C)N[Si](C)(C)C", ""), ("tmscl", "smi:C[Si](C)(C)Cl", ""), ("tbscl;tbdmscl", "smi:CC(C)(C)[Si](C)(C)Cl", ""),
    ("tipscl", "smi:CC(C)[Si](Cl)(C(C)C)C(C)C", ""), ("tmsotf", "smi:C[Si](C)(C)OS(=O)(=O)C(F)(F)F", ""), ("tbsotf;tbdmsotf", "smi:CC(C)(C)[Si](C)(C)OS(=O)(=O)C(F)(F)F", ""),
    ("tscl", "4-methylbenzene-1-sulfonyl chloride", ""), ("mscl", "methanesulfonyl chloride", ""), ("tsoh;ptsa;p-tsa", "4-methylbenzene-1-sulfonic acid", ""),
    ("msoh", "methanesulfonic acid", ""), ("tfoh", "trifluoromethanesulfonic acid", ""), ("ppts", "smi:Cc1ccc(cc1)S([O-])(=O)=O.c1cc[nH+]cc1", ""),
    ("boc2o", "smi:CC(C)(C)OC(=O)OC(=O)OC(C)(C)C", ""), ("cbzcl;cbz-cl", "benzyl carbonochloridate", ""), ("fmoccl;fmoc-cl", "smi:C1=CC=C2C(=C1)C(C3=CC=CC=C32)COC(=O)Cl", ""),
    ("dic", "smi:CC(C)N=C=NC(C)C", ""), ("edci", "smi:CCN=C=NCCCN(C)C", ""), ("cdi", "smi:O=C(n1ccnc1)n1ccnc1", ""), ("hobt", "1H-1,2,3-benzotriazol-1-ol", ""),
    ("hatu", "smi:CN(C)C(=[N+](C)C)N1C2=C(N=CC=C2)[N+](=N1)[O-].F[P-](F)(F)(F)(F)F", ""), ("hbtu", "smi:CN(C)C(=[N+](C)C)ON1C2=CC=CC=C2N=N1.F[P-](F)(F)(F)(F)F", ""),
    ("dppa", "smi:C1=CC=C(C=C1)OP(=O)(N=[N+]=[N-])OC2=CC=CC=C2", ""), ("bht", "2,6-di-tert-butyl-4-methylphenol", ""), ("tbhp", "smi:CC(C)(C)OO", ""),
    ("dmad", "dimethyl but-2-ynedioate", ""), ("tcne", "ethenetetracarbonitrile", ""), ("tcnq", "2,2'-(cyclohexa-2,5-diene-1,4-diylidene)dipropanedinitrile", ""),
    ("pdc", "smi:[O-][Cr](=O)(=O)O[Cr]([O-])(=O)=O.c1cc[nH+]cc1.c1cc[nH+]cc1", ""), ("tea", "triethylamine", ""),
    ("csa", "(7,7-dimethyl-2-oxobicyclo[2.2.1]heptan-1-yl)methanesulfonic acid", ""), ("tms", "smi:C[Si](C)(C)C", "тмс"), ("lah", "lithium aluminium hydride", ""),
    ("9-bbn", "smi:B1C2CCCC1CCC2", "9-ббн"), ("dppe", "ethane-1,2-diylbis(diphenylphosphane)", ""), ("dppp", "propane-1,3-diylbis(diphenylphosphane)", ""), ("momcl;mom-cl", "smi:COCCl", ""),
    ("semcl;sem-cl", "smi:C[Si](C)(C)CCOCCl", ""), ("pmbcl;pmb-cl", "1-(chloromethyl)-4-methoxybenzene", ""), ("tbdpscl", "smi:CC(C)(C)[Si](Cl)(c1ccccc1)c1ccccc1", ""),
    ("teos", "smi:CCO[Si](OCC)(OCC)OCC", ""), ("tmos", "smi:CO[Si](OC)(OC)OC", ""), ("mma", "methyl 2-methylprop-2-enoate", "мма"),
    // Alkaloids, flavonoids, terpenes and vitamins.
    ("quinidine", "smi:COC1=CC2=C(C=CN=C2C=C1)[C@@H]([C@H]3C[C@@H]4CCN3C[C@@H]4C=C)O", "хинидин"), ("cinchonine", "smi:C=C[C@H]1CN2CC[C@H]1C[C@@H]2[C@H](C3=CC=NC4=CC=CC=C34)O", "цинхонин"),
    ("cinchonidine", "smi:C=C[C@H]1CN2CC[C@H]1C[C@H]2[C@@H](C3=CC=NC4=CC=CC=C34)O", "цинхонидин"),
    ("brucine", "smi:COC1=C(C=C2C(=C1)[C@]34CCN5[C@H]3C[C@@H]6[C@@H]7[C@@H]4N2C(=O)C[C@@H]7OCC=C6C5)OC", "бруцин"),
    ("sparteine", "smi:C1CCN2C[C@@H]3C[C@H]([C@H]2C1)CN4[C@H]3CCCC4", "спартеин"), ("anabasine", "smi:C1CCN[C@@H](C1)C2=CN=CC=C2", "анабазин"),
    ("cytisine", "smi:C1[C@H]2CNC[C@@H]1C3=CC=CC(=O)N3C2", "цитизин"), ("harmine", "smi:CC1=NC=CC2=C1NC3=C2C=CC(=C3)OC", "гармин"),
    ("harmaline", "smi:CC1=NCCC2=C1NC3=C2C=CC(=C3)OC", "гармалин"), ("piperine", "smi:C1CCN(CC1)C(=O)/C=C/C=C/C2=CC3=C(C=C2)OCO3", "пиперин"),
    ("galantamine;galanthamine", "smi:CN1CC[C@@]23C=C[C@@H](C[C@@H]2OC4=C(C=CC(=C34)C1)OC)O", "галантамин"), ("pilocarpine", "smi:CC[C@H]1[C@H](COC1=O)CC2=CN=CN2C", "пилокарпин"),
    ("physostigmine;eserine", "smi:C[C@@]12CCN([C@@H]1N(C3=C2C=C(C=C3)OC(=O)NC)C)C", "физостигмин;эзерин"),
    ("emetine", "smi:CC[C@H]1CN2CCC3=CC(=C(C=C3[C@@H]2C[C@@H]1C[C@@H]4C5=CC(=C(C=C5CCN4)OC)OC)OC)OC", "эметин"),
    ("lobeline", "smi:CN1[C@@H](CCC[C@@H]1CC(=O)C2=CC=CC=C2)C[C@@H](C3=CC=CC=C3)O", "лобелин"),
    ("noscapine;narcotine", "smi:CN1CCC2=CC3=C(C(=C2[C@@H]1[C@@H]4C5=C(C(=C(C=C5)OC)OC)C(=O)O4)OC)OCO3", "носкапин;наркотин"),
    ("thebaine", "smi:CN1CC[C@]23[C@@H]4C(=CC=C2[C@H]1CC5=C3C(=C(C=C5)OC)O4)OC", "тебаин"), ("kaempferol", "smi:C1=CC(=CC=C1C2=C(C(=O)C3=C(C=C(C=C3O2)O)O)O)O", "кемпферол"),
    ("catechin", "smi:C1[C@@H]([C@H](OC2=CC(=CC(=C21)O)O)C3=CC(=C(C=C3)O)O)O", "катехин"), ("epicatechin", "smi:C1[C@H]([C@H](OC2=CC(=CC(=C21)O)O)C3=CC(=C(C=C3)O)O)O", "эпикатехин"),
    ("genistein", "smi:C1=CC(=CC=C1C2=COC3=CC(=CC(=C3C2=O)O)O)O", "генистеин"), ("daidzein", "smi:C1=CC(=CC=C1C2=COC3=C(C2=O)C=CC(=C3)O)O", "дайдзеин"),
    ("naringenin", "smi:C1[C@H](OC2=CC(=CC(=C2C1=O)O)O)C3=CC=C(C=C3)O", "нарингенин"), ("hesperetin", "smi:COC1=C(C=C(C=C1)[C@@H]2CC(=O)C3=C(C=C(C=C3O2)O)O)O", "гесперетин"),
    ("luteolin", "smi:C1=CC(=C(C=C1C2=CC(=O)C3=C(C=C(C=C3O2)O)O)O)O", "лютеолин"), ("apigenin", "smi:C1=CC(=CC=C1C2=CC(=O)C3=C(C=C(C=C3O2)O)O)O", "апигенин"),
    ("psoralen", "smi:C1=CC(=O)OC2=CC3=C(C=CO3)C=C21", "псорален"), ("bergapten", "smi:COC1=C2C=CC(=O)OC2=CC3=C1C=CO3", "бергаптен"),
    ("emodin", "smi:CC1=CC2=C(C(=C1)O)C(=O)C3=C(C2=O)C=C(C=C3O)O", "эмодин"),
    ("gossypol", "smi:CC1=CC2=C(C(=C(C(=C2C(C)C)O)O)C=O)C(=C1C3=C(C4=C(C=C3C)C(=C(C(=C4C=O)O)O)C(C)C)O)O", "госсипол"),
    ("caryophyllene;β-caryophyllene", "smi:C/C/1=C\\CCC(=C)[C@H]2CC([C@@H]2CC1)(C)C", "кариофиллен;β-кариофиллен"),
    ("humulene;α-humulene", "smi:C/C/1=C\\CC(/C=C/C/C(=C/CC1)/C)(C)C", "гумулен"), ("nerolidol", "smi:CC(=CCC/C(=C/CCC(C)(C=C)O)/C)C", "неролидол"),
    ("farnesene;α-farnesene", "smi:CC(=CCC/C(=C/C/C=C(\\C)/C=C)/C)C", "фарнезен;α-фарнезен"), ("fenchol", "1,3,3-trimethylbicyclo[2.2.1]heptan-2-ol", "фенхол;фенхиловый спирт"),
    ("eucalyptol;cineole;1,8-cineole;cineol", "1,3,3-trimethyl-2-oxabicyclo[2.2.2]octane", "эвкалиптол;цинеол;1,8-цинеол"), ("menthofuran", "smi:CC1CCC2=C(C1)OC=C2C", "ментофуран"),
    ("pulegone", "smi:C[C@@H]1CCC(=C(C)C)C(=O)C1", "пулегон"), ("verbenone", "smi:CC1=CC(=O)C2CC1C2(C)C", "вербенон"),
    ("α-phellandrene;phellandrene", "smi:CC1=CCC(C=C1)C(C)C", "α-фелландрен;фелландрен"), ("β-phellandrene", "smi:CC(C)C1CCC(=C)C=C1", "β-фелландрен"),
    ("terpinolene", "smi:CC1=CCC(=C(C)C)CC1", "терпинолен"), ("sabinene", "smi:CC(C)C12CCC(=C)C1C2", "сабинен"), ("3-carene;carene;δ3-carene", "smi:CC1=CCC2C(C1)C2(C)C", "3-карен;карен"),
    ("ocimene;β-ocimene", "smi:CC(=CCC=C(C)C=C)C", "оцимен;β-оцимен"), ("bisabolol;α-bisabolol", "smi:CC1=CC[C@H](CC1)[C@](C)(CCC=C(C)C)O", "бисаболол;α-бисаболол"),
    ("santonin;α-santonin", "smi:C[C@H]1[C@@H]2CC[C@]3(C=CC(=O)C(=C3[C@H]2OC1=O)C)C", "сантонин;α-сантонин"),
    ("betulin", "smi:CC(=C)[C@@H]1CC[C@]2([C@H]1[C@H]3CC[C@@H]4[C@]5(CC[C@@H](C([C@@H]5CC[C@]4([C@@]3(CC2)C)C)(C)C)O)C)CO", "бетулин"),
    ("betulinic acid", "smi:CC(=C)[C@@H]1CC[C@]2([C@H]1[C@H]3CC[C@@H]4[C@]5(CC[C@@H](C([C@@H]5CC[C@]4([C@@]3(CC2)C)C)(C)C)O)C)C(=O)O", "бетулиновая кислота"),
    ("oleanolic acid", "smi:C[C@]12CC[C@@H](C([C@@H]1CC[C@@]3([C@@H]2CC=C4[C@]3(CC[C@@]5([C@H]4CC(CC5)(C)C)C(=O)O)C)C)(C)C)O", "олеаноловая кислота"),
    ("ursolic acid", "smi:C[C@@H]1CC[C@@]2(CC[C@@]3(C(=CC[C@H]4[C@]3(CC[C@@H]5[C@@]4(CC[C@@H](C5(C)C)O)C)C)[C@@H]2[C@H]1C)C)C(=O)O", "урсоловая кислота"),
    ("ergosterol", "smi:C[C@H](/C=C/[C@H](C)C(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3C2=CC=C4[C@@]3(CC[C@@H](C4)O)C)C", "эргостерин;эргостерол"),
    ("cholecalciferol;vitamin d3;colecalciferol", "smi:C[C@H](CCCC(C)C)[C@H]1CC[C@@H]\\2[C@@]1(CCC/C2=C\\C=C/3\\C[C@H](CCC3=C)O)C", "холекальциферол;витамин D3;витамин д3"),
    ("pyridoxal", "smi:CC1=NC=C(C(=C1O)C=O)CO", "пиридоксаль"), ("pantothenic acid", "smi:CC(C)(CO)[C@H](C(=O)NCCC(=O)O)O", "пантотеновая кислота"),
    // Drugs, sweeteners and pesticides.
    ("tetracaine", "smi:CCCCNC1=CC=C(C=C1)C(=O)OCCN(C)C", "тетракаин;дикаин"), ("metoprolol", "smi:CC(C)NCC(COC1=CC=C(C=C1)CCOC)O", "метопролол"),
    ("verapamil", "smi:CC(C)C(CCCN(C)CCC1=CC(=C(C=C1)OC)OC)(C#N)C2=CC(=C(C=C2)OC)OC", "верапамил"),
    ("diltiazem", "smi:CC(=O)O[C@@H]1[C@@H](SC2=CC=CC=C2N(C1=O)CCN(C)C)C3=CC=C(C=C3)OC", "дилтиазем"),
    ("losartan", "smi:CCCCC1=NC(=C(N1CC2=CC=C(C=C2)C3=CC=CC=C3C4=NNN=N4)CO)Cl", "лозартан"),
    ("valsartan", "smi:CCCCC(=O)N(CC1=CC=C(C=C1)C2=CC=CC=C2C3=NNN=N3)[C@@H](C(C)C)C(=O)O", "валсартан"),
    ("chlordiazepoxide", "smi:CNC1=NC2=C(C=C(Cl)C=C2)C(=[N+]([O-])C1)C1=CC=CC=C1", "хлордиазепоксид"), ("amitriptyline", "smi:CN(C)CCC=C1C2=CC=CC=C2CCC3=CC=CC=C31", "амитриптилин"),
    ("imipramine", "smi:CN(C)CCCN1C2=CC=CC=C2CCC3=CC=CC=C31", "имипрамин"), ("isoprenaline;isoproterenol", "smi:CC(C)NCC(C1=CC(=C(C=C1)O)O)O", "изопреналин;изопротеренол"),
    ("allopurinol", "smi:C1=NNC2=C1C(=O)NC=N2", "аллопуринол"), ("chloroquine", "smi:CCN(CC)CCCC(C)NC1=C2C=CC(=CC2=NC=C1)Cl", "хлорохин"),
    ("hydroxychloroquine", "smi:CCN(CCCC(C)NC1=C2C=CC(=CC2=NC=C1)Cl)CCO", "гидроксихлорохин"),
    ("quinacrine;mepacrine", "smi:CCN(CC)CCCC(C)NC1=C2C=C(C=CC2=NC3=C1C=CC(=C3)Cl)OC", "акрихин;мепакрин;хинакрин"),
    ("pyrimethamine", "smi:CCC1=C(C(=NC(=N1)N)N)C2=CC=C(C=C2)Cl", "пириметамин"), ("ofloxacin", "smi:CC1COC2=C3N1C=C(C(=O)C3=CC(=C2N4CCN(CC4)C)F)C(=O)O", "офлоксацин"),
    ("levofloxacin", "smi:C[C@H]1COC2=C3N1C=C(C(=O)C3=CC(=C2N4CCN(CC4)C)F)C(=O)O", "левофлоксацин"), ("norfloxacin", "smi:CCN1C=C(C(=O)C2=CC(=C(C=C21)N3CCNCC3)F)C(=O)O", "норфлоксацин"),
    ("nalidixic acid", "smi:CCN1C=C(C(=O)C2=C1N=C(C=C2)C)C(=O)O", "налидиксовая кислота"),
    ("penicillin v;phenoxymethylpenicillin", "smi:CC1([C@@H](N2[C@H](S1)[C@@H](C2=O)NC(=O)COC3=CC=CC=C3)C(=O)O)C", "пенициллин V;феноксиметилпенициллин"),
    ("cephalexin;cefalexin", "smi:CC1=C(N2[C@@H]([C@@H](C2=O)NC(=O)[C@@H](C3=CC=CC=C3)N)SC1)C(=O)O", "цефалексин"), ("albendazole", "smi:CCCSC1=CC2=C(C=C1)N=C(N2)NC(=O)OC", "альбендазол"),
    ("mebendazole", "smi:COC(=O)NC1=NC2=C(N1)C=C(C=C2)C(=O)C3=CC=CC=C3", "мебендазол"), ("praziquantel", "smi:C1CCC(CC1)C(=O)N2CC3C4=CC=CC=C4CCN3C(=O)C2", "празиквантел"),
    ("favipiravir", "smi:C1=C(N=C(C(=O)N1)C(=O)N)F", "фавипиравир"), ("oseltamivir", "smi:CCC(CC)O[C@@H]1C=C(C[C@@H]([C@H]1NC(=O)C)N)C(=O)OCC", "осельтамивир"),
    ("imatinib", "smi:CC1=C(C=C(C=C1)NC(=O)C2=CC=C(C=C2)CN3CCN(CC3)C)NC4=NC=CC(=N4)C5=CN=CC=C5", "иматиниб"),
    ("methotrexate", "smi:CN(CC1=CN=C2C(=N1)C(=NC(=N2)N)N)C3=CC=C(C=C3)C(=O)N[C@@H](CCC(=O)O)C(=O)O", "метотрексат"),
    ("doxorubicin", "smi:C[C@H]1[C@H]([C@H](C[C@@H](O1)O[C@H]2C[C@@](CC3=C2C(=C4C(=C3O)C(=O)C5=C(C4=O)C(=CC=C5)OC)O)(C(=O)CO)O)N)O", "доксорубицин"),
    ("remdesivir", "smi:CCC(CC)COC(=O)[C@H](C)N[P@](=O)(OC[C@@H]1[C@H]([C@H]([C@](O1)(C#N)C2=CC=C3N2N=CN=C3N)O)O)OC4=CC=CC=C4", "ремдесивир"),
    ("aspartame", "smi:COC(=O)[C@H](CC1=CC=CC=C1)NC(=O)[C@H](CC(=O)O)N", "аспартам"), ("cyclamic acid", "smi:OS(=O)(=O)NC1CCCCC1", "цикламовая кислота"),
    ("sodium cyclamate", "smi:[Na+].[O-]S(=O)(=O)NC1CCCCC1", "цикламат натрия"),
    ("sucralose", "smi:C([C@@H]1[C@@H]([C@@H]([C@H]([C@H](O1)O[C@]2([C@H]([C@@H]([C@H](O2)CCl)O)O)CCl)O)O)Cl)O", "сукралоза"),
    ("parathion", "smi:CCOP(=S)(OCC)OC1=CC=C(C=C1)[N+](=O)[O-]", "паратион;тиофос"), ("dichlorvos", "smi:COP(=O)(OC)OC=C(Cl)Cl", "дихлофос;дихлорвос"),
    ("carbaryl", "smi:CNC(=O)OC1=CC=CC2=CC=CC=C21", "карбарил;севин"), ("2,4-d;2,4-dichlorophenoxyacetic acid", "(2,4-dichlorophenoxy)acetic acid", "2,4-д"),
    ("dicamba", "smi:COC1=C(C=CC(=C1C(=O)O)Cl)Cl", "дикамба"), ("permethrin", "smi:CC1(C(C1C(=O)OCC2=CC(=CC=C2)OC3=CC=CC=C3)C=C(Cl)Cl)C", "перметрин"),
    ("imidacloprid", "smi:C1CN(/C(=N/[N+](=O)[O-])/N1)CC2=CN=C(C=C2)Cl", "имидаклоприд"), ("thiram", "smi:CN(C)C(=S)SSC(=S)N(C)C", "тирам"),
    ("captan", "smi:C1C=CCC2C1C(=O)N(C2=O)SC(Cl)(Cl)Cl", "каптан"),
    // Ligands, buffers and indicators for metals.
    ("taddol", "smi:CC1(O[C@H]([C@@H](O1)C(C2=CC=CC=C2)(C3=CC=CC=C3)O)C(C4=CC=CC=C4)(C5=CC=CC=C5)O)C", "таддол"), ("salen", "smi:C1=CC=C(C(=C1)C=NCCN=CC2=CC=CC=C2O)O", "сален"),
    ("trolox", "smi:CC1=C(C2=C(CCC(O2)(C)C(=O)O)C(=C1O)C)C", "тролокс"), ("egta", "smi:C(COCCOCCN(CC(=O)O)CC(=O)O)N(CC(=O)O)CC(=O)O", "эгта"),
    ("dtpa;pentetic acid", "smi:C(CN(CC(=O)O)CC(=O)O)N(CCN(CC(=O)O)CC(=O)O)CC(=O)O", "дтпа"), ("hedta", "smi:C(CN(CC(=O)O)CC(=O)O)N(CCO)CC(=O)O", ""),
    ("nta;nitrilotriacetic acid", "2,2',2''-nitrilotriacetic acid", "нта;нитрилотриуксусная кислота"), ("dota", "smi:C1CN(CCN(CCN(CCN1CC(=O)O)CC(=O)O)CC(=O)O)CC(=O)O", ""),
    ("tris;tham;tromethamine;trometamol", "2-amino-2-(hydroxymethyl)propane-1,3-diol", "трис;трометамол"), ("hepes", "smi:C1CN(CCN1CCO)CCS(=O)(=O)O", "хепес"),
    ("mes", "smi:C1COCCN1CCS(=O)(=O)O", ""), ("mops", "smi:C1COCCN1CCCS(=O)(=O)O", ""), ("pipes", "smi:C1CN(CCN1CCS(=O)(=O)O)CCS(=O)(=O)O", ""),
    ("tcep", "smi:C(CP(CCC(=O)O)CCC(=O)O)C(=O)O", ""), ("bathophenanthroline", "smi:C1=CC=C(C=C1)C2=C3C=CC4=C(C=CN=C4C3=NC=C2)C5=CC=CC=C5", "батофенантролин"),
    ("neocuproine", "smi:CC1=NC2=C(C=C1)C=CC3=C2N=C(C=C3)C", "неокупроин"), ("cuprizone", "smi:C1CCC(=NNC(=O)C(=O)NN=C2CCCCC2)CC1", "купризон"),
    ("xylenol orange", "smi:CC1=CC(=CC(=C1O)CN(CC(=O)O)CC(=O)O)C2(C3=CC=CC=C3S(=O)(=O)O2)C4=CC(=C(C(=C4)C)O)CN(CC(=O)O)CC(=O)O", "ксиленоловый оранжевый"),
    ("methylthymol blue", "smi:CC1=C(C=C(C(=C1CN(CC(=O)[O-])CC(=O)[O-])O)C(C)C)C2(C3=CC=CC=C3S(=O)(=O)O2)C4=C(C(=C(C(=C4)C(C)C)O)CN(CC(=O)[O-])CC(=O)[O-])C.[Na+].[Na+].[Na+].[Na+]", "метилтимоловый синий"),
    ("pan;1-(2-pyridylazo)-2-naphthol", "smi:C1=CC=C2C(=C1)C=CC(=C2N=NC3=CC=CC=N3)O", "1-(2-пиридилазо)-2-нафтол"),
    ("par;4-(2-pyridylazo)resorcinol", "smi:C1=CC=NC(=C1)N=NC2=C(C=C(C=C2)O)O", "4-(2-пиридилазо)резорцин"),
    ("arsenazo iii", "smi:C1=CC=C(C(=C1)N=NC2=C(C3=C(C(=C(C=C3C=C2S(=O)(=O)O)S(=O)(=O)O)N=NC4=CC=CC=C4[As](=O)(O)O)O)O)[As](=O)(O)O", "арсеназо III"),
    // Salts of drugs, and what is made of them.
    ("enalapril maleate", "smi:CCOC(=O)[C@H](CCC1=CC=CC=C1)N[C@@H](C)C(=O)N2CCC[C@H]2C(=O)O.C(=C\\C(=O)O)\\C(=O)O", ""),
    ("amlodipine besylate;amlodipine besilate", "smi:CCOC(=O)C1=C(NC(=C(C1C2=CC=CC=C2Cl)C(=O)OC)C)COCCN.C1=CC=C(C=C1)S(=O)(=O)O", "амлодипина бесилат;бесилат амлодипина"),
    ("chloroquine phosphate;chloroquine diphosphate", "smi:CCN(CC)CCCC(C)NC1=C2C=CC(=CC2=NC=C1)Cl.OP(=O)(O)O.OP(=O)(O)O", ""),
    ("hydroxychloroquine sulfate", "smi:CCN(CCCC(C)NC1=C2C=CC(=CC2=NC=C1)Cl)CCO.OS(=O)(=O)O", ""),
    ("imatinib mesylate", "smi:CC1=C(C=C(C=C1)NC(=O)C2=CC=C(C=C2)CN3CCN(CC3)C)NC4=NC=CC(=N4)C5=CN=CC=C5.CS(=O)(=O)O", ""),
    ("sildenafil citrate", "smi:CCCC1=NN(C2=C1N=C(NC2=O)C3=C(C=CC(=C3)S(=O)(=O)N4CCN(CC4)C)OCC)C.C(C(=O)O)C(CC(=O)O)(C(=O)O)O", ""),
    ("oseltamivir phosphate", "smi:CCC(CC)O[C@@H]1C=C(C[C@@H]([C@H]1NC(=O)C)N)C(=O)OCC.OP(=O)(O)O", ""),
    ("metoprolol tartrate", "smi:CC(C)NCC(COC1=CC=C(C=C1)CCOC)O.CC(C)NCC(COC1=CC=C(C=C1)CCOC)O.[C@@H]([C@H](C(=O)O)O)(C(=O)O)O", ""),
    ("codeine phosphate", "smi:CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)OC)O[C@H]3[C@H](C=C4)O.OP(=O)(O)O", ""),
    ("salbutamol sulfate", "smi:CC(C)(C)NCC(O)c1ccc(O)c(CO)c1.CC(C)(C)NCC(O)c1ccc(O)c(CO)c1.OS(O)(=O)=O", ""),
    ("chlorpheniramine;chlorphenamine", "smi:CN(C)CCC(C1=CC=C(C=C1)Cl)C2=CC=CC=N2", "хлорфенирамин;хлорфенамин"),
    ("chlorpheniramine maleate;chlorphenamine maleate", "smi:CN(C)CCC(C1=CC=C(C=C1)Cl)C2=CC=CC=N2.C(=C\\C(=O)O)\\C(=O)O", ""),
    ("epinephrine bitartrate;adrenaline bitartrate", "smi:CNC[C@@H](C1=CC(=C(C=C1)O)O)O.[C@@H]([C@H](C(=O)O)O)(C(=O)O)O", "адреналина гидротартрат;гидротартрат адреналина;адреналина битартрат"),
    ("ketorolac tromethamine;ketorolac trometamol", "smi:C1CN2C(=CC=C2C(=O)C3=CC=CC=C3)C1C(=O)O.C(C(CO)(CO)N)O", "кеторолака трометамол;кеторолак трометамол;кеторолака трометамин"),
    ("berberine chloride", "smi:COC1=C(C2=C[N+]3=C(C=C2C=C1)C4=CC5=C(C=C4CC3)OCO5)OC.[Cl-]", "берберина хлорид;хлорид берберина"),
    ("losartan potassium", "smi:CCCCC1=NC(=C(N1CC2=CC=C(C=C2)C3=CC=CC=C3C4=NN=N[N-]4)CO)Cl.[K+]", "лозартан калия;лозартан калий"),
    ("atorvastatin calcium", "smi:CC(C)C1=C(C(=C(N1CC[C@H](C[C@H](CC(=O)[O-])O)O)C2=CC=C(C=C2)F)C3=CC=CC=C3)C(=O)NC4=CC=CC=C4.CC(C)C1=C(C(=C(N1CC[C@H](C[C@H](CC(=O)[O-])O)O)C2=CC=C(C=C2)F)C3=CC=CC=C3)C(=O)NC4=CC=CC=C4.[Ca+2]", "аторвастатин кальция;аторвастатин кальций"),
    ("silver sulfadiazine;sulfadiazine silver", "smi:C1=CN=C(N=C1)[N-]S(=O)(=O)C2=CC=C(C=C2)N.[Ag+]", "сульфадиазин серебра"),
    ("sulfadiazine sodium", "smi:C1=CN=C(N=C1)[N-]S(=O)(=O)C2=CC=C(C=C2)N.[Na+]", "сульфадиазин натрия"),
    ("phenytoin sodium", "smi:C1=CC=C(C=C1)C2(C(=O)[N-]C(=O)N2)C3=CC=CC=C3.[Na+]", "фенитоин натрия"),
    ("phenobarbital sodium;phenobarbitone sodium", "smi:CCC1(C(=O)NC(=NC1=O)[O-])C2=CC=CC=C2.[Na+]", "фенобарбитал натрия"),
    ("barbital sodium;barbitone sodium", "smi:CCC1(C(=O)NC(=NC1=O)[O-])CC.[Na+]", "барбитал натрия;мединал"),
    ("ampicillin sodium", "smi:CC1([C@@H](N2[C@H](S1)[C@@H](C2=O)NC(=O)[C@@H](C3=CC=CC=C3)N)C(=O)[O-])C.[Na+]", "ампициллин натрия;ампициллина натриевая соль;натриевая соль ампициллина"),
    ("penicillin g sodium;benzylpenicillin sodium", "smi:CC1([C@@H](N2[C@H](S1)[C@@H](C2=O)NC(=O)CC3=CC=CC=C3)C(=O)[O-])C.[Na+]", "бензилпенициллин натрия;бензилпенициллина натриевая соль;натриевая соль бензилпенициллина"),
    ("diclofenac sodium", "smi:C1=CC=C(C(=C1)CC(=O)[O-])NC2=C(C=CC=C2Cl)Cl.[Na+]", "диклофенак натрия;диклофенак натрий"),
    ("naproxen sodium", "smi:C[C@@H](C1=CC2=C(C=C1)C=C(C=C2)OC)C(=O)[O-].[Na+]", "напроксен натрия"),
    ("warfarin sodium", "smi:CC(=O)CC(C1=CC=CC=C1)C2=C(C3=CC=CC=C3OC2=O)[O-].[Na+]", "варфарин натрия"), ("valproic acid", "smi:CCCC(CCC)C(=O)O", "вальпроевая кислота"),
    ("sodium valproate;valproate sodium", "smi:CCCC(CCC)C(=O)[O-].[Na+]", "вальпроат натрия;натрия вальпроат"),
    ("calcium pantothenate", "smi:CC(C)(CO)[C@H](C(=O)NCCC(=O)[O-])O.CC(C)(CO)[C@H](C(=O)NCCC(=O)[O-])O.[Ca+2]", "пантотенат кальция;кальция пантотенат"),
    ("disodium cromoglycate;cromolyn sodium;sodium cromoglicate", "smi:C1=CC2=C(C(=C1)OCC(COC3=CC=CC4=C3C(=O)C=C(O4)C(=O)[O-])O)C(=O)C=C(O2)C(=O)[O-].[Na+].[Na+]", "кромогликат натрия;динатрия кромогликат"),
    ("fluorescein sodium;uranine", "smi:C1=CC=C(C(=C1)C2=C3C=CC(=O)C=C3OC4=C2C=CC(=C4)[O-])C(=O)[O-].[Na+].[Na+]", "флуоресцеин натрия;уранин"),
    ("sodium saccharin;saccharin sodium", "smi:C1=CC=C2C(=C1)C(=O)[N-]S2(=O)=O.[Na+]", "сахарин натрия;натриевая соль сахарина"),
    ("levothyroxine;thyroxine;l-thyroxine", "smi:C1=C(C=C(C(=C1I)OC2=CC(=C(C(=C2)I)O)I)I)C[C@@H](C(=O)O)N", "левотироксин;тироксин"),
    ("levothyroxine sodium", "smi:C1=C(C=C(C(=C1I)OC2=CC(=C(C(=C2)I)O)I)I)C[C@@H](C(=O)[O-])N.[Na+]", "левотироксин натрия"),
    ("sodium cholate", "smi:C[C@H](CCC(=O)[O-])[C@H]1CC[C@@H]2[C@@]1([C@H](C[C@H]3[C@H]2[C@@H](C[C@H]4[C@@]3(CC[C@H](C4)O)C)O)O)C.[Na+]", "холат натрия"),
    ("methyl cholate", "smi:C[C@H](CCC(=O)OC)[C@H]1CC[C@@H]2[C@@]1([C@H](C[C@H]3[C@H]2[C@@H](C[C@H]4[C@@]3(CC[C@H](C4)O)C)O)O)C", "метилхолат;метиловый эфир холевой кислоты"),
    ("deoxycholic acid", "smi:C[C@H](CCC(=O)O)[C@H]1CC[C@@H]2[C@@]1([C@H](C[C@H]3[C@H]2CC[C@H]4[C@@]3(CC[C@H](C4)O)C)O)C", "дезоксихолевая кислота"),
    ("camphoric anhydride", "1,8,8-trimethyl-3-oxabicyclo[3.2.1]octane-2,4-dione", "камфорный ангидрид;ангидрид камфорной кислоты"),
    ("sodium nitroprusside;sodium nitroferricyanide", "smi:[Na+].[Na+].N#C[Fe-2](C#N)(C#N)(C#N)(C#N)N=O", "нитропруссид натрия;натрия нитропруссид;нитроферрицианид натрия"),
    // Vitamins and scents.
    ("vitamin b9", "smi:C1=CC(=CC=C1C(=O)N[C@@H](CCC(=O)O)C(=O)O)NCC2=CN=C3C(=N2)C(=O)NC(=N3)N", "витамин B9"), ("vitamin b5", "smi:CC(C)(CO)[C@H](C(=O)NCCC(=O)O)O", "витамин B5"),
    ("vitamin b7;vitamin h", "smi:C1[C@H]2[C@@H]([C@@H](S1)CCCCC(=O)O)NC(=O)N2", "витамин B7;витамин H"), ("vitamin pp", "pyridine-3-carboxylic acid", "витамин PP"),
    ("vitamin d2;ergocalciferol", "smi:C[C@H](/C=C/[C@H](C)C(C)C)[C@H]1CC[C@@H]\\2[C@@]1(CCC/C2=C\\C=C/3\\C[C@H](CCC3=C)O)C", "витамин D2;эргокальциферол"),
    ("vitamin k1;phylloquinone;phytomenadione", "smi:CC1=C(C(=O)C2=CC=CC=C2C1=O)C/C=C(\\C)/CCC[C@H](C)CCC[C@H](C)CCCC(C)C", "витамин K1;филлохинон;фитоменадион"),
    ("vitamin k3", "2-methylnaphthalene-1,4-dione", "витамин K3"), ("β-ionone;ionone", "smi:CC1=C(C(CCC1)(C)C)/C=C/C(=O)C", "β-ионон;ионон"),
    ("α-ionone", "smi:CC1=CCCC(C1/C=C/C(=O)C)(C)C", "α-ионон"), ("civetone", "smi:C1CCC/C=C\\CCCCCCCC(=O)CCC1", "цибетон;циветон"), ("muscone", "smi:C[C@@H]1CCCCCCCCCCCCC(=O)C1", "мускон"),
    ("jasmone;cis-jasmone", "smi:CC/C=C\\CC1=C(CCC1=O)C", "жасмон"), ("heliotropin", "2H-1,3-benzodioxole-5-carbaldehyde", "гелиотропин"),
    ("isoeugenol", "2-methoxy-4-(prop-1-en-1-yl)phenol", "изоэвгенол"), ("estragole;methyl chavicol", "1-methoxy-4-(prop-2-en-1-yl)benzene", "эстрагол"),
    ("tropolone", "2-hydroxycyclohepta-2,4,6-trien-1-one", "трополон"), ("guaiazulene", "smi:CC1=C2C=CC(=C2C=C(C=C1)C(C)C)C", "гвайазулен"),
    ("chamazulene", "smi:CCC1=CC2=C(C=CC2=C(C=C1)C)C", "хамазулен"), ("fulvene;pentafulvene", "5-methylidenecyclopenta-1,3-diene", "фульвен"),
    ("barrelene", "bicyclo[2.2.2]octa-2,5,7-triene", "баррелен"), ("prismane", "smi:C12C3C1C4C2C34", "призман"),
    ("dodecahedrane", "smi:C12C3C4C5C1C6C7C2C8C3C9C4C1C5C6C2C7C8C9C12", "додекаэдран"),
    // Reagents and salts named after people.
    ("proton sponge", "N1,N1,N8,N8-tetramethylnaphthalene-1,8-diamine", "протонная губка"),
    ("hantzsch ester;hantzsch's ester", "diethyl 2,6-dimethyl-1,4-dihydropyridine-3,5-dicarboxylate", "эфир ганча"),
    ("wilkinson's catalyst;wilkinson catalyst", "chloridotris(triphenylphosphane)rhodium(I)", "катализатор уилкинсона"),
    ("burgess reagent", "smi:CC[N+](CC)(CC)S(=O)(=O)/N=C(\\[O-])/OC", "реагент берджесса;реактив берджесса"),
    ("selectfluor", "smi:[B-](F)(F)(F)F.[B-](F)(F)(F)F.C1C[N+]2(CC[N+]1(CC2)CCl)F", "селектфтор"),
    ("koser's reagent;koser reagent", "smi:OI(OS(=O)(=O)c1ccc(C)cc1)c1ccccc1", "реагент козера;реактив козера"),
    ("mosher's acid;mosher acid", "3,3,3-trifluoro-2-methoxy-2-phenylpropanoic acid", "кислота мошера"),
    ("danishefsky's diene;danishefsky diene", "smi:CO/C=C/C(=C)O[Si](C)(C)C", "диен данишефского"), ("eschenmoser's salt;eschenmoser salt", "smi:C[N+](C)=C.[I-]", "соль эшенмозера"),
    ("ellman's reagent;ellman reagent;dtnb", "smi:C1=CC(=C(C=C1SSC2=CC(=C(C=C2)[N+](=O)[O-])C(=O)O)C(=O)O)[N+](=O)[O-]", "реактив эллмана;реагент эллмана"),
    ("sanger's reagent;sanger reagent;fdnb", "1-fluoro-2,4-dinitrobenzene", "реактив сэнгера;реактив сенгера;реагент сэнгера"),
    ("traut's reagent;2-iminothiolane", "smi:C1CC(=N)SC1", "реагент траута"),
    ("girard's reagent t;girard reagent t;girard t", "smi:C[N+](C)(C)CC(=O)NN.[Cl-]", "реактив жирара т;реагент жирара т"),
    ("girard's reagent p;girard reagent p;girard p", "smi:C1=CC=[N+](C=C1)CC(=O)NN.[Cl-]", "реактив жирара п;реагент жирара п"),
    ("fremy's salt;potassium nitrosodisulfonate", "smi:N([O])(S(=O)(=O)[O-])S(=O)(=O)[O-].[K+].[K+]", "соль фреми"),
    ("mohr's salt", "smi:[NH4+].[NH4+].[Fe+2].[O-]S([O-])(=O)=O.[O-]S([O-])(=O)=O.O.O.O.O.O.O", "соль мора"),
    ("rochelle salt;seignette salt", "smi:[Na+].[K+].OC(C(O)C([O-])=O)C([O-])=O.O.O.O.O", ""), ("caro's acid", "smi:OOS(O)(=O)=O", ""),
    ("marshall's acid", "smi:OS(=O)(=O)OOS(O)(=O)=O", "кислота маршалла"), ("acridone;9-acridone;9(10h)-acridone", "acridin-9(10h)-one", "акридон"),
    ("10-methylacridone;n-methylacridone", "10-methylacridin-9(10h)-one", "10-метилакридон;n-метилакридон"), ("thiohydantoin", "2-thiohydantoin", "тиогидантоин;2-тиогидантоин"),
    ("4,4'-diphenylmethane diisocyanate;methylene diphenyl diisocyanate;diphenylmethane 4,4'-diisocyanate;4,4'-methylenebis(phenyl isocyanate);4,4'-methylenediphenyl diisocyanate", "1,1'-methylenebis(4-isocyanatobenzene)", "4,4'-дифенилметандиизоцианат;дифенилметан-4,4'-диизоцианат"),
    ("disodium ethylenediaminetetraacetate;disodium edta;ethylenediaminetetraacetic acid disodium salt", "smi:[Na+].[Na+].OC(=O)CN(CCN(CC(O)=O)CC([O-])=O)CC([O-])=O", ""),
    ("disodium edetate;trilon b;disodium edta dihydrate;disodium ethylenediaminetetraacetate dihydrate", "smi:[Na+].[Na+].OC(=O)CN(CCN(CC(O)=O)CC([O-])=O)CC([O-])=O.O.O", ""),
    ("thenoyltrifluoroacetone;2-thenoyltrifluoroacetone", "4,4,4-trifluoro-1-(thiophen-2-yl)butane-1,3-dione", "теноилтрифторацетон"),
    ("edaravone;3-methyl-1-phenyl-5-pyrazolone;1-phenyl-3-methyl-5-pyrazolone;3-methyl-1-phenyl-2-pyrazolin-5-one", "5-methyl-2-phenyl-2,4-dihydro-3h-pyrazol-3-one", "эдаравон;1-фенил-3-метил-5-пиразолон;3-метил-1-фенил-5-пиразолон;1-фенил-3-метилпиразолон-5"),
    ("hexachloroplatinic acid;hexachloroplatinic(iv) acid;chloroplatinic acid", "smi:[H+].[H+].Cl[Pt-2](Cl)(Cl)(Cl)(Cl)Cl", "гексахлороплатиновая кислота;гексахлорплатиновая кислота;гексахлороплатиновая(iv) кислота;платинохлористоводородная кислота"),
    ("tetrachloroauric acid;tetrachloroauric(iii) acid;chloroauric acid;hydrogen tetrachloroaurate(iii)", "smi:[H+].Cl[Au-](Cl)(Cl)Cl", "тетрахлорозолотая кислота;тетрахлорозолотая(iii) кислота;золотохлористоводородная кислота"),
    ("nitrogen(iv) oxide", "nitrogen dioxide", "оксид азота(iv)"), ("nitrogen(ii) oxide", "nitric oxide", ""),
    ("nitrogen(i) oxide;dinitrogen monoxide;dinitrogen oxide", "nitrous oxide", ""), ("carbon(ii) oxide", "carbon monoxide", "оксид углерода(ii)"),
    ("aluminium carbide;aluminum carbide", "smi:[Al+3].[Al+3].[Al+3].[Al+3].[C-4].[C-4].[C-4]", "карбид алюминия"), ("magnesium silicide", "smi:[Mg+2].[Mg+2].[Si-4]", "силицид магния"),
    ("iron disulfide;iron(ii) disulfide;pyrite;iron pyrite", "smi:[Fe+2].[S-][S-]", "дисульфид железа;дисульфид железа(ii);пирит"),
    ("potassium ferrate;potassium ferrate(vi)", "smi:[K+].[K+].[O-][Fe](=O)(=O)[O-]", "феррат калия;феррат(vi) калия"),
    ("barium ferrate;barium ferrate(vi)", "smi:[Ba+2].[O-][Fe](=O)(=O)[O-]", "феррат бария;феррат(vi) бария"), ("metaphosphoric acid", "smi:OP(=O)=O", "метафосфорная кислота"),
    ("white phosphorus;yellow phosphorus;tetraphosphorus", "smi:P12P3P1P23", "белый фосфор;желтый фосфор"),
    ("cyclooctasulfur;octasulfur;rhombic sulfur", "smi:S1SSSSSSS1", "ромбическая сера;циклооктасера"),
    ("xenon difluoride;xenon(ii) fluoride", "smi:F[Xe]F", "дифторид ксенона;фторид ксенона(ii)"),
    ("xenon tetrafluoride;xenon(iv) fluoride", "smi:F[Xe](F)(F)F", "тетрафторид ксенона;фторид ксенона(iv)"),
    ("xenon hexafluoride;xenon(vi) fluoride", "smi:F[Xe](F)(F)(F)(F)F", "гексафторид ксенона;фторид ксенона(vi)"),
    ("xenon trioxide;xenon(vi) oxide", "smi:O=[Xe](=O)=O", "триоксид ксенона;оксид ксенона(vi)"),
    ("potassium superoxide", "smi:[K+].[O-][O]", "супероксид калия;надпероксид калия;надперекись калия"), ("sodium superoxide", "smi:[Na+].[O-][O]", "супероксид натрия;надпероксид натрия"),
    ("potassium ozonide", "smi:[K+].[O-]O[O]", "озонид калия"), ("lithium imide", "smi:[Li+].[Li+].[NH-2]", "имид лития"),
    ("iron(ii,iii) oxide;magnetite;triiron tetraoxide;triiron tetroxide", "smi:[Fe+2].[Fe+3].[Fe+3].[O-2].[O-2].[O-2].[O-2]", "оксид железа(ii,iii);магнетит;железная окалина;магнитный железняк;закись-окись железа"),
    ("lead(ii,iv) oxide;red lead;minium", "smi:[Pb+2].[Pb+2].[Pb+4].[O-2].[O-2].[O-2].[O-2]", "оксид свинца(ii,iv);свинцовый сурик"),
    ("cobalt(ii,iii) oxide;tricobalt tetraoxide", "smi:[Co+2].[Co+3].[Co+3].[O-2].[O-2].[O-2].[O-2]", "оксид кобальта(ii,iii);закись-окись кобальта"),
    ("chromyl chloride", "smi:Cl[Cr](Cl)(=O)=O", "хлористый хромил;хлорид хромила;хромилхлорид"), ("nitryl chloride", "smi:[O-][N+](=O)Cl", "хлорид нитрила;нитрилхлорид"),
    ("anthraquinone-2-sulfonic acid;2-anthraquinonesulfonic acid", "9,10-dioxo-9,10-dihydroanthracene-2-sulfonic acid", "антрахинон-2-сульфокислота;антрахинон-2-сульфоновая кислота"),
    ("sodium anthraquinone-2-sulfonate;sodium 2-anthraquinonesulfonate", "sodium 9,10-dioxo-9,10-dihydroanthracene-2-sulfonate", "антрахинон-2-сульфонат натрия"),
    ("sulfur dichloride", "smi:ClSCl", "дихлорид серы;двухлористая сера"),
    ("disulfur dichloride;sulfur monochloride", "smi:ClSSCl", "дихлорид дисеры;монохлорид серы;однохлористая сера;полухлористая сера"),
    ("orcinol;orcin", "5-methylbenzene-1,3-diol", "орсин;орцин"), ("potash alum;potassium alum;alum", "potassium aluminium sulfate dodecahydrate", "алюмокалиевые квасцы;квасцы"),
    ("chrome alum;potassium chrome alum;chromium potassium sulfate dodecahydrate;potassium chromium(iii) sulfate dodecahydrate", "smi:[K+].[Cr+3].[O-]S([O-])(=O)=O.[O-]S([O-])(=O)=O.O.O.O.O.O.O.O.O.O.O.O.O", "хромокалиевые квасцы;хромовые квасцы"),
    ("ammonium alum;ammonium aluminium sulfate dodecahydrate;ammonium aluminum sulfate dodecahydrate", "smi:[NH4+].[Al+3].[O-]S([O-])(=O)=O.[O-]S([O-])(=O)=O.O.O.O.O.O.O.O.O.O.O.O.O", "алюмоаммонийные квасцы;аммонийные квасцы"),
    ("ferric ammonium sulfate dodecahydrate;iron alum;ammonium iron(iii) sulfate dodecahydrate", "smi:[NH4+].[Fe+3].[O-]S([O-])(=O)=O.[O-]S([O-])(=O)=O.O.O.O.O.O.O.O.O.O.O.O.O", "железоаммонийные квасцы;железоаммониевые квасцы"),
    ("1,1'-bis(diphenylphosphino)ferrocene;1,1'-bis(diphenylphosphanyl)ferrocene;dppf", "smi:[Fe+2].[C-]1(P(C2=CC=CC=C2)C2=CC=CC=C2)C=CC=C1.[C-]1(P(C2=CC=CC=C2)C2=CC=CC=C2)C=CC=C1", "1,1'-бис(дифенилфосфино)ферроцен;1,1'-бис(дифенилфосфанил)ферроцен"),
    ("cholesteryl acetate;cholesterol acetate", "smi:C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)OC(=O)C)C)C", "холестерилацетат;ацетат холестерина"),
    ("cholesteryl benzoate;cholesterol benzoate", "smi:C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)OC(=O)C5=CC=CC=C5)C)C", "холестерилбензоат;бензоат холестерина"),
    ("testosterone propionate", "smi:CCC(=O)O[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CCC4=CC(=O)CC[C@]34C)C", "тестостерона пропионат;пропионат тестостерона;тестостеронпропионат"),
    ("estradiol benzoate", "smi:C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC4=C3C=CC(=C4)OC(=O)C5=CC=CC=C5", "эстрадиола бензоат;бензоат эстрадиола"),
    ("estradiol valerate", "smi:CCCCC(=O)O[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CCC4=C3C=CC(=C4)O)C", "эстрадиола валерат;валерат эстрадиола"),
    ("hydrocortisone acetate", "smi:CC(=O)OCC(=O)[C@]1(CC[C@@H]2[C@@]1(C[C@@H]([C@H]3[C@H]2CCC4=CC(=O)CC[C@]34C)O)C)O", "гидрокортизона ацетат;ацетат гидрокортизона"),
    ("prednisolone acetate", "smi:CC(=O)OCC(=O)[C@]1(CC[C@@H]2[C@@]1(C[C@@H]([C@H]3[C@H]2CCC4=CC(=O)C=C[C@]34C)O)C)O", "преднизолона ацетат;ацетат преднизолона"),
    ("dexamethasone acetate", "smi:C[C@@H]1C[C@H]2[C@@H]3CCC4=CC(=O)C=C[C@@]4([C@]3([C@H](C[C@@]2([C@]1(C(=O)COC(=O)C)O)C)O)F)C", "дексаметазона ацетат;ацетат дексаметазона"),
    ("cortisone acetate", "smi:CC(=O)OCC(=O)[C@]1(CC[C@@H]2[C@@]1(CC(=O)[C@H]3[C@H]2CCC4=CC(=O)CC[C@]34C)C)O", "кортизона ацетат;ацетат кортизона"),
    ("calcium sulfate hemihydrate;plaster of paris", "smi:[Ca+2].[Ca+2].[O-]S([O-])(=O)=O.[O-]S([O-])(=O)=O.O", "полугидрат сульфата кальция;гемигидрат сульфата кальция;сульфат кальция полуводный;сульфат кальция полугидрат;алебастр;жженый гипс"),
    ("thiamine hydrochloride;thiamin hydrochloride;vitamin b1 hydrochloride", "smi:CC1=C(SC=[N+]1CC2=CN=C(N=C2N)C)CCO.Cl.[Cl-]", "тиамина гидрохлорид;гидрохлорид тиамина;тиамин гидрохлорид"),
];

type Table = HashMap<&'static str, &'static str>;

/// The compound that a usual English name in small letters stands for.
pub(crate) fn compound(name: &str) -> Option<&'static str> {
    static TABLE: OnceLock<Table> = OnceLock::new();
    TABLE.get_or_init(|| NAMES.iter().flat_map(|(en, compound, _)| en.split(';').map(move |n| (n, *compound))).collect()).get(name).copied()
}

/// Names of natural compounds and drugs that stand for one configuration. Formula's own list
/// (`compounds.rs`, `names.rs`) has them without it, because it also recognises drawings.
const CONFIGURED: &[(&str, &str)] = &[
    ("nicotine", "smi:CN1CCC[C@H]1C2=CN=CC=C2"), ("cholesterol", "smi:C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C"),
    ("adrenaline;epinephrine", "smi:CNC[C@@H](C1=CC(=C(C=C1)O)O)O"), ("noradrenaline;norepinephrine", "smi:C1=CC(=C(C=C1[C@H](CN)O)O)O"),
    ("tropine", "(1R,3r,5S)-8-methyl-8-azabicyclo[3.2.1]octan-3-ol"), ("atropine", "(1R,3r,5S)-8-methyl-8-azabicyclo[3.2.1]octan-3-yl 3-hydroxy-2-phenylpropanoate"),
    ("hyoscyamine", "(1R,3r,5S)-8-methyl-8-azabicyclo[3.2.1]octan-3-yl (2S)-3-hydroxy-2-phenylpropanoate"),
    ("scopolamine;hyoscine", "smi:CN1[C@@H]2CC(C[C@H]1[C@H]3[C@@H]2O3)OC(=O)[C@H](CO)C4=CC=CC=C4"), ("cocaine", "smi:CN1[C@H]2CC[C@@H]1[C@H]([C@H](C2)OC(=O)C3=CC=CC=C3)C(=O)OC"),
    ("morphine", "smi:CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O"), ("codeine", "smi:CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)OC)O[C@H]3[C@H](C=C4)O"),
    ("quinine", "smi:COC1=CC2=C(C=CN=C2C=C1)[C@H]([C@@H]3C[C@@H]4CCN3C[C@@H]4C=C)O"), ("ephedrine", "smi:C[C@@H]([C@@H](C1=CC=CC=C1)O)NC"),
    ("pseudoephedrine", "smi:C[C@@H]([C@H](C1=CC=CC=C1)O)NC"), ("tetrahydrocannabinol;thc", "smi:CCCCCC1=CC(=C2[C@@H]3C=C(CC[C@H]3C(OC2=C1)(C)C)C)O"),
    ("cannabidiol;cbd", "smi:CCCCCC1=CC(=C(C(=C1)O)[C@@H]2C=C(CC[C@H]2C(=C)C)C)O"), ("testosterone", "smi:C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC4=CC(=O)CC[C@]34C"),
    ("progesterone", "smi:CC(=O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CCC4=CC(=O)CC[C@]34C)C"), ("estradiol", "smi:C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC4=C3C=CC(=C4)O"),
    ("cortisol;hydrocortisone", "smi:C[C@]12CCC(=O)C=C1CC[C@@H]3[C@@H]2[C@H](C[C@]4([C@H]3CC[C@@]4(C(=O)CO)O)C)O"), ("ascorbic acid;vitamin c", "smi:C([C@@H]([C@@H]1C(=C(C(=O)O1)O)O)O)O"),
    ("riboflavin;vitamin b2", "smi:CC1=CC2=C(C=C1C)N(C3=NC(=O)NC(=O)C3=N2)C[C@@H]([C@@H]([C@@H](CO)O)O)O"), ("biotin", "smi:C1[C@H]2[C@@H]([C@@H](S1)CCCCC(=O)O)NC(=O)N2"),
    ("alpha-tocopherol;α-tocopherol;vitamin e", "smi:CC1=C(C2=C(CC[C@@](O2)(C)CCC[C@H](C)CCC[C@H](C)CCCC(C)C)C(=C1O)C)C"), ("naproxen", "smi:C[C@@H](C1=CC2=C(C=C1)C=C(C=C2)OC)C(=O)O"),
    ("captopril", "smi:C[C@H](CS)C(=O)N1CCC[C@H]1C(=O)O"), ("chloramphenicol", "smi:C1=CC(=CC=C1[C@H]([C@@H](CO)NC(=O)C(Cl)Cl)O)[N+](=O)[O-]"),
    ("penicillin g;benzylpenicillin", "smi:CC1([C@@H](N2[C@H](S1)[C@@H](C2=O)NC(=O)CC3=CC=CC=C3)C(=O)O)C"),
    ("amoxicillin", "smi:CC1([C@@H](N2[C@H](S1)[C@@H](C2=O)NC(=O)[C@@H](C3=CC=C(C=C3)O)N)C(=O)O)C"), ("dithiothreitol;dtt", "rac-(2R,3R)-1,4-bis(sulfanyl)butane-2,3-diol"),
];

/// The compound with its configuration for a name of `CONFIGURED`.
pub(crate) fn configured(name: &str) -> Option<&'static str> {
    CONFIGURED.iter().find(|x| x.0.split(';').any(|n| n == name)).map(|x| x.1)
}

/// The English name for a usual Russian one.
pub(crate) fn from_russian(name: &str) -> Option<&'static str> {
    static TABLE: OnceLock<HashMap<String, &'static str>> = OnceLock::new();
    let english = |en: &'static str| en.split(';').next().unwrap_or(en);
    TABLE.get_or_init(|| NAMES.iter().flat_map(|(en, _, ru)| ru.split(';').filter(|r| !r.is_empty()).map(move |r| (alike(r), english(en)))).collect()).get(&alike(name)).copied()
}

/// A Russian name in small letters, with Russian letters for the Latin ones of the same shape:
/// a letter on its own ("эриохром черный Т") may have been taken for the sign of an element.
fn alike(name: &str) -> String {
    let same = |c: char| "aceopxytkmhb".chars().position(|l| l == c).and_then(|k| "асеорхуткмнв".chars().nth(k));
    name.to_lowercase().chars().map(|c| if c == '′' { '\'' } else { same(c).unwrap_or(c) }).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{formats, names};

    /// Every name of the table, English and Russian, is read as its compound.
    #[test]
    fn every_usual_name_is_read() {
        let check = |part: usize| {
            for (en, compound, ru) in NAMES.iter().skip(part).step_by(8) {
                let want = match compound.strip_prefix("smi:") {
                    Some(s) => formats::parse_smiles(s).unwrap_or_else(|_| panic!("{en}: {s}")),
                    None => names::typed_name(compound).unwrap_or_else(|_| panic!("{en}: {compound} is not read")),
                };
                for name in en.split(';').chain(ru.split(';')).filter(|n| !n.is_empty()) {
                    let d = names::typed_name(name).unwrap_or_else(|_| panic!("{name} is not read"));
                    assert!(names::same_structure(&formats::expand_labels(&d), &formats::expand_labels(&want)), "{name}: {}", formats::write_smiles(&d));
                }
            }
        };
        std::thread::scope(|s| {
            for part in 0..8 {
                std::thread::Builder::new().stack_size(64 << 20).spawn_scoped(s, move || check(part)).unwrap();
            }
        });
    }

    #[test]
    fn a_usual_name_stands_for_one_compound() {
        let mut all: Vec<&str> = NAMES.iter().flat_map(|(en, _, ru)| en.split(';').chain(ru.split(';'))).filter(|n| !n.is_empty()).collect();
        all.sort();
        for two in all.windows(2) {
            assert_ne!(two[0], two[1]);
        }
    }

    /// "cholesterol" is read with its configuration, and so are the salts and hydrates of such
    /// a compound; "alanine", which has no letter, without one.
    #[test]
    fn natural_compounds_have_their_configuration() {
        for (name, centres) in [("cholesterol", 8), ("testosterone", 6), ("(−)-nicotine", 0), ("nicotine", 1), ("quinine hydrochloride", 4), ("codeine sulfate", 10), ("тестостерон", 6), ("D-glucose monohydrate", 4), ("alanine", 0)] {
            let Ok(d) = names::typed_name(name) else {
                assert_eq!(centres, 0, "{name} is not read");
                continue;
            };
            let smiles = formats::write_smiles_stereo(&d);
            assert_eq!(smiles.replace("@@", "@").matches('@').count(), centres, "{name}: {smiles}");
        }
        for (names, compound) in CONFIGURED {
            for name in names.split(';') {
                assert!(names::typed_name(name).is_ok(), "{name}: {compound}");
            }
        }
    }
}
