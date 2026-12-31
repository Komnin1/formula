//! Russian names as chemists write and say them, beside the systematic ones: "метиловый спирт",
//! "хлористый бензил", "хлорангидрид бензойной кислоты", "натриевая соль уксусной кислоты",
//! "оксим ацетона", "диметиловый эфир этиленгликоля". They are read, never written, and only
//! where the rules for systematic names (`ru::readings`) lead to no compound.

use super::{back, ru};
use std::collections::HashMap;
use std::sync::OnceLock;

/// Whole names that no rule below gives, each with a name that the English reader knows. In
/// small letters, with "е" for "ё" and "иод" for "йод".
const WHOLE: &[(&str, &str)] = &[
    // Alcohols and phenols.
    ("коричный спирт", "cinnamyl alcohol"), ("анисовый спирт", "(4-methoxyphenyl)methanol"), ("пропиленгликоль", "propane-1,2-diol"), ("триметиленгликоль", "propane-1,3-diol"),
    ("тетраметиленгликоль", "butane-1,4-diol"), ("неопентилгликоль", "2,2-dimethylpropane-1,3-diol"), ("пинакон", "2,3-dimethylbutane-2,3-diol"), ("пинаколин", "3,3-dimethylbutan-2-one"),
    ("пентаэритрит", "2,2-bis(hydroxymethyl)propane-1,3-diol"), ("α-нафтол", "naphthalen-1-ol"), ("β-нафтол", "naphthalen-2-ol"), ("эвгенол", "2-methoxy-4-(prop-2-en-1-yl)phenol"),
    ("гваякол", "2-methoxyphenol"), ("карвакрол", "2-methyl-5-(propan-2-yl)phenol"), ("ионол", "2,6-di-tert-butyl-4-methylphenol"), ("тетралол", "1,2,3,4-tetrahydronaphthalen-1-ol"),
    ("глицидол", "oxiran-2-ylmethanol"), ("метилцеллозольв", "2-methoxyethan-1-ol"), ("этилцеллозольв", "2-ethoxyethan-1-ol"), ("бутилцеллозольв", "2-butoxyethan-1-ol"), ("целлозольв", "2-ethoxyethan-1-ol"),
    ("метилкарбитол", "2-(2-methoxyethoxy)ethan-1-ol"), ("этилкарбитол", "2-(2-ethoxyethoxy)ethan-1-ol"), ("8-оксихинолин", "quinolin-8-ol"), ("8-гидроксихинолин", "quinolin-8-ol"),
    // Amines and other bases.
    ("α-нафтиламин", "naphthalen-1-amine"), ("β-нафтиламин", "naphthalen-2-amine"), ("α-пиколин", "2-methylpyridine"), ("β-пиколин", "3-methylpyridine"), ("γ-пиколин", "4-methylpyridine"),
    ("диметиланилин", "N,N-dimethylaniline"), ("диэтиланилин", "N,N-diethylaniline"), ("основание хюнига", "N-ethyl-N-(propan-2-yl)propan-2-amine"), ("тмэда", "N,N,N′,N′-tetramethylethane-1,2-diamine"),
    ("дмап", "N,N-dimethylpyridin-4-amine"), ("дабко", "1,4-diazabicyclo[2.2.2]octane"), ("дабцо", "1,4-diazabicyclo[2.2.2]octane"), ("уротропин", "1,3,5,7-tetraazaadamantane"),
    ("гексаметилендиамин", "hexane-1,6-diamine"), ("тетраметилендиамин", "butane-1,4-diamine"), ("пентаметилендиамин", "pentane-1,5-diamine"), ("триметилендиамин", "propane-1,3-diamine"),
    ("гексаметилдисилазан", "1,1,1-trimethyl-N-(trimethylsilyl)silanamine"), ("бензидин", "[1,1′-biphenyl]-4,4′-diamine"), ("дифенил", "biphenyl"), ("нитрозодиметиламин", "N-nitrosodimethylamine"),
    // Aldehydes and ketones.
    ("муравьиный альдегид", "formaldehyde"), ("уксусный альдегид", "acetaldehyde"), ("пропионовый альдегид", "propanal"), ("масляный альдегид", "butanal"), ("изомасляный альдегид", "2-methylpropanal"),
    ("валериановый альдегид", "pentanal"), ("изовалериановый альдегид", "3-methylbutanal"), ("капроновый альдегид", "hexanal"), ("энантовый альдегид", "heptanal"), ("каприловый альдегид", "octanal"),
    ("пеларгоновый альдегид", "nonanal"), ("каприновый альдегид", "decanal"), ("лауриновый альдегид", "dodecanal"), ("бензойный альдегид", "benzaldehyde"), ("салициловый альдегид", "2-hydroxybenzaldehyde"),
    ("анисовый альдегид", "4-methoxybenzaldehyde"), ("вератровый альдегид", "3,4-dimethoxybenzaldehyde"), ("протокатеховый альдегид", "3,4-dihydroxybenzaldehyde"), ("пиперональ", "2H-1,3-benzodioxole-5-carbaldehyde"),
    ("кротоновый альдегид", "but-2-enal"), ("акриловый альдегид", "prop-2-enal"), ("метакриловый альдегид", "2-methylprop-2-enal"), ("фенилуксусный альдегид", "phenylacetaldehyde"),
    ("малоновый альдегид", "propanedial"), ("малоновый диальдегид", "propanedial"), ("янтарный альдегид", "butanedial"), ("глутаровый альдегид", "pentanedial"), ("фталевый альдегид", "benzene-1,2-dicarbaldehyde"),
    ("о-фталевый альдегид", "benzene-1,2-dicarbaldehyde"), ("изофталевый альдегид", "benzene-1,3-dicarbaldehyde"), ("терефталевый альдегид", "benzene-1,4-dicarbaldehyde"), ("никотиновый альдегид", "pyridine-3-carbaldehyde"),
    ("фурфурол", "furan-2-carbaldehyde"), ("акролеин", "prop-2-enal"), ("метакролеин", "2-methylprop-2-enal"), ("глиоксаль", "ethanedial"), ("хлораль", "trichloroacetaldehyde"),
    ("хлоральгидрат", "2,2,2-trichloroethane-1,1-diol"), ("параформ", "paraformaldehyde"), ("паральдегид", "2,4,6-trimethyl-1,3,5-trioxane"), ("пропиофенон", "1-phenylpropan-1-one"),
    ("бензальацетон", "4-phenylbut-3-en-2-one"), ("бензилиденацетон", "4-phenylbut-3-en-2-one"), ("дибензальацетон", "1,5-diphenylpenta-1,4-dien-3-one"), ("дибензилиденацетон", "1,5-diphenylpenta-1,4-dien-3-one"),
    ("бензальацетофенон", "1,3-diphenylprop-2-en-1-one"), ("халкон", "1,3-diphenylprop-2-en-1-one"), ("окись мезитила", "4-methylpent-3-en-2-one"), ("оксид мезитила", "4-methylpent-3-en-2-one"),
    ("диацетоновый спирт", "4-hydroxy-4-methylpentan-2-one"), ("диацетил", "butane-2,3-dione"), ("бензоин", "2-hydroxy-1,2-diphenylethan-1-one"), ("дибензоилметан", "1,3-diphenylpropane-1,3-dione"),
    ("димедон", "5,5-dimethylcyclohexane-1,3-dione"), ("изофорон", "3,5,5-trimethylcyclohex-2-en-1-one"), ("нингидрин", "2,2-dihydroxy-1H-indene-1,3(2H)-dione"), ("изатин", "1H-indole-2,3-dione"),
    // Hydrocarbons and halides.
    ("пропилен", "propene"), ("бутилен", "but-1-ene"), ("изобутилен", "2-methylpropene"), ("дивинил", "buta-1,3-diene"), ("бутадиен", "buta-1,3-diene"), ("хлоропрен", "2-chlorobuta-1,3-diene"),
    ("винилацетилен", "but-1-en-3-yne"), ("изооктан", "2,2,4-trimethylpentane"), ("стильбен", "stilbene"), ("транс-стильбен", "trans-stilbene"), ("цис-стильбен", "cis-stilbene"), ("толан", "diphenylacetylene"),
    ("тетралин", "1,2,3,4-tetrahydronaphthalene"), ("декалин", "decahydronaphthalene"), ("дурол", "1,2,4,5-tetramethylbenzene"), ("псевдокумол", "1,2,4-trimethylbenzene"), ("цимол", "1-methyl-4-(propan-2-yl)benzene"),
    ("иодоформ", "triiodomethane"), ("бромоформ", "tribromomethane"), ("перхлорэтилен", "tetrachloroethene"), ("перхлорэтен", "tetrachloroethene"), ("метилхлороформ", "1,1,1-trichloroethane"), ("дихлорэтан", "1,2-dichloroethane"),
    ("дибромэтан", "1,2-dibromoethane"),
    // Ethers and epoxides.
    ("вератрол", "1,2-dimethoxybenzene"), ("фенетол", "ethoxybenzene"), ("диглим", "1-methoxy-2-(2-methoxyethoxy)ethane"), ("триглим", "2,5,8,11-tetraoxadodecane"), ("глим", "1,2-dimethoxyethane"), ("моноглим", "1,2-dimethoxyethane"),
    ("петролейный эфир", ""), ("гексаметилдисилоксан", "hexamethyldisiloxane"), ("параоксиметилен", ""),
    // Acids and what is made of them.
    ("барбитуровая кислота", "1,3-diazinane-2,4,6-trione"), ("сульфаниловая кислота", "4-aminobenzene-1-sulfonic acid"), ("сульфаниламид", "4-aminobenzene-1-sulfonamide"), ("стрептоцид", "4-aminobenzene-1-sulfonamide"),
    ("гиппуровая кислота", "benzamidoacetic acid"), ("β-аланин", "β-alanine"), ("пропиоловая кислота", "prop-2-ynoic acid"), ("малононитрил", "propanedinitrile"), ("янтарный нитрил", "butanedinitrile"), ("ацетонциангидрин", "2-hydroxy-2-methylpropanenitrile"),
    ("ацетанилид", "N-phenylacetamide"), ("бензанилид", "N-phenylbenzamide"), ("фталимид", "phthalimide"), ("малеимид", "maleimide"), ("семикарбазид", "hydrazinecarboxamide"), ("тиосемикарбазид", "hydrazinecarbothioamide"),
    ("оксамид", "oxamide"), ("биурет", "biuret"), ("уретан", "ethyl carbamate"), ("фосген", "phosgene"), ("дифосген", "trichloromethyl carbonochloridate"), ("дикетен", "4-methylideneoxetan-2-one"),
    ("тиоацетамид", "ethanethioamide"), ("тиобензамид", "benzenecarbothioamide"), ("сегнетова соль", "potassium sodium tartrate"), ("рвотный камень", ""), ("диметилолмочевина", "N,N′-bis(hydroxymethyl)urea"),
    // Nitrogen, sulfur and phosphorus compounds.
    ("азобензол", "azobenzene"), ("гидразобензол", "hydrazobenzene"), ("азобисизобутиронитрил", "2,2′-azobis(2-methylpropionitrile)"), ("аибн", "2,2′-azobis(2-methylpropionitrile)"), ("порофор", "2,2′-azobis(2-methylpropionitrile)"),
    ("дцк", "N,N′-dicyclohexylcarbodiimide"), ("ацетальдоксим", "acetaldehyde oxime"), ("бензальдоксим", "benzaldehyde oxime"), ("диметилглиоксим", "N,N′-dihydroxybutane-2,3-diimine"),
    ("сероуглерод", "carbon disulfide"), ("сероводород", "hydrogen sulfide"), ("хлорокись фосфора", "phosphorus oxychloride"), ("оксихлорид фосфора", "phosphorus oxychloride"), ("хлороксид фосфора", "phosphorus oxychloride"),
    ("гексаметапол", "hexamethylphosphoramide"), ("гексаметилфосфортриамид", "hexamethylphosphoramide"), ("гексаметилтриамидофосфат", "hexamethylphosphoramide"), ("триамид гексаметилфосфорной кислоты", "hexamethylphosphoramide"),
    ("иприт", "1-chloro-2-[(2-chloroethyl)sulfanyl]ethane"), ("этилмеркаптан", "ethanethiol"), ("меркаптоэтанол", "2-sulfanylethan-1-ol"), ("2-меркаптоэтанол", "2-sulfanylethan-1-ol"), ("тиогликоль", ""),
    ("серный эфир", "diethyl ether"), ("тяжелая вода", "deuterium oxide"), ("оксид дейтерия", "deuterium oxide"), ("окись дейтерия", "deuterium oxide"),
    ("дейтерохлороформ", "chloroform-d"), ("дейтерированный хлороформ", "chloroform-d"), ("гексаметилфосфотриамид", "hexamethylphosphoramide"),
    // Household names and minerals.
    ("болотный газ", "methane"), ("кальцинированная сода", "sodium carbonate"), ("кристаллическая сода", "sodium carbonate decahydrate"),
    ("цинковый купорос", "zinc sulfate heptahydrate"), ("марганцовка", "potassium permanganate"), ("марганцевокислый калий", "potassium permanganate"),
    ("киноварь", "mercury(II) sulfide"), ("мрамор", "calcium carbonate"), ("известняк", "calcium carbonate"), ("горькая соль", "magnesium sulfate heptahydrate"),
    ("кварц", "silicon dioxide"), ("кремнезем", "silicon dioxide"), ("глинозем", "aluminium oxide"), ("корунд", "aluminium oxide"), ("глутаминат натрия", "sodium glutamate"), ("натрия глутаминат", "sodium glutamate"),
    ("жженая магнезия", "magnesium oxide"), ("гипосульфит", "sodium thiosulfate pentahydrate"), ("гипосульфит натрия", "sodium thiosulfate pentahydrate"),
    ("сильвин", "potassium chloride"), ("барит", "barium sulfate"), ("иодоводородная кислота", "hydroiodic acid"), ("бромоводородная кислота", "hydrobromic acid"),
    ("хлороводородная кислота", "hydrochloric acid"), ("фтороводородная кислота", "hydrofluoric acid"), ("каменная соль", "sodium chloride"),
    ("галит", "sodium chloride"), ("сухой лед", "carbon dioxide"), ("плавиковый шпат", "calcium fluoride"), ("флюорит", "calcium fluoride"),
    // Quinones and dyes.
    ("антрахинон", "anthraquinone"), ("1,4-нафтохинон", "naphthalene-1,4-dione"), ("хлоранил", "2,3,5,6-tetrachlorocyclohexa-2,5-diene-1,4-dione"), ("ддх", "4,5-dichloro-3,6-dioxocyclohexa-1,4-diene-1,2-dicarbonitrile"),
    // More compounds that have only a usual name.
    ("хлористый циан", "cyanogen chloride"), ("меламин", "melamine"), ("цианурхлорид", "cyanuric chloride"), ("аллоксан", "alloxan"), ("трифосген", "triphosgene"), ("тиофосген", "thiophosgene"),
    ("фтороформ", "fluoroform"), ("бензотрихлорид", "benzotrichloride"), ("бензотрифторид", "benzotrifluoride"), ("бензальхлорид", "benzal chloride"), ("бензилиденхлорид", "benzal chloride"),
    ("метилглиоксаль", "methylglyoxal"), ("фенилглиоксаль", "phenylglyoxal"), ("дезоксибензоин", "deoxybenzoin"), ("мезитилоксид", "mesityl oxide"), ("кислота мельдрума", "meldrum's acid"),
    ("пинаколон", "pinacolone"), ("путресцин", "putrescine"), ("кадаверин", "cadaverine"), ("спермидин", "spermidine"), ("спермин", "spermine"), ("цистеамин", "cysteamine"), ("цистамин", "cystamine"),
    ("камфор-10-сульфоновая кислота", "camphor-10-sulfonic acid"), ("камфора-10-сульфокислота", "camphor-10-sulfonic acid"), ("камфор-10-сульфокислота", "camphor-10-sulfonic acid"),
    ("цианоуксусный эфир", "ethyl cyanoacetate"), ("хлоруксусный эфир", "ethyl chloroacetate"), ("бромуксусный эфир", "ethyl bromoacetate"), ("бензоилуксусный эфир", "ethyl benzoylacetate"),
    ("изоникотиновый гидразид", "isonicotinic acid hydrazide"), ("бензойный гидразид", "benzohydrazide"), ("салициловый гидразид", "salicylic acid hydrazide"),
    ("N,N-диметилбарбитуровая кислота", "1,3-dimethylbarbituric acid"), ("N,N′-диметилбарбитуровая кислота", "1,3-dimethylbarbituric acid"),
    ("ди(2-этилгексил)фосфорная кислота", "bis(2-ethylhexyl) hydrogen phosphate"), ("ди-(2-этилгексил)фосфорная кислота", "bis(2-ethylhexyl) hydrogen phosphate"),
    ("ди-2-этилгексилфосфорная кислота", "bis(2-ethylhexyl) hydrogen phosphate"), ("гексагидроксостибат(V) калия", "potassium hexahydroxoantimonate(V)"),
    ("о-толидин", "o-tolidine"), ("дициандиамид", "dicyandiamide"), ("диазоуксусный эфир", "ethyl diazoacetate"), ("ортомуравьиный эфир", "triethyl orthoformate"),
    ("ортоуксусный эфир", "triethyl orthoacetate"), ("малонодинитрил", "malononitrile"), ("сукцинонитрил", "succinonitrile"), ("адиподинитрил", "adiponitrile"), ("адипонитрил", "adiponitrile"),
    ("глутаронитрил", "glutaronitrile"), ("пропионитрил", "propionitrile"), ("бутиронитрил", "butyronitrile"), ("изобутиронитрил", "isobutyronitrile"), ("валеронитрил", "valeronitrile"),
    ("пинаколборан", "pinacolborane"), ("катехолборан", "catecholborane"), ("бис(пинаколато)диборон", "bis(pinacolato)diboron"), ("фенилгидроксиламин", "N-phenylhydroxylamine"), ("сульфолен", "sulfolene"),
    ("хлорамин T", "chloramine-T"), ("2-хинолон", "quinolin-2(1H)-one"), ("4-хинолон", "quinolin-4(1H)-one"), ("хлорамин б", "chloramine-B"), ("умбеллиферон", "umbelliferone"), ("сахарин", "saccharin"), ("аценафтенхинон", "acenaphthenequinone"), ("нафтацен", "naphthacene"),
    ("этиленхлоргидрин", "2-chloroethan-1-ol"), ("этиленциангидрин", "3-hydroxypropanenitrile"), ("дифенилолпропан", "bisphenol A"), ("диэтилпирокарбонат", "diethyl dicarbonate"),
    ("новокаин", "procaine"), ("бигуанид", "biguanide"), ("винилиденхлорид", "vinylidene chloride"), ("винилиденфторид", "vinylidene fluoride"),
    ("пирослизевая кислота", "2-furoic acid"), ("изованилин", "isovanillin"), ("гетероауксин", "indole-3-acetic acid"), ("линдан", "lindane"), ("гексахлоран", "lindane"), ("ддт", "DDT"),
    ("п-цимол", "p-cymene"), ("м-цимол", "m-cymene"), ("о-цимол", "o-cymene"), ("цитронеллол", "citronellol"), ("цитронеллаль", "citronellal"), ("аллантоин", "allantoin"), ("креатинин", "creatinine"),
    ("бетаин", "betaine"), ("левомицетин", "chloramphenicol"), ("димедрол", "diphenhydramine"), ("аминазин", "chlorpromazine"), ("ализарин", "alizarin"), ("пенициллин G", "penicillin G"),
    ("бензилпенициллин", "penicillin G"), ("глицилглицин", "glycylglycine"), ("саркозин", "sarcosine"), ("орнитин", "ornithine"), ("гомоцистеин", "homocysteine"),
    ("этилмеркурхлорид", "chlorido(ethyl)mercury"),
    // Inorganic compounds under their old names.
    ("перекись водорода", "hydrogen peroxide"), ("пероксид водорода", "hydrogen peroxide"), ("хлористый водород", "hydrogen chloride"), ("бромистый водород", "hydrogen bromide"), ("иодистый водород", "hydrogen iodide"),
    ("фтористый водород", "hydrogen fluoride"), ("цианистый водород", "hydrogen cyanide"), ("синильная кислота", "hydrogen cyanide"), ("плавиковая кислота", "hydrogen fluoride"), ("угарный газ", "carbon monoxide"),
    ("окись углерода", "carbon monoxide"), ("углекислый газ", "carbon dioxide"), ("сернистый газ", "sulfur dioxide"), ("закись азота", "nitrous oxide"), ("окись азота", "nitric oxide"),
    ("едкий натр", "sodium hydroxide"), ("едкое кали", "potassium hydroxide"), ("каустическая сода", "sodium hydroxide"), ("поваренная соль", "sodium chloride"), ("сода", "sodium carbonate"), ("питьевая сода", "sodium hydrogen carbonate"),
    ("октоат олова", "tin(II) 2-ethylhexanoate"), ("пищевая сода", "sodium hydrogen carbonate"), ("поташ", "potassium carbonate"), ("нашатырь", "ammonium chloride"), ("аммиачная селитра", "ammonium nitrate"), ("калийная селитра", "potassium nitrate"), ("натриевая селитра", "sodium nitrate"), ("чилийская селитра", "sodium nitrate"), ("кальциевая селитра", "calcium nitrate"),
    // Usual names of hydrocarbons, alcohols, aldehydes and ketones.
    ("аллен", "allene"), ("кетен", "ketene"), ("изогексан", "isohexane"), ("неогексан", "neohexane"), ("камфен", "camphene"), ("ацетоин", "acetoin"),
    ("ацетол", "acetol"), ("камфорхинон", "camphorquinone"), ("норкамфора", "norcamphor"), ("фенхон", "fenchone"), ("псевдотропин", "pseudotropine"),
    ("дипентаэритрит", "dipentaerythritol"), ("гексаметиленгликоль", "hexamethylene glycol"), ("тиодигликоль", "thiodiglycol"), ("фарнезол", "farnesol"),
    ("нерол", "nerol"), ("фитол", "phytol"), ("пренол", "prenol"), ("преналь", "prenal"), ("ванилиловый спирт", "vanillyl alcohol"),
    ("вератриловый спирт", "veratryl alcohol"), ("салициловый спирт", "salicyl alcohol"), ("тирозол", "tyrosol"), ("сирингол", "syringol"),
    ("сиреневый альдегид", "syringaldehyde"), ("бромаль", "bromal"), ("гидробензоин", "hydrobenzoin"), ("кетон михлера", "Michler's ketone"),
    ("метальдегид", "2,4,6,8-tetramethyl-1,3,5,7-tetroxocane"), ("карбитол", "diethylene glycol monoethyl ether"),
    ("бутилкарбитол", "diethylene glycol monobutyl ether"), ("диметилкарбитол", "diethylene glycol dimethyl ether"),
    ("диэтилкарбитол", "diethylene glycol diethyl ether"), ("хлорекс", "bis(2-chloroethyl) ether"), ("фреон-11", "trichlorofluoromethane"),
    ("фреон-12", "dichlorodifluoromethane"), ("фреон-22", "chlorodifluoromethane"), ("фреон-113", "1,1,2-trichloro-1,2,2-trifluoroethane"),
    // Nitriles, amides, lactones, anhydrides and what is made of urea and hydrazine.
    ("фумаронитрил", "fumaronitrile"), ("малеонитрил", "maleonitrile"), ("диаминомалеонитрил", "diaminomaleonitrile"), ("лактонитрил", "lactonitrile"),
    ("гликолонитрил", "glycolonitrile"), ("манделонитрил", "mandelonitrile"), ("азоизобутиронитрил", "azobisisobutyronitrile"),
    ("азодиизобутиронитрил", "azobisisobutyronitrile"), ("изатовый ангидрид", "isatoic anhydride"), ("изатоевый ангидрид", "isatoic anhydride"),
    ("гликолид", "glycolide"), ("лактид", "3,6-dimethyl-1,4-dioxane-2,5-dione"), ("трифламид", "triflamide"), ("азодикарбонамид", "azodicarbonamide"),
    ("гексаметилфосфорамид", "hexamethylphosphoramide"), ("гексаметилтриамид фосфорной кислоты", "hexamethylphosphoramide"), ("дитизон", "dithizone"),
    ("дифенилтиокарбазон", "diphenylthiocarbazone"), ("дифенилкарбазид", "diphenylcarbazide"), ("1,5-дифенилкарбазид", "1,5-diphenylcarbazide"),
    ("дифенилкарбазон", "diphenylcarbazone"), ("аммелин", "ammeline"), ("уразол", "urazole"), ("гликольурил", "glycoluril"), ("ацетоксим", "acetoxime"),
    ("купферон", "cupferron"), ("гидроперит", "urea hydrogen peroxide"), ("гидразингидрат", "hydrazine hydrate"), ("гидразин-гидрат", "hydrazine hydrate"),
    ("дихлоризоцианурат натрия", "sodium dichloroisocyanurate"), ("бок-ангидрид", "di-tert-butyl dicarbonate"),
    // Quinones, coumarins and rings.
    ("броманил", "bromanil"), ("фторанил", "fluoranil"), ("хинизарин", "quinizarin"), ("юглон", "juglone"), ("лавсон", "lawsone"), ("менадион", "menadione"),
    ("плюмбагин", "plumbagin"), ("дурохинон", "duroquinone"), ("тимохинон", "thymoquinone"), ("эскулетин", "esculetin"), ("скополетин", "scopoletin"),
    ("тетратиафульвален", "tetrathiafulvalene"), ("тетрацианхинодиметан", "tetracyanoquinodimethane"), ("тетрацианохинодиметан", "tetracyanoquinodimethane"),
    ("7,7,8,8-тетрацианхинодиметан", "tetracyanoquinodimethane"), ("7,7,8,8-тетрацианохинодиметан", "tetracyanoquinodimethane"), ("этиленсульфид", "ethylene sulfide"),
    ("пропиленсульфид", "propylene sulfide"), ("пропиленимин", "propylene imine"), ("тетраметиленсульфон", "tetramethylene sulfone"),
    ("тетраметиленсульфоксид", "tetramethylene sulfoxide"), ("циклен", "cyclen"), ("циклам", "cyclam"), ("темпо", "TEMPO"),
    ("диазабициклоундецен", "2,3,4,6,7,8,9,10-octahydropyrimido[1,2-a]azepine"), ("диазабициклооктан", "1,4-diazabicyclo[2.2.2]octane"),
    // Fats, sulfur compounds and isocyanates.
    ("триацетин", "triacetin"), ("трибутирин", "tributyrin"), ("трилаурин", "trilaurin"), ("тримиристин", "trimyristin"), ("трипальмитин", "tripalmitin"),
    ("тристеарин", "tristearin"), ("триолеин", "triolein"), ("линалилацетат", "linalyl acetate"), ("дапсон", "dapsone"), ("дабсилхлорид", "dabsyl chloride"),
    ("2,2′-дипиридилдисульфид", "2,2′-dipyridyl disulfide"), ("4,4′-дипиридилдисульфид", "4,4′-dipyridyl disulfide"),
    ("толуилен-2,4-диизоцианат", "toluene 2,4-diisocyanate"), ("2,4-толуилендиизоцианат", "toluene 2,4-diisocyanate"),
    ("толуол-2,4-диизоцианат", "toluene 2,4-diisocyanate"), ("толуилен-2,6-диизоцианат", "toluene 2,6-diisocyanate"),
    ("2,6-толуилендиизоцианат", "toluene 2,6-diisocyanate"), ("толуол-2,6-диизоцианат", "toluene 2,6-diisocyanate"), ("изофорондиизоцианат", "isophorone diisocyanate"),
    ("изофорондиамин", "isophorone diamine"), ("дифенилметан-4,4′-диизоцианат", "diphenylmethane 4,4′-diisocyanate"),
    ("4,4′-дифенилметандиизоцианат", "diphenylmethane 4,4′-diisocyanate"),
    // Reagents.
    ("реактив лоуссона", "Lawesson's reagent"), ("реагент лоуссона", "Lawesson's reagent"), ("реактив лавессона", "Lawesson's reagent"),
    ("реагент лавессона", "Lawesson's reagent"), ("бис(пинаколато)дибор", "bis(pinacolato)diboron"), ("комплекс боран-тетрагидрофуран", "borane tetrahydrofuran complex"),
    ("комплекс борана с тетрагидрофураном", "borane tetrahydrofuran complex"), ("комплекс боран-диметилсульфид", "borane dimethyl sulfide complex"),
    ("комплекс борана с диметилсульфидом", "borane dimethyl sulfide complex"), ("эфират трехфтористого бора", "boron trifluoride diethyl etherate"),
    ("эфират трифторида бора", "boron trifluoride diethyl etherate"), ("эфират бортрифторида", "boron trifluoride diethyl etherate"),
    ("диэтилэфират трехфтористого бора", "boron trifluoride diethyl etherate"), ("диэтилэфират трифторида бора", "boron trifluoride diethyl etherate"),
    ("церийаммонийнитрат", "ceric ammonium nitrate"), ("церий-аммоний нитрат", "ceric ammonium nitrate"), ("нитрат церия-аммония", "ceric ammonium nitrate"),
    ("циклопентадиенилнатрий", "sodium cyclopentadienide"), ("дикват", "diquat"), ("паракват", "paraquat"), ("метилвиологен", "methyl viologen"),
    ("тетрафторборат тропилия", "tropylium tetrafluoroborate"), ("гидропероксид кумила", "cumene hydroperoxide"), ("гидроперекись кумила", "cumene hydroperoxide"),
    // Inorganic compounds, by the names of the laboratory and the household.
    ("цианистая ртуть", "mercury(II) cyanide"), ("полухлористая медь", "copper(I) chloride"), ("полухлористая ртуть", "mercury(I) chloride"), ("сулема", "mercury(II) chloride"), ("каломель", "mercury(I) chloride"),
    ("перекись марганца", "manganese dioxide"), ("сернокислое железо", "iron(II) sulfate"), ("азотнокислое железо", "iron(III) nitrate"),
    ("углекислота", "carbon dioxide"), ("угольный ангидрид", "carbon dioxide"), ("сернистый ангидрид", "sulfur dioxide"), ("серный ангидрид", "sulfur trioxide"),
    ("фосфорный ангидрид", "phosphorus pentoxide"), ("хромовый ангидрид", "chromium trioxide"), ("мышьяковистый ангидрид", "arsenic trioxide"),
    ("мышьяковый ангидрид", "arsenic pentoxide"), ("борный ангидрид", "boron trioxide"), ("азотный ангидрид", "dinitrogen pentoxide"),
    ("азотистый ангидрид", "dinitrogen trioxide"), ("селенистый ангидрид", "selenium dioxide"), ("пятиокись азота", "dinitrogen pentoxide"),
    ("пентаоксид диазота", "dinitrogen pentoxide"), ("пентоксид диазота", "dinitrogen pentoxide"), ("тетраоксид диазота", "dinitrogen tetroxide"),
    ("тетроксид диазота", "dinitrogen tetroxide"), ("триоксид диазота", "dinitrogen trioxide"), ("декаоксид тетрафосфора", "tetraphosphorus decaoxide"),
    ("гексаоксид тетрафосфора", "tetraphosphorus hexaoxide"),
    ("четырехокись азота", "dinitrogen tetroxide"), ("трехокись азота", "dinitrogen trioxide"), ("веселящий газ", "nitrous oxide"), ("хлорокись углерода", "phosgene"),
    ("хлорангидрид серной кислоты", "sulfuryl chloride"), ("хлорангидрид сернистой кислоты", "thionyl chloride"), ("хлорангидрид угольной кислоты", "phosgene"),
    ("хлористоводородная кислота", "hydrogen chloride"), ("бромистоводородная кислота", "hydrogen bromide"), ("иодистоводородная кислота", "hydrogen iodide"),
    ("фтористоводородная кислота", "hydrogen fluoride"), ("цианистоводородная кислота", "hydrogen cyanide"), ("сероводородная кислота", "hydrogen sulfide"),
    ("роданистоводородная кислота", "thiocyanic acid"), ("сульфаминовая кислота", "sulfamic acid"), ("амидосульфоновая кислота", "sulfamic acid"),
    ("ортофосфорная кислота", "phosphoric acid"), ("пиросерная кислота", "disulfuric acid"), ("надсерная кислота", "peroxydisulfuric acid"),
    ("мононадсерная кислота", "peroxymonosulfuric acid"), ("кислота каро", "peroxymonosulfuric acid"), ("гидрат окиси натрия", "sodium hydroxide"),
    ("гидрат окиси калия", "potassium hydroxide"), ("гидрат окиси кальция", "calcium hydroxide"), ("нашатырный спирт", "ammonium hydroxide"),
    ("аммиачная вода", "ammonium hydroxide"), ("медный купорос", "copper(II) sulfate pentahydrate"), ("железный купорос", "iron(II) sulfate heptahydrate"),
    ("глауберова соль", "sodium sulfate decahydrate"), ("английская соль", "magnesium sulfate heptahydrate"), ("бертолетова соль", "potassium chlorate"),
    ("ляпис", "silver nitrate"), ("негашеная известь", "calcium oxide"), ("гашеная известь", "calcium hydroxide"), ("мел", "calcium carbonate"),
    ("гипс", "calcium sulfate dihydrate"), ("свинцовый сахар", "lead(II) acetate"),
    ("мононатрийфосфат", "sodium dihydrogen phosphate"), ("динатрийфосфат", "disodium hydrogen phosphate"), ("тринатрийфосфат", "trisodium phosphate"), ("монокалийфосфат", "potassium dihydrogen phosphate"),
    ("дикалийфосфат", "dipotassium hydrogen phosphate"), ("трикалийфосфат", "tripotassium phosphate"), ("моноаммонийфосфат", "ammonium dihydrogen phosphate"), ("диаммонийфосфат", "diammonium hydrogen phosphate"),
    ("монокальцийфосфат", "calcium dihydrogen phosphate"), ("дикальцийфосфат", "calcium hydrogen phosphate"), ("трикальцийфосфат", "tricalcium phosphate"),
    ("динатриевая соль этилендиаминтетрауксусной кислоты", "disodium ({2-[(carboxylatomethyl)(carboxymethyl)amino]ethyl}(carboxymethyl)amino)acetate"), ("динатриевая соль эдта", "disodium ({2-[(carboxylatomethyl)(carboxymethyl)amino]ethyl}(carboxymethyl)amino)acetate"),
    ("трилон б", "disodium ({2-[(carboxylatomethyl)(carboxymethyl)amino]ethyl}(carboxymethyl)amino)acetate dihydrate"),
    ("гликоль", "ethylene glycol"), ("дифенилоксид", "diphenyl ether"), ("окись дифенила", "diphenyl ether"), ("дифениленоксид", "dibenzofuran"), ("диамид угольной кислоты", "urea"),
    // Letters that stand for solvents and reagents.
    ("дмф", "N,N-dimethylformamide"), ("дмаа", "N,N-dimethylacetamide"), ("нмп", "N-methylpyrrolidone"), ("дхм", "dichloromethane"), ("дхэ", "1,2-dichloroethane"),
    ("дмэ", "1,2-dimethoxyethane"), ("мтбэ", "methyl tert-butyl ether"), ("тэа", "triethylamine"), ("дипэа", "N,N-diisopropylethylamine"),
    ("дбн", "1,5-diazabicyclo[4.3.0]non-5-ene"), ("дцгк", "dicyclohexylcarbodiimide"), ("кди", "1,1′-carbonyldiimidazole"), ("дэад", "diethyl azodicarboxylate"),
    ("диад", "diisopropyl azodicarboxylate"), ("тфу", "trifluoroacetic acid"), ("тфук", "trifluoroacetic acid"), ("тхук", "trichloroacetic acid"),
    ("п-тск", "p-toluenesulfonic acid"), ("птск", "p-toluenesulfonic acid"), ("мхнбк", "3-chloroperbenzoic acid"), ("мхпбк", "3-chloroperbenzoic acid"),
    ("нбс", "N-bromosuccinimide"), ("нхс", "N-chlorosuccinimide"), ("лда", "lithium diisopropylamide"), ("дибал", "diisobutylaluminium hydride"),
    ("дибал-H", "diisobutylaluminium hydride"), ("тбаф", "tetrabutylammonium fluoride"), ("тэба", "benzyltriethylammonium chloride"),
    ("тэбах", "benzyltriethylammonium chloride"), ("гмфа", "hexamethylphosphoramide"), ("гмдс", "hexamethyldisilazane"), ("гмта", "hexamethylenetetramine"),
    ("тэос", "tetraethoxysilane"), ("днфг", "2,4-dinitrophenylhydrazine"), ("гамк", "4-aminobutanoic acid"), ("паск", "4-amino-2-hydroxybenzoic acid"),
];

/// The words of functional classes: how the class is called in English, and how many groups it
/// has. The longer words are first.
const CLASSES: &[(&str, &str, usize)] = &[
    ("гидропероксид", "hydroperoxide", 1), ("изотиоцианат", "isothiocyanate", 1), ("тиоцианат", "thiocyanate", 1), ("селеноцианат", "selenocyanate", 1), ("роданид", "thiocyanate", 1), ("изоцианат", "isocyanate", 1), ("цианат", "cyanate", 1),
    ("изоцианид", "isocyanide", 1), ("изонитрил", "isocyanide", 1), ("цианид", "cyanide", 1), ("фторид", "fluoride", 1), ("хлорид", "chloride", 1), ("бромид", "bromide", 1), ("иодид", "iodide", 1),
    ("азид", "azide", 1), ("меркаптан", "mercaptan", 1),
    ("дисульфид", "disulfide", 2), ("трисульфид", "trisulfide", 2), ("сульфоксид", "sulfoxide", 2), ("сульфон", "sulfone", 2), ("сульфид", "sulfide", 2), ("диселенид", "diselenide", 2), ("селенид", "selenide", 2),
    ("теллурид", "telluride", 2), ("пероксид", "peroxide", 2), ("кетон", "ketone", 2),
];

/// Adjectives of salts and halides, without their endings: "хлористый натрий", "уксуснокислый
/// натрий", with the English word for the anion.
const ADJECTIVES: &[(&str, &str)] = &[
    ("фторист", "fluoride"), ("хлорист", "chloride"), ("бромист", "bromide"), ("иодист", "iodide"), ("цианист", "cyanide"), ("роданист", "thiocyanate"), ("сернист", "sulfide"),
    ("уксуснокисл", "acetate"), ("муравьинокисл", "formate"), ("щавелевокисл", "oxalate"), ("лимоннокисл", "citrate"), ("виннокисл", "tartrate"), ("бензойнокисл", "benzoate"), ("салициловокисл", "salicylate"),
    ("молочнокисл", "lactate"), ("янтарнокисл", "succinate"), ("стеариновокисл", "stearate"), ("азотнокисл", "nitrate"), ("азотистокисл", "nitrite"), ("сернокисл", "sulfate"), ("сернистокисл", "sulfite"),
    ("серноватистокисл", "thiosulfate"), ("углекисл", "carbonate"), ("двууглекисл", "hydrogen carbonate"), ("фосфорнокисл", "phosphate"), ("марганцовокисл", "permanganate"), ("хромовокисл", "chromate"),
    ("двухромовокисл", "dichromate"), ("хлорноватокисл", "chlorate"), ("хлорнокисл", "perchlorate"), ("хлорноватистокисл", "hypochlorite"), ("бромноватокисл", "bromate"), ("иодноватокисл", "iodate"),
    ("иоднокисл", "periodate"), ("надсернокисл", "peroxydisulfate"), ("пирофосфорнокисл", "diphosphate"), ("фосфорноватистокисл", "hypophosphite"), ("борнокисл", "borate"), ("кремнекисл", "silicate"),
    ("молибденовокисл", "molybdate"), ("вольфрамовокисл", "tungstate"), ("мышьяковокисл", "arsenate"), ("мышьяковистокисл", "arsenite"), ("селеновокисл", "selenate"), ("селенистокисл", "selenite"),
    ("пропионовокисл", "propionate"), ("маслянокисл", "butyrate"), ("олеиновокисл", "oleate"), ("пальмитиновокисл", "palmitate"), ("фталевокисл", "phthalate"), ("малеиновокисл", "maleate"),
    ("фумаровокисл", "fumarate"), ("малоновокисл", "malonate"), ("адипиновокисл", "adipate"), ("яблочнокисл", "malate"), ("никотиновокисл", "nicotinate"), ("аскорбиновокисл", "ascorbate"),
    ("глутаминовокисл", "glutamate"), ("хлоруксуснокисл", "chloroacetate"), ("трихлоруксуснокисл", "trichloroacetate"), ("трифторуксуснокисл", "trifluoroacetate"),
];

/// Salts of bases with acids, in the older way: "солянокислый анилин".
const OF_BASES: &[(&str, &str)] = &[
    ("солянокисл", "hydrochloride"), ("хлористоводородн", "hydrochloride"), ("бромистоводородн", "hydrobromide"), ("иодистоводородн", "hydroiodide"),
];

/// What an acid is turned into: "хлорангидрид … кислоты".
const DERIVATIVES: &[(&str, &str)] = &[
    ("ангидрид", "anhydride"), ("хлорангидрид", "chloride"), ("бромангидрид", "bromide"), ("фторангидрид", "fluoride"), ("иодангидрид", "iodide"), ("дихлорангидрид", "dichloride"), ("дибромангидрид", "dibromide"),
    ("трихлорангидрид", "trichloride"), ("амид", "amide"), ("диамид", "diamide"), ("анилид", "anilide"), ("дианилид", "dianilide"), ("нитрил", "nitrile"), ("динитрил", "dinitrile"), ("гидразид", "hydrazide"),
    ("дигидразид", "dihydrazide"), ("азид", "azide"), ("имид", "imide"), ("диангидрид", "dianhydride"),
];

/// Metals with more than one usual state: the lower one and, where the old names tell it from
/// the lower one, the higher. "хлористая медь" is copper(I) chloride and "хлорная медь"
/// copper(II) chloride; "закись железа" is iron(II) oxide and "окись железа" iron(III) oxide.
const STATES: &[(&str, &str, &str)] = &[
    ("copper", "I", "II"), ("iron", "II", "III"), ("mercury", "I", "II"), ("tin", "II", "IV"), ("chromium", "II", "III"), ("gold", "I", "III"), ("thallium", "I", "III"), ("platinum", "II", "IV"),
    ("cobalt", "II", ""), ("nickel", "II", ""), ("manganese", "II", ""), ("palladium", "II", ""), ("lead", "II", ""),
];

/// Metals and ammonium as adjectives: "натриевая соль".
const SALTS_OF: &[(&str, &str)] = &[
    ("литиев", "lithium"), ("натриев", "sodium"), ("калиев", "potassium"), ("цезиев", "caesium"), ("рубидиев", "rubidium"), ("аммониев", "ammonium"), ("аммонийн", "ammonium"), ("магниев", "magnesium"),
    ("кальциев", "calcium"), ("бариев", "barium"), ("стронциев", "strontium"), ("цинков", "zinc"), ("серебрян", "silver"), ("алюминиев", "aluminium"), ("медн", "copper(II)"), ("свинцов", "lead(II)"), ("никелев", "nickel(II)"),
];

const MANY: &[(&str, &str)] = &[("ди", "di"), ("три", "tri"), ("тетра", "tetra")];

/// Anions of alcohols: "этилат натрия", "изопропилат алюминия".
const ALKOXIDES: &[(&str, &str)] = &[
    ("метилат", "methoxide"), ("этилат", "ethoxide"), ("пропилат", "propoxide"), ("изопропилат", "propan-2-olate"), ("бутилат", "butoxide"), ("трет-бутилат", "tert-butoxide"), ("третбутилат", "tert-butoxide"),
    ("втор-бутилат", "butan-2-olate"), ("изобутилат", "2-methylpropan-1-olate"), ("трет-амилат", "2-methylbutan-2-olate"),
];

/// The metals that a salt in one word begins with: "натрийборгидрид".
const FIRST_METALS: &[(&str, &str)] = &[("литий", "lithium"), ("натрий", "sodium"), ("калий", "potassium"), ("цезий", "caesium"), ("рубидий", "rubidium")];

/// The endings of an adjective in the nominative.
fn adjective(word: &str) -> Option<&str> {
    ["ый", "ой", "ий", "ая", "ое", "ые"].iter().find_map(|e| word.strip_suffix(e))
}

/// The English readings of a part of such a name.
fn inner(part: &str) -> Vec<String> {
    let mut r = ru::readings(part);
    r.extend(readings(part));
    r.truncate(24);
    r
}

/// The readings of a group: one word that ends as groups do.
fn groups(g: &str) -> Vec<String> {
    let mut r = ru::readings(&ru::ring_letters(g.trim_matches('-')));
    r.retain(|x| !x.contains(' ') && ["yl", "ylene", "ylidene"].iter().any(|e| x.trim_end_matches([')', ']', '}']).ends_with(e)));
    r.truncate(3);
    r
}

/// An element by its name in the nominative or the genitive, with the oxidation state that is
/// meant where the metal has several and its salts of oxygen acids are spoken of.
fn metal(word: &str, genitive: bool) -> Option<&'static str> {
    let (en, ..) = ru::ELEMENTS.iter().find(|e| if genitive { e.2 == word } else { e.1 == word })?;
    Some(match *en {
        "copper" => "copper(II)",
        "mercury" => "mercury(II)",
        "lead" => "lead(II)",
        "nickel" => "nickel(II)",
        "cobalt" => "cobalt(II)",
        "manganese" => "manganese(II)",
        "palladium" => "palladium(II)",
        "chromium" => "chromium(III)",
        "iron" | "tin" => return None,
        en => en,
    })
}

/// The English words for an anion: one of the tables, or an organic one.
fn anion_words(word: &str) -> Vec<String> {
    let listed: Vec<String> = [("", ""), ("гидро", "hydrogen "), ("дигидро", "dihydrogen ")]
        .iter()
        .filter_map(|(r, e)| word.strip_prefix(r).map(|w| (w, *e)))
        .flat_map(|(w, e)| ru::ANIONS.iter().chain(ru::OTHER_ANIONS).filter(move |x| x.1 == w).map(move |x| format!("{e}{}", x.0)))
        .collect();
    if !listed.is_empty() {
        return listed;
    }
    let mut r = ru::readings(word);
    r.retain(|a| (!a.contains(' ') || a.ends_with("yl sulfate")) && ["ate", "ite", "ide"].iter().any(|e| a.trim_end_matches([')', ']', '}']).ends_with(e)));
    r.truncate(3);
    r
}

/// "acetic acid" → "acetate".
fn anion_of(acid: &str) -> Option<String> {
    let stem = acid.strip_suffix(" acid")?;
    Some(match stem {
        _ if stem.ends_with("phosphoric") => format!("{}phosphate", stem.strip_suffix("phosphoric")?),
        _ if stem.ends_with("sulfuric") => format!("{}sulfate", stem.strip_suffix("sulfuric")?),
        _ if stem.ends_with("ous") => format!("{}ite", stem.strip_suffix("ous")?),
        _ => format!("{}ate", stem.strip_suffix("ic")?),
    })
}

/// One word that ends in the word of a class: "метилиодид", "дифенилсульфон", "метилэтилкетон",
/// "этилендибромид", "тетрабутиламмонийбромид".
fn glued(name: &str) -> Vec<String> {
    let mut out = Vec::new();
    for (class, en, count) in CLASSES {
        let Some(head) = name.strip_suffix(class).map(|h| h.trim_end_matches([' ', '-'])).filter(|h| !h.is_empty() && !h.contains(' ')) else { continue };
        if *count == 2 {
            // "1-нафтилметилкетон", "метил-4-толилсульфон": a number or a letter of the ring
            // belongs to the group behind it.
            let inside = |a: &str| ["ил-1", "ил-2", "ил-3", "ил-4", "ил-о-", "ил-м-", "ил-п-"].iter().any(|x| a.contains(x));
            if !inside(head) {
                out.extend(back::two_groups(head, "ил", ru::parts()).into_iter().filter(|x| x.1.is_empty()).map(|x| format!("{} {en}", x.0)));
                out.extend(groups(head).into_iter().filter(|g| g.starts_with("di") || g.starts_with("bis(")).map(|g| format!("{g} {en}")));
            }
            if out.is_empty() {
                let cut = |k: &usize| Some((&head[..*k], &head[*k..])).filter(|(a, b)| !b.is_empty() && !inside(a));
                let two = back::group_ends(head, "ил").iter().rev().filter_map(cut).find_map(|(a, b)| Some((groups(a).into_iter().next()?, groups(b).into_iter().next()?)));
                out.extend(two.map(|(a, b)| format!("{a} {b} {en}")));
            }
        } else {
            if head.ends_with("ий") {
                out.extend(ru::readings(head).into_iter().filter(|x| x.ends_with("ium") && !x.contains(' ')).take(3).map(|x| format!("{x} {en}")));
            }
            for (many, many_en) in [("", ""), ("ди", "di"), ("три", "tri"), ("тетра", "tetra")] {
                let Some(g) = head.strip_suffix(many) else { continue };
                for g in groups(g) {
                    // "этиленбромид" has a bromine atom at each end.
                    if g.ends_with("ylene") && many.is_empty() {
                        out.push(format!("{g} di{en}"));
                    }
                    out.push(format!("{g} {many_en}{en}"));
                }
            }
        }
        break;
    }
    // "натрийборгидрид", "литийдиизопропиламид"; "тетрабутиламмонийперхлорат".
    if let Some((rest, metal)) = FIRST_METALS.iter().find_map(|(r, e)| Some((name.strip_prefix(r)?.trim_start_matches('-'), *e))).filter(|x| !x.0.is_empty()) {
        out.extend(anion_words(rest).into_iter().map(|a| format!("{metal} {a}")));
    }
    if let Some(k) = name.rfind("аммоний").map(|k| k + "аммоний".len()).filter(|k| *k < name.len()) {
        let anions = anion_words(name[k..].trim_start_matches([' ', '-']));
        if !anions.is_empty() {
            for cation in ru::readings(&name[..k]).into_iter().filter(|x| x.ends_with("ium") && !x.contains(' ')).take(3) {
                out.extend(anions.iter().map(|a| format!("{cation} {a}")));
            }
        }
    }
    // "дибутилоловодилаурат", "дибутилоловооксид".
    if let Some((g, anion)) = name.split_once("олово").filter(|x| x.0.ends_with("ил") && !x.1.is_empty()) {
        let anions = many_anions(anion);
        out.extend(groups(g).iter().flat_map(|g| anions.iter().map(move |a| format!("{g}tin {a}"))));
    }
    // Organic compounds of metals: "бутиллитий", "диэтилцинк", "метилмагнийбромид".
    let (body, halide) = [("дихлорид", " dichloride"), ("дибромид", " dibromide"), ("фторид", " fluoride"), ("хлорид", " chloride"), ("бромид", " bromide"), ("иодид", " iodide"), ("гидрид", " hydride")].iter().find_map(|(r, e)| Some((name.strip_suffix(r)?.trim_end(), *e))).unwrap_or((name, ""));
    for e in ru::ELEMENTS.iter().filter(|e| e.0 != "ammonium" && crate::elements::ELEMENTS.iter().enumerate().any(|(z, x)| x.name.eq_ignore_ascii_case(e.0) && (crate::complex::is_metal(z as u8) || crate::salts::is_metal(z as u8)))) {
        if let Some(g) = body.strip_suffix(e.1).filter(|g| g.ends_with("ил") || g.ends_with(')')) {
            out.extend(groups(g).into_iter().map(|g| format!("{g}{}{halide}", e.0)));
        }
    }
    out
}

/// "дилаурат", "оксид", "дихлорид": one anion or several.
fn many_anions(word: &str) -> Vec<String> {
    let mut out: Vec<String> = anion_words(word).into_iter().filter(|a| !a.starts_with("di") && !a.starts_with("tri")).collect();
    for (r, e) in [("ди", "di"), ("три", "tri")] {
        if let Some(one) = word.strip_prefix(r) {
            out.extend(anion_words(one).into_iter().map(|a| format!("{e}{a}")));
        }
    }
    out
}

/// The class first, then what it is made of in the genitive: "иодид метила", "изоцианат фенила",
/// "окись этилена", "перекись бензоила", "хлорид трибутилолова", "двуокись серы".
fn of_group(name: &str) -> Vec<String> {
    const OXIDES: [(&str, &str); 16] = [
        ("оксид", "oxide"), ("окись", "oxide"), ("N-оксид", "N-oxide"), ("N-окись", "N-oxide"), ("перекись", "peroxide"), ("гидроперекись", "hydroperoxide"), ("двуокись", "dioxide"), ("диоксид", "dioxide"), ("дисульфид", "disulfide"),
        ("гидроокись", "hydroxide"), ("одноокись", "monoxide"), ("моноокись", "monoxide"), ("трехокись", "trioxide"), ("четырехокись", "tetroxide"), ("пятиокись", "pentoxide"), ("закись", ""),
    ];
    let Some((class, of)) = name.split_once(' ') else { return Vec::new() };
    // "закись меди", "окись железа", "гидроокись меди": the state is in the word.
    if let Some(e) = ru::ELEMENTS.iter().find(|e| e.2 == of) {
        if let Some((_, low, high)) = STATES.iter().find(|x| x.0 == e.0) {
            let state = match class {
                "закись" if e.0 != "lead" => low,
                "гидроокись" if e.0 == "tin" => return Vec::new(),
                "окись" | "гидроокись" if !high.is_empty() => high,
                "окись" if e.0 == "lead" => low,
                "гидроокись" => low,
                _ => "",
            };
            if !state.is_empty() {
                return vec![format!("{}({state}) {}", e.0, if class == "гидроокись" { "hydroxide" } else { "oxide" })];
            }
        }
    }
    if class == "закись" {
        return Vec::new();
    }
    // "дилаурат дибутилолова", "гидрид трибутилолова".
    for e in ru::ELEMENTS.iter().filter(|e| e.0 != "ammonium") {
        if let Some(g) = of.strip_suffix(e.2).filter(|g| g.ends_with("ил")) {
            let anions = many_anions(class);
            let out: Vec<String> = groups(g).iter().flat_map(|g| anions.iter().map(move |a| format!("{g}{} {a}", e.0))).collect();
            if !out.is_empty() {
                return out;
            }
        }
    }
    let (bare, many) = [("ди", "di"), ("три", "tri"), ("тетра", "tetra"), ("пента", "penta"), ("гекса", "hexa")]
        .iter()
        .find_map(|(m, e)| class.strip_prefix(m).filter(|c| CLASSES.iter().any(|x| x.0 == *c)).map(|c| (c, *e)))
        .unwrap_or((class, ""));
    let Some(en) = OXIDES.iter().find(|x| x.0 == class).map(|x| x.1.to_string()).or_else(|| CLASSES.iter().find(|x| x.0 == bare).map(|x| format!("{many}{}", x.1))) else { return Vec::new() };
    let mut out = Vec::new();
    // "дисульфид углерода": an element by its genitive.
    if let Some(e) = ru::ELEMENTS.iter().find(|e| e.2 == of) {
        out.push(format!("{} {en}", e.0));
    }
    for e in ru::ELEMENTS {
        if let Some(g) = of.strip_suffix(e.2).filter(|g| g.ends_with("ил")) {
            out.extend(groups(g).into_iter().map(|g| format!("{g}{} {en}", e.0)));
        }
    }
    for nominative in ru::nominatives(of) {
        let mut compounds = ru::readings(&nominative);
        if compounds.is_empty() && en == "oxide" {
            compounds = readings(&nominative);
        }
        out.extend(compounds.into_iter().filter(|x| !x.contains(' ')).take(6).map(|x| format!("{x} {en}")));
    }
    // "окись триметиламина", "оксид пиридина".
    if en == "oxide" {
        let with_n: Vec<String> = out.iter().filter_map(|x| x.strip_suffix(" oxide")).filter(|x| x.ends_with("ine")).map(|x| format!("{x} N-oxide")).collect();
        out.extend(with_n);
    }
    out
}

/// An adjective and what it belongs to: "хлористый метил", "четыреххлористый углерод",
/// "уксуснокислый натрий", "солянокислый анилин".
fn by_adjective(name: &str) -> Vec<String> {
    let Some((word, of)) = name.split_once(' ') else { return Vec::new() };
    let Some(stem) = adjective(word) else { return Vec::new() };
    // "кислый сернокислый калий".
    if stem == "кисл" {
        return by_adjective(of).iter().filter_map(|x| x.split_once(' ')).filter(|x| ["sulfate", "sulfite", "carbonate", "oxalate", "tartrate", "phthalate", "maleate", "succinate", "malonate"].contains(&x.1)).map(|(m, a)| format!("{m} hydrogen {a}")).collect();
    }
    // "двузамещенный фосфорнокислый натрий": how many of the acid's hydrogen atoms are gone.
    if let Some(left) = [("однозамещенн", "dihydrogen "), ("двузамещенн", "hydrogen "), ("трехзамещенн", "")].iter().find(|x| x.0 == stem).map(|x| x.1) {
        return by_adjective(of).iter().filter_map(|x| x.strip_suffix(" phosphate")).map(|m| format!("{m} {left}phosphate")).collect();
    }
    // "хлористая медь", "хлорное железо", "сернистый свинец": the state is in the ending.
    if let Some((e, low, high)) = ru::ELEMENTS.iter().find(|e| e.1 == of).and_then(|e| STATES.iter().find(|x| x.0 == e.0)) {
        for (halogen, anion) in [("фтор", "fluoride"), ("хлор", "chloride"), ("бром", "bromide"), ("иод", "iodide"), ("циан", "cyanide"), ("родан", "thiocyanate")] {
            match stem.strip_prefix(halogen) {
                // (These names are given to the salts of either state.)
                Some("ист") if matches!((anion, *e), ("fluoride", "copper" | "iron" | "mercury" | "chromium" | "gold" | "platinum") | ("thiocyanate", "iron" | "mercury")) => return Vec::new(),
                Some("ист") => return vec![format!("{e}({low}) {anion}")],
                Some("н") if !high.is_empty() => return vec![format!("{e}({high}) {anion}")],
                _ => {}
            }
        }
        if stem == "сернист" && !["chromium", "gold", "thallium", "platinum"].contains(e) {
            return vec![format!("{e}(II) sulfide")];
        }
    }
    if let Some((_, en)) = OF_BASES.iter().find(|x| x.0 == stem) {
        return inner(of).into_iter().take(8).map(|x| format!("{x} {en}")).collect();
    }
    let numbers = [("", ""), ("одно", "mono"), ("дву", "di"), ("двух", "di"), ("трех", "tri"), ("четырех", "tetra"), ("пяти", "penta"), ("шести", "hexa")];
    let Some((many, en)) = numbers.iter().find_map(|(n, many)| stem.strip_prefix(n).and_then(|s| ADJECTIVES.iter().find(|a| a.0 == s)).map(|a| (*many, a.1))) else { return Vec::new() };
    let mut out = Vec::new();
    if let Some(e) = ru::ELEMENTS.iter().find(|e| e.1 == of) {
        // "хлористая медь" is copper(I) chloride and "хлорная медь" copper(II) chloride: a halide
        // of such a metal is left alone, and so is iron.
        match metal(of, false) {
            Some(m) if m == e.0 || word.contains("кисл") => out.push(format!("{m} {many}{en}")),
            _ if !many.is_empty() => out.push(format!("{} {many}{en}", e.0)),
            _ => {}
        }
        return out;
    }
    if of.ends_with("ий") {
        out.extend(ru::readings(of).into_iter().filter(|x| x.ends_with("ium") && !x.contains(' ')).take(3).map(|x| format!("{x} {en}")));
    }
    for g in groups(of) {
        // "бромистый этилен" has a bromine atom at each end.
        if g.ends_with("ylene") && many.is_empty() {
            out.push(format!("{g} di{en}"));
        }
        out.push(format!("{g} {many}{en}"));
    }
    // "сернокислый гидразин".
    if out.is_empty() && stem.ends_with("кисл") {
        out.extend(inner(of).iter().filter(|b| !b.contains(' ') && b.ends_with("ine") && !makes_esters(b, en)).take(4).map(|b| format!("{b} {en}")));
    }
    out
}

/// What is made of an acid: "хлорангидрид бензойной кислоты", "диметиламид муравьиной кислоты",
/// "натриевая соль уксусной кислоты"; and "янтарный ангидрид".
fn of_acid(name: &str) -> Vec<String> {
    let acids = |genitive: &str| -> Vec<String> { ru::nominatives(genitive).iter().flat_map(|n| inner(n)).filter(|a| a.ends_with(" acid")).take(6).collect() };
    if let Some((metal, acid)) = name.split_once(" соль ") {
        let Some(stem) = adjective(metal) else { return Vec::new() };
        let Some((many, en)) = [("", "")].iter().chain(MANY).find_map(|(m, e)| stem.strip_prefix(m).and_then(|s| SALTS_OF.iter().find(|x| x.0 == s)).map(|x| (*e, x.1))) else { return Vec::new() };
        // "натриевая соль п-нитрофенола", "калиевая соль фталимида".
        if many.is_empty() && !acid.ends_with("кислоты") {
            let compounds: Vec<String> = ru::nominatives(acid).iter().flat_map(|n| inner(n)).filter(|x| !x.contains(' ')).take(6).collect();
            return compounds.iter().filter_map(|x| if x.ends_with("ol") { Some(format!("{en} {x}ate")) } else { ["imide", "saccharin"].iter().any(|e| x.ends_with(e)).then(|| format!("{en} {x}")) }).collect();
        }
        // ("динатриевая соль фосфорной кислоты" keeps a hydrogen atom.)
        let words: &[&str] = if many.is_empty() { &[""] } else { &["", "hydrogen "] };
        return words.iter().flat_map(|h| acids(acid).into_iter().filter_map(move |a| Some(format!("{many}{en} {h}{}", anion_of(&a)?)))).collect();
    }
    // "уксусно-муравьиный ангидрид", "смешанный ангидрид уксусной и муравьиной кислот".
    let two = name.strip_suffix(" ангидрид").and_then(|w| w.split_once("о-")).and_then(|(a, b)| Some((format!("{a}ая кислота"), format!("{}ая кислота", adjective(b)?))));
    let two = two.or_else(|| {
        let (a, b) = name.trim_start_matches("смешанный ").strip_prefix("ангидрид ")?.strip_suffix(" кислот")?.split_once(" и ")?;
        Some((format!("{}ая кислота", a.strip_suffix("ой")?), format!("{}ая кислота", b.strip_suffix("ой")?)))
    });
    if let Some((a, b)) = two {
        let acid = |word: &str| inner(word).iter().find_map(|x| x.strip_suffix(" acid").filter(|x| !x.contains(' ')).map(str::to_string));
        if let (Some(a), Some(b)) = (acid(&a), acid(&b)) {
            return vec![format!("{a} {b} anhydride")];
        }
    }
    if let Some(word) = name.strip_suffix(" диангидрид") {
        let Some(stem) = adjective(word) else { return Vec::new() };
        return inner(&format!("{stem}ая кислота")).iter().filter_map(|a| a.strip_suffix(" acid")).map(|a| format!("{a} dianhydride")).take(6).collect();
    }
    if let Some(word) = name.strip_suffix(" ангидрид") {
        let Some(stem) = adjective(word) else { return Vec::new() };
        return inner(&format!("{stem}ая кислота")).iter().filter_map(|a| a.strip_suffix(" acid")).map(|a| format!("{a} anhydride")).take(6).collect();
    }
    // The acid first: "никотиновой кислоты амид", "бензойной кислоты натриевая соль".
    if let Some((acid, class)) = name.split_once(" кислоты ") {
        return if class.contains("кислоты") { Vec::new() } else { of_acid(&format!("{class} {acid} кислоты")) };
    }
    let Some((class, acid)) = name.split_once(' ').filter(|x| x.1.ends_with("кислоты")) else { return Vec::new() };
    let mut classes: Vec<String> = DERIVATIVES.iter().filter(|x| x.0 == class).map(|x| x.1.to_string()).collect();
    if classes.is_empty() {
        classes.extend(class.strip_suffix("амид").into_iter().flat_map(groups).map(|g| format!("{g}amide")));
    }
    let acids = acids(acid);
    // "phenylphosphonic dichloride", "diphenylphosphinous chloride", "pyromellitic
    // dianhydride": no "acid" for these.
    let bare = |a: &str, c: &str| a.strip_suffix(" acid").filter(|s| c == "dianhydride" || ["phosphonic", "phosphinic", "phosphonous", "phosphinous"].iter().any(|e| s.ends_with(e))).map(str::to_string);
    classes.iter().flat_map(|c| acids.iter().flat_map(move |a| bare(a, c).map(|s| format!("{s} {c}")).into_iter().chain([format!("{a} {c}")]))).collect()
}

/// Esters named after their alcohol: "диацетат этиленгликоля", "ретинола ацетат",
/// "глицеринтриацетат", "диацетат бутан-1,4-диола".
fn of_alcohol(name: &str) -> Vec<String> {
    let anions = |word: &str| -> Vec<String> {
        let mut r = ru::readings(word);
        r.retain(|a| !a.contains(' ') && ["ate", "ite"].iter().any(|e| a.trim_end_matches([')', ']', '}']).ends_with(e)));
        r.truncate(4);
        r
    };
    let esters = |alcohols: Vec<String>, anions: Vec<String>| -> Vec<String> {
        let mut out = Vec::new();
        // ("diethylene glycol " comes with a blank.)
        for a in alcohols.iter().map(|a| a.trim_end()).filter(|a| a.ends_with("ol") || a.ends_with("glycerin") || *a == "hydroquinone").take(4) {
            // ("butane-1,4-diol diacetate" is the diacetate of "butane-1,4-diyl".)
            let group = a.strip_suffix("ol").filter(|g| g.trim_end_matches("di").trim_end_matches("tri").ends_with('-')).map(|g| format!("{g}yl"));
            out.extend(anions.iter().map(|e| format!("{} {e}", group.as_deref().unwrap_or(a))));
        }
        out
    };
    if let Some((first, second)) = name.split_once(' ') {
        // (The alcohol in the genitive stands behind the anion, or before it, as pharmacists
        // write it.)
        for (alcohol, anion) in [(second, first), (first, second)] {
            if anion.contains(' ') || !["ат", "ит"].iter().any(|e| anion.trim_end_matches([')', ']', '}']).ends_with(e)) {
                continue;
            }
            let out = esters(ru::nominatives(alcohol).iter().flat_map(|n| inner(n)).collect(), anions(anion));
            if !out.is_empty() {
                return out;
            }
        }
        return Vec::new();
    }
    if !["ат", "ит"].iter().any(|e| name.ends_with(e)) {
        return Vec::new();
    }
    for many in ["моно", "ди", "три", "тетра", "пента", "гекса"] {
        for (k, _) in name.match_indices(many) {
            let (alcohol, anion) = name.split_at(k);
            if ["ин", "ол", "оль", "ит", "хинон"].iter().any(|e| alcohol.ends_with(e)) {
                let out = esters(inner(alcohol), anions(anion));
                if !out.is_empty() {
                    return out;
                }
            }
        }
    }
    Vec::new()
}

/// Whether a name of this base and this anion is said of an ester: "этаноламинфосфат",
/// "тиаминфосфат", "дофаминсульфат".
fn makes_esters(base: &str, anion: &str) -> bool {
    const BASES: [&str; 10] = ["choline", "ethanolamine", "serine", "threonine", "tyrosine", "tyramine", "thiamine", "dopamine", "pyridoxine", "creatine"];
    ["phosphate", "sulfate"].iter().any(|e| anion.ends_with(e)) && BASES.iter().any(|e| base.ends_with(e))
}

/// Salts named after their base: "сульфат гидроксиламина", "новокаина гидрохлорид", "нитрат
/// гуанидина", "гидразинсульфат", "холинхлорид".
fn of_base(name: &str) -> Vec<String> {
    const WITH_HYDROGEN: [(&str, &str); 6] = [
        ("гидрохлорид", "hydrochloride"), ("гидробромид", "hydrobromide"), ("гидроиодид", "hydroiodide"), ("дигидрохлорид", "dihydrochloride"), ("дигидробромид", "dihydrobromide"), ("моногидрат", "monohydrate"),
    ];
    let base = |words: Vec<String>| -> Vec<String> { words.into_iter().filter(|b| !b.contains(' ') && (b.ends_with("ine") || crate::usualnames::compound(b).is_some())).take(4).collect() };
    let beside = |word: &str| -> Option<String> {
        let water = |n: &str| if n.is_empty() { Some("") } else { WATER.iter().find(|x| x.2 == n).map(|x| x.3) };
        WITH_HYDROGEN.iter().find(|x| x.0 == word).map(|x| x.1.to_string()).or_else(|| Some(format!("{}hydrate", water(word.strip_suffix("гидрат")?)?)))
    };
    let salts = |word: &str| -> Vec<String> { beside(word).map_or_else(|| anion_words(word), |w| vec![w]) };
    let mut out = Vec::new();
    if let Some((first, second)) = name.split_once(' ') {
        // "гидрохлорид метилового эфира глицина".
        if let (Some(acid), true) = (beside(first), second.contains("ового эфира ")) {
            return inner(&second.replacen("ового эфира ", "овый эфир ", 1)).into_iter().take(6).map(|x| format!("{x} {acid}")).collect();
        }
        for (of, class) in [(second, first), (first, second)] {
            // ("имипрамин гидрохлорид", as on a label.)
            if class == second && !of.contains(' ') && !of.ends_with('а') {
                out.extend(beside(class).into_iter().flat_map(|w| base(inner(of)).into_iter().map(move |b| format!("{b} {w}"))));
            }
            if class.contains(' ') || !of.ends_with('а') {
                continue;
            }
            let salts = salts(class);
            if salts.is_empty() {
                continue;
            }
            let bases = base(ru::nominatives(of).iter().flat_map(|n| inner(n)).collect());
            out.extend(bases.iter().flat_map(|b| salts.iter().filter(move |s| !makes_esters(b, s)).map(move |s| format!("{b} {s}"))));
        }
        return out;
    }
    for (k, _) in name.match_indices("ин") {
        let (head, class) = name.split_at(k + "ин".len());
        // ("…инацетат" may as well be an ester.)
        let choline = head.ends_with("холин") && ["хлорид", "бромид", "иодид", "гидроксид"].contains(&class);
        if choline || WITH_HYDROGEN.iter().any(|x| x.0 == class) || ["сульфат", "гидросульфат", "нитрат", "карбонат", "фосфат", "перхлорат"].contains(&class) {
            let bases = base(inner(head));
            out.extend(bases.iter().flat_map(|b| salts(class).into_iter().filter(move |s| !makes_esters(b, s)).map(move |s| format!("{b} {s}"))));
        }
    }
    out
}

/// How much water a hydrate has: "5-водный", "пятиводный", "пентагидрат".
const WATER: [(&str, &str, &str, &str); 12] = [
    ("1-", "одно", "моно", "mono"), ("2-", "дву", "ди", "di"), ("3-", "трех", "три", "tri"), ("4-", "четырех", "тетра", "tetra"), ("5-", "пяти", "пента", "penta"), ("6-", "шести", "гекса", "hexa"),
    ("7-", "семи", "гепта", "hepta"), ("8-", "восьми", "окта", "octa"), ("9-", "девяти", "нона", "nona"), ("10-", "десяти", "дека", "deca"), ("12-", "двенадцати", "додека", "dodeca"), ("18-", "восемнадцати", "октадека", "octadeca"),
];

/// Salts of a metal whose state goes without saying: "сульфат меди", "хлорид никеля", "меди
/// ацетат", "пентагидрат сульфата меди". Not where the metal has another salt of the kind:
/// "хлорид меди", "сульфат железа".
fn usual_state(name: &str) -> Vec<String> {
    let Some((first, second)) = name.split_once(' ') else { return Vec::new() };
    if let Some(n) = first.strip_suffix("гидрат") {
        let (Some((.., many)), Some((anion, metal))) = (WATER.iter().find(|x| x.2 == n), second.split_once(' ')) else { return Vec::new() };
        return ru::nominatives(anion).iter().flat_map(|a| usual_state(&format!("{a} {metal}"))).map(|x| format!("{x} {many}hydrate")).collect();
    }
    let mut out = Vec::new();
    for (anion, of) in [(first, second), (second, first)] {
        let Some(e) = ru::ELEMENTS.iter().find(|e| e.2 == of && e.0 != "mercury") else { continue };
        // (The thiocyanate on the shelf is that of copper(I).)
        for a in anion_words(anion).into_iter().filter(|a| e.0 != "copper" || !a.ends_with("cyanate")) {
            if a.ends_with("ate") || a.ends_with("ite") || a == "hydroxide" {
                out.extend(metal(of, true).filter(|m| m.contains('(')).map(|m| format!("{m} {a}")));
            } else if !a.ends_with("oxide") {
                out.extend(STATES.iter().find(|x| x.0 == e.0 && x.2.is_empty()).map(|x| format!("{}({}) {a}", x.0, x.1)));
            }
        }
    }
    out
}

/// Names as they stand on the labels of reagents, the noun first: "натрий хлористый", "кислота
/// серная", "медь сернокислая 5-водная", "натрий углекислый кислый", "железо(III) хлорид
/// 6-водный".
fn noun_first(name: &str) -> Vec<String> {
    let mut words: Vec<&str> = name.split(' ').collect();
    let mut water = String::new();
    if words.last().and_then(|w| adjective(w)).is_some_and(|w| w == "безводн" || w == "ледян") {
        words.pop();
    } else if let Some(n) = words.last().and_then(|w| w.strip_suffix("гидрат").or_else(|| adjective(w)?.strip_suffix("водн"))) {
        let Some((.., many)) = WATER.iter().find(|x| [x.0, x.1, x.2].contains(&n)) else { return Vec::new() };
        water = format!(" {many}hydrate");
        words.pop();
    }
    if words.len() < 2 {
        return Vec::new();
    }
    // ("натрий" ends as an adjective does.)
    let quality = |w: &str| adjective(w).is_some() && !w.ends_with("аммоний") && !ru::ELEMENTS.iter().any(|e| e.1 == w);
    let mut out = Vec::new();
    if !quality(words[0]) && words[1..].iter().all(|w| quality(w)) {
        out = inner(&words.iter().rev().copied().collect::<Vec<_>>().join(" "));
    } else if let [first, second] = words[..] {
        // "кобальт(II) нитрат 6-водный", "калия гидроокись".
        let (metal, state) = first.find('(').map_or((first, ""), |k| first.split_at(k));
        if let Some(e) = ru::ELEMENTS.iter().find(|e| e.1 == metal || e.2 == metal) {
            let anions = if second == "гидроокись" { vec!["hydroxide".to_string()] } else { anion_words(second) };
            out.extend(anions.iter().map(|a| format!("{}{state} {a}", e.0)));
        }
    }
    if out.is_empty() && !water.is_empty() {
        out = inner(&words.join(" "));
    }
    out.truncate(12);
    out.into_iter().map(|x| format!("{x}{water}")).collect()
}

/// Derivatives of aldehydes and ketones: "оксим ацетона", "ацетоноксим", "фенилгидразон
/// ацетона", "диэтилацеталь ацетальдегида".
fn of_carbonyl(name: &str) -> Vec<String> {
    const WORDS: [(&str, &str); 7] = [("оксим", "oxime"), ("тиосемикарбазон", "thiosemicarbazone"), ("семикарбазон", "semicarbazone"), ("гидразон", "hydrazone"), ("ацеталь", "acetal"), ("кеталь", "ketal"), ("азин", "azine")];
    let named = |word: &str| -> Vec<String> {
        let Some((head, en)) = WORDS.iter().find_map(|(r, e)| Some((word.strip_suffix(r)?, *e))) else { return Vec::new() };
        match en {
            _ if head.is_empty() => vec![en.to_string()],
            "hydrazone" => groups(head).into_iter().map(|g| format!("{g}hydrazone")).collect(),
            "acetal" | "ketal" => groups(head).into_iter().map(|g| format!("{g} {en}")).collect(),
            _ => Vec::new(),
        }
    };
    if let Some((word, of)) = name.split_once(' ') {
        let classes = named(word);
        if classes.is_empty() {
            return Vec::new();
        }
        let compounds: Vec<String> = ru::nominatives(of).iter().flat_map(|n| inner(n)).take(8).collect();
        return classes.iter().flat_map(|c| compounds.iter().map(move |x| format!("{x} {c}"))).collect();
    }
    let Some((head, en)) = [("оксим", "oxime"), ("тиосемикарбазон", "thiosemicarbazone"), ("семикарбазон", "semicarbazone")].iter().find_map(|(r, e)| Some((name.strip_suffix(r)?, *e))) else { return Vec::new() };
    let head = head.trim_end_matches('-');
    if head.is_empty() { Vec::new() } else { inner(head).into_iter().take(8).map(|x| format!("{x} {en}")).collect() }
}

/// Alcohols, ethers of alcohols and aldehydes in words: "метиловый спирт", "диметиловый эфир
/// этиленгликоля", "4-нитробензойный альдегид".
fn in_words(name: &str) -> Vec<String> {
    if let Some(g) = name.strip_suffix("овый спирт") {
        return groups(g).into_iter().map(|g| format!("{g} alcohol")).collect();
    }
    if let Some((g, alcohol)) = name.split_once("овый эфир ") {
        let groups: Vec<String> = match g.strip_prefix("моно") {
            Some(one) => groups(one).into_iter().map(|g| format!("mono{g}")).collect(),
            None => groups(g),
        };
        let alcohols: Vec<String> = ru::nominatives(alcohol).iter().flat_map(|n| inner(n)).filter(|a| !a.ends_with(" acid")).take(6).collect();
        return alcohols.iter().flat_map(|a| groups.iter().map(move |g| format!("{a} {g} ether"))).collect();
    }
    if let Some(stem) = name.strip_suffix("ный альдегид") {
        let word = [("бензой", "бензальдегид"), ("уксус", "ацетальдегид")].iter().find_map(|(a, w)| Some(format!("{}{w}", stem.strip_suffix(a)?)));
        return word.map(|w| ru::readings(&w)).unwrap_or_default();
    }
    Vec::new()
}

/// English readings of a name of this kind (in small letters, "е" for "ё", "иод" for "йод").
pub fn readings(name: &str) -> Vec<String> {
    static TABLE: OnceLock<HashMap<&'static str, &'static str>> = OnceLock::new();
    if let Some(en) = TABLE.get_or_init(|| WHOLE.iter().filter(|x| !x.1.is_empty()).copied().collect()).get(name) {
        return vec![en.to_string()];
    }
    if let Some(en) = crate::usualnames::from_russian(name) {
        return vec![en.to_string()];
    }
    // "Boc-L-аланин", "N-Fmoc-глицин": the letters of a protecting group.
    if let Some((k, _)) = ["Boc-", "Fmoc-", "Cbz-"].iter().find_map(|p| name.find(p).map(|k| (k + p.len(), p))).filter(|x| name[..x.0].is_ascii()) {
        return inner(&name[k..]).into_iter().take(6).map(|r| format!("{}{r}", &name[..k])).collect();
    }
    // "нафталинсульфокислота-2", "пиридинкарбоновая кислота-3": the number comes last.
    if let Some((word, at)) = name.rsplit_once('-').filter(|(w, at)| w.ends_with("кислота") && at.starts_with(|c: char| c.is_ascii_digit()) && at.chars().all(|c| c.is_ascii_digit() || c == ',')) {
        for end in ["дисульфокислота", "дисульфоновая кислота", "дикарбоновая кислота", "сульфокислота", "сульфоновая кислота", "карбоновая кислота"] {
            if let Some(head) = word.strip_suffix(end) {
                return inner(&format!("{head}-{at}-{end}"));
            }
        }
    }
    let mut out = complexes(name);
    out.extend(one_place(name));
    // "глюкозо-6-фосфат", "фруктозо-1,6-бисфосфат": the sugar's name as the first part of a word.
    if let Some(k) = name.find("озо-").filter(|k| name[k + "озо-".len()..].starts_with(|c: char| c.is_ascii_digit()) && (name.ends_with("фосфат") || name.ends_with("сульфат"))) {
        out.extend(inner(&format!("{}оза-{}", &name[..k], &name[k + "озо-".len()..])));
    }
    // "этилсерная кислота", "лаурилсерная кислота": the half ester.
    if let Some(g) = name.strip_suffix("серная кислота").map(|g| g.strip_prefix("моно").unwrap_or(g)).filter(|g| g.ends_with("ил")) {
        out.extend(groups(g).into_iter().map(|g| format!("{g} hydrogen sulfate")));
    }
    // "4-иодотолуол", "(диацетоксииодо)бензол", "2-хлороэтанол": the halogen with a vowel.
    let short = [("иодо", "иод"), ("бромо", "бром"), ("хлоро", "хлор"), ("фторо", "фтор")].iter().fold(name.to_string(), |t, (long, plain)| t.replace(long, plain));
    if short != name && !name.contains("иодони") {
        out.extend(inner(&short));
    }
    if let Some(new) = old_hydroxy(name) {
        out.extend(inner(&new));
    }
    // "O,O-диэтилхлортиофосфат".
    if let Some(head) = name.strip_suffix("хлортиофосфат") {
        out.extend(groups(head.trim_start_matches("o,o-").trim_start_matches("O,O-")).into_iter().map(|g| format!("{g} phosphorochloridothioate")));
    }
    // "этилат натрия".
    if let Some((anion, cation)) = name.split_once(' ') {
        // "этилксантогенат калия".
        if let (Some(head), Some(m)) = (anion.strip_suffix("ксантогенат"), metal(cation, true)) {
            out.extend(groups(head).into_iter().map(|g| format!("{m} O-{g} carbonodithioate")));
        }
        // (With their number, "тетраизопропилат титана", as well.)
        let counted = MANY.iter().find_map(|(r, e)| Some((*e, ALKOXIDES.iter().find(|x| Some(x.0) == anion.strip_prefix(r).map(|a| a.trim_start_matches('-')))?.1)));
        if let Some((many, en)) = ALKOXIDES.iter().find(|x| x.0 == anion).map(|x| ("", x.1)).or(counted) {
            let (word, state) = cation.find('(').map_or((cation, ""), |k| cation.split_at(k));
            let en = if many.is_empty() || !en.contains('-') { format!("{many}{en}") } else { format!("{many}({en})") };
            out.extend(ru::ELEMENTS.iter().filter(|e| e.2 == word).map(|e| format!("{}{state} {en}", e.0)));
            return out;
        }
        // "пинаколиновый эфир фенилборной кислоты".
        if let Some(acid) = ["пинаколиновый", "пинаколовый", "пинаконовый"].iter().find_map(|w| name.strip_prefix(w)?.strip_prefix(" эфир ")) {
            return ru::nominatives(acid).iter().flat_map(|n| inner(n)).filter(|a| a.ends_with(" acid")).take(4).map(|a| format!("{a} pinacol ester")).collect();
        }
        out.extend(by_adjective(name));
        out.extend(of_acid(name));
        out.extend(of_carbonyl(name));
        out.extend(in_words(name));
        out.extend(of_group(name));
        out.extend(of_alcohol(name));
        out.extend(of_base(name));
        out.extend(noun_first(name));
        out.extend(usual_state(name));
        // "тетрабутиламмоний бромид", "метилмагний бромид".
        if !cation.contains(' ') && CLASSES.iter().any(|x| x.0 == cation) {
            out.extend(glued(name));
        }
        out.extend(one_of(name));
        return out;
    }
    // "бензолсульфохлорид", "п-толуолсульфамид".
    for (old, new) in [("сульфохлорид", "сульфонилхлорид"), ("сульфофторид", "сульфонилфторид"), ("сульфамид", "сульфонамид")] {
        if let Some(head) = name.strip_suffix(old).filter(|h| !h.is_empty()) {
            out.extend(ru::readings(&format!("{head}{new}")));
        }
    }
    out.extend(glued(name));
    out.extend(of_carbonyl(name));
    out.extend(of_alcohol(name));
    out.extend(of_base(name));
    out.extend(one_of(name));
    out
}

/// Complexes and their salts with ligands under their older names: "тетрахлороплатинат(II)
/// калия", "хлорид пентаамминхлорокобальта(III)", "тетраамминмедь(II) сульфат".
fn complexes(name: &str) -> Vec<String> {
    let read = |word: &str, genitive: bool| crate::readcomplex::from_russian(word, genitive, ru::ELEMENTS);
    let Some((first, second)) = name.split_once(' ') else { return read(name, false).into_iter().collect() };
    let mut out = Vec::new();
    for (a, b) in [(first, second), (second, first)] {
        // The anion is the complex; its cation is a metal, or a complex as well.
        if let Some(anion) = read(a, false).filter(|x| x.trim_end_matches(')').rsplit('(').next_back().is_some_and(|h| h.ends_with("ate"))) {
            let metal = ru::ELEMENTS.iter().find(|e| e.2 == b).map(|e| e.0.to_string());
            out.extend(metal.or_else(|| read(b, true)).map(|cation| format!("{cation} {anion}")));
        }
        for genitive in [true, false] {
            if let Some(cation) = read(b, genitive).filter(|_| genitive || a == second) {
                out.extend(anion_words(a).into_iter().map(|anion| format!("{cation} {anion}")));
                // "дихлорид бис(трифенилфосфин)палладия(II)": the reader checks the number.
                for (ru, en) in [("ди", "di"), ("три", "tri"), ("тетра", "tetra")] {
                    out.extend(a.strip_prefix(ru).map(anion_words).unwrap_or_default().into_iter().map(|anion| format!("{cation} {en}{anion}")));
                }
            }
        }
    }
    out
}

/// "п-оксибензойная кислота", "2,4-диоксиацетофенон": "окси" is the older word for "гидрокси"
/// where no group stands before it to make it an ether.
fn old_hydroxy(name: &str) -> Option<String> {
    let mut out = String::with_capacity(name.len() + 16);
    let mut rest = name;
    while let Some(k) = rest.find("окси") {
        let (head, tail) = rest.split_at(k);
        out.push_str(head);
        let before = ["ди", "три", "тетра"].iter().find_map(|m| out.strip_suffix(m)).unwrap_or(&out);
        // (Not in "оксид", but in "4,4′-диоксидифенилметан".)
        let after = &tail["окси".len()..];
        let oxide = after.starts_with('д') && !after.starts_with("ди");
        // ("хлороксихинолин"; but "иодокси" is the group of iodoxybenzoic acid.)
        let halogen = ["хлор", "бром", "фтор"].iter().any(|h| before.ends_with(h)) && !after.starts_with([')', 'м', 'и']);
        let free = !oxide && (halogen || before.chars().last().is_none_or(|c| !c.is_alphabetic()));
        out.push_str(if free { "гидрокси" } else { "окси" });
        rest = &tail["окси".len()..];
    }
    out.push_str(rest);
    (out != name).then_some(out)
}

/// "монохлоруксусная кислота", "моноэтаноламин": the "mono" that is as well left out. Not where
/// it says that one place of several is meant: "моноэтиловый эфир малоновой кислоты",
/// "моноамид щавелевой кислоты", "мононатрийфосфат".
fn one_of(name: &str) -> Vec<String> {
    let Some(k) = name.find("моно") else { return Vec::new() };
    let after = &name[k + "моно".len()..];
    let metal = FIRST_METALS.iter().map(|x| x.0).chain(["аммоний", "магний", "кальций", "барий"]).any(|m| after.starts_with(m));
    if metal || name.ends_with(" кислоты") || [" эфир", " соль "].iter().any(|w| name.contains(w)) {
        return Vec::new();
    }
    // ("монометиланилин": the group is on nitrogen.)
    const ON_N: [&str; 12] = ["метил", "этил", "пропил", "изопропил", "бутил", "изобутил", "втор-бутил", "трет-бутил", "аллил", "бензил", "гексил", "октил"];
    if k == 0 && after.strip_suffix("анилин").is_some_and(|g| ON_N.contains(&g)) {
        return inner(&format!("N-{after}"));
    }
    // ("моно(2-этилгексил)фталат": one place of two, as `one_place` reads it, and never both.)
    // ("моноэтилгидромалонат" says it twice.)
    let twice = ["илгидро", "ил)гидро", "илдигидро", "ил)дигидро"].iter().any(|w| after.contains(w));
    if name.ends_with("ат") && after.contains("ил") && !twice {
        return Vec::new();
    }
    inner(&name.replace("моно", ""))
}

/// One place of an acid with several, the others keeping their hydrogen atoms:
/// "моноэтиловый эфир малоновой кислоты", "моноэтилмалонат", "мононатриевая соль щавелевой
/// кислоты", "кислая калиевая соль фталевой кислоты", "моноамид янтарной кислоты".
fn one_place(name: &str) -> Vec<String> {
    const AMIDES: [(&str, &str); 6] = [("oxalic", "oxamic"), ("malonic", "malonamic"), ("succinic", "succinamic"), ("maleic", "maleamic"), ("fumaric", "fumaramic"), ("phthalic", "phthalamic")];
    let Some(rest) = name.strip_prefix("моно").or_else(|| name.strip_prefix("кислая ").filter(|r| r.contains(" соль "))) else { return Vec::new() };
    let acids = |genitive: &str| -> Vec<String> { ru::nominatives(genitive).iter().flat_map(|n| inner(n)).filter(|a| a.ends_with(" acid")).take(4).collect() };
    // (The English reader takes the number of hydrogen atoms that fits the acid, and no other.)
    let left = |first: &[String], anions: &[String]| -> Vec<String> { ["trihydrogen", "dihydrogen", "hydrogen"].iter().flat_map(|h| first.iter().flat_map(move |g| anions.iter().map(move |a| format!("{g} {h} {a}")))).collect() };
    if let Some((g, acid)) = rest.split_once("овый эфир ") {
        return left(&groups(g), &acids(acid).iter().filter_map(|a| anion_of(a)).collect::<Vec<_>>());
    }
    if let Some((metal, acid)) = rest.split_once(" соль ") {
        let Some((_, en)) = adjective(metal).and_then(|m| SALTS_OF.iter().find(|x| x.0 == m)) else { return Vec::new() };
        return left(&[en.to_string()], &acids(acid).iter().filter_map(|a| anion_of(a)).collect::<Vec<_>>());
    }
    if let Some(acid) = rest.strip_prefix("амид ") {
        return acids(acid).iter().filter_map(|a| AMIDES.iter().find(|x| a.strip_suffix(" acid") == Some(x.0))).map(|x| format!("{} acid", x.1)).collect();
    }
    if rest.contains(' ') || !rest.ends_with("ат") {
        return Vec::new();
    }
    let mut out = Vec::new();
    let rest = rest.trim_start_matches('-');
    for (k, _) in rest.match_indices("ил") {
        let end = k + "ил".len();
        let (g, acid) = rest.split_at(end + usize::from(rest[end..].starts_with(')')));
        let anions = anion_words(acid.trim_start_matches('-'));
        if !anions.is_empty() {
            out.extend(left(&groups(g), &anions));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    /// Each name read as typed is the compound of the SMILES beside it.
    fn all_read(names: &[(&str, &str)]) {
        let wrong: Vec<String> = names
            .iter()
            .filter_map(|(name, smiles)| {
                let want = crate::formats::parse_smiles(smiles).unwrap();
                match crate::names::typed_name(name) {
                    Ok(d) if crate::names::same_structure(&crate::formats::expand_labels(&d), &want) => None,
                    Ok(d) => Some(format!("{name}: read as {}", crate::formats::write_smiles(&d))),
                    Err(_) => Some(format!("{name}: not read")),
                }
            })
            .collect();
        assert!(wrong.is_empty(), "{wrong:#?}");
    }

    #[test]
    fn older_and_spoken_russian_names_are_read() {
        all_read(&[
            // Alcohols, aldehydes, ketones, ethers.
            ("метиловый спирт", "CO"),
            ("Изопропиловый спирт", "CC(C)O"),
            ("коричный спирт", "OCC=Cc1ccccc1"),
            ("уксусный альдегид", "CC=O"),
            ("4-нитробензойный альдегид", "O=Cc1ccc(cc1)[N+](=O)[O-]"),
            ("метилэтилкетон", "CCC(C)=O"),
            ("дифенилкетон", "O=C(c1ccccc1)c1ccccc1"),
            ("диметиловый эфир этиленгликоля", "COCCOC"),
            ("монобутиловый эфир диэтиленгликоля", "CCCCOCCOCCO"),
            ("диэтилацеталь ацетальдегида", "CCOC(C)OCC"),
            ("оксим ацетона", "CC(C)=NO"),
            ("ацетоноксим", "CC(C)=NO"),
            ("фенилгидразон ацетона", "CC(C)=NNc1ccccc1"),
            // Halides and other compounds named by a class.
            ("хлористый метил", "CCl"),
            ("йодистый метил", "CI"),
            ("бромистый этилен", "BrCCBr"),
            ("четыреххлористый углерод", "ClC(Cl)(Cl)Cl"),
            ("треххлористый фосфор", "ClP(Cl)Cl"),
            ("бензилхлорид", "ClCc1ccccc1"),
            ("метиленхлорид", "ClCCl"),
            ("триметилсилилхлорид", "C[Si](C)(C)Cl"),
            ("метил-трет-бутилсульфид", "CSC(C)(C)C"),
            ("дифенилдисульфид", "c1ccccc1SSc1ccccc1"),
            ("фенилизоцианат", "O=C=Nc1ccccc1"),
            ("изоцианат метила", "CN=C=O"),
            ("окись этилена", "C1CO1"),
            ("окись трифенилфосфина", "O=P(c1ccccc1)(c1ccccc1)c1ccccc1"),
            ("перекись бензоила", "O=C(OOC(=O)c1ccccc1)c1ccccc1"),
            ("гидропероксид трет-бутила", "CC(C)(C)OO"),
            // What is made of an acid.
            ("амид уксусной кислоты", "CC(N)=O"),
            ("диметиламид муравьиной кислоты", "CN(C)C=O"),
            ("анилид бензойной кислоты", "O=C(Nc1ccccc1)c1ccccc1"),
            ("нитрил акриловой кислоты", "C=CC#N"),
            ("гидразид бензойной кислоты", "NNC(=O)c1ccccc1"),
            ("хлорангидрид бензойной кислоты", "O=C(Cl)c1ccccc1"),
            ("дихлорангидрид адипиновой кислоты", "O=C(Cl)CCCCC(=O)Cl"),
            ("динитрил малоновой кислоты", "N#CCC#N"),
            ("диамид щавелевой кислоты", "NC(=O)C(N)=O"),
            ("имид янтарной кислоты", "O=C1CCC(=O)N1"),
            ("хлорангидрид п-толуолсульфокислоты", "Cc1ccc(cc1)S(=O)(=O)Cl"),
            ("ангидрид уксусной кислоты", "CC(=O)OC(C)=O"),
            ("ангидрид бензолсульфоновой кислоты", "O=S(=O)(OS(=O)(=O)c1ccccc1)c1ccccc1"),
            ("янтарный ангидрид", "O=C1CCC(=O)O1"),
            ("натриевая соль уксусной кислоты", "[Na+].CC(=O)[O-]"),
            ("динатриевая соль щавелевой кислоты", "[Na+].[Na+].[O-]C(=O)C(=O)[O-]"),
            ("бензолсульфохлорид", "O=S(=O)(Cl)c1ccccc1"),
            ("монохлоруксусная кислота", "OC(=O)CCl"),
            // Salts and compounds of metals.
            ("солянокислый анилин", "Nc1ccccc1.Cl"),
            ("уксуснокислый натрий", "[Na+].CC(=O)[O-]"),
            ("хлористый аммоний", "[NH4+].[Cl-]"),
            ("тетрабутиламмонийбромид", "CCCC[N+](CCCC)(CCCC)CCCC.[Br-]"),
            ("метилат натрия", "[Na+].C[O-]"),
            ("изопропилат алюминия", "[Al+3].CC(C)[O-].CC(C)[O-].CC(C)[O-]"),
            ("н-бутиллитий", "[Li]CCCC"),
            ("метилмагнийбромид", "C[Mg]Br"),
            ("бутандиоат калия-натрия", "[K+].[Na+].[O-]C(=O)CCC(=O)[O-]"),
            ("сегнетова соль", "[K+].[Na+].OC(C(O)C(=O)[O-])C(=O)[O-]"),
            // Hydroxylamines, usual names, "ё" and "йод".
            ("О-метилгидроксиламин", "CON"),
            ("N,O-диметилгидроксиламин", "CNOC"),
            ("п-крезол", "Cc1ccc(O)cc1"),
            ("β-нафтол", "Oc1ccc2ccccc2c1"),
            ("фурфурол", "O=Cc1ccco1"),
            ("акролеин", "C=CC=O"),
            ("пентаэритрит", "OCC(CO)(CO)CO"),
            ("йодоформ", "IC(I)I"),
            ("трёххлористый фосфор", "ClP(Cl)Cl"),
        ]);
    }

    /// Salts, reagents and older names of inorganic compounds.
    #[test]
    fn names_of_the_laboratory_are_read() {
        all_read(&[
            // Acids by their usual names, and what is made of them.
            ("энантат натрия", "[Na+].CCCCCCC(=O)[O-]"),
            ("диэтилсебацат", "CCOC(=O)CCCCCCCCC(=O)OCC"),
            ("стеароилхлорид", "CCCCCCCCCCCCCCCCCC(=O)Cl"),
            ("этанпероксовая кислота", "CC(=O)OO"),
            ("уксусно-муравьиный ангидрид", "CC(=O)OC=O"),
            ("смешанный ангидрид уксусной и муравьиной кислот", "CC(=O)OC=O"),
            ("диангидрид пиромеллитовой кислоты", "O=C1OC(=O)c2cc3C(=O)OC(=O)c3cc12"),
            ("триэтиловый эфир ортомуравьиной кислоты", "CCOC(OCC)OCC"),
            // The noun first, as on the labels of reagents.
            ("натрий хлористый", "[Na+].[Cl-]"),
            ("калий йодистый", "[K+].[I-]"),
            ("натрий углекислый кислый", "[Na+].OC(=O)[O-]"),
            ("медь сернокислая 5-водная", "[Cu+2].[O-]S(=O)(=O)[O-].O.O.O.O.O"),
            ("натрий сернокислый безводный", "[Na+].[Na+].[O-]S(=O)(=O)[O-]"),
            ("натрий сернокислый десятиводный", "[Na+].[Na+].[O-]S(=O)(=O)[O-].O.O.O.O.O.O.O.O.O.O"),
            ("пентагидрат сульфата меди", "[Cu+2].[O-]S(=O)(=O)[O-].O.O.O.O.O"),
            ("железо(III) хлорид 6-водный", "[Fe+3].[Cl-].[Cl-].[Cl-].O.O.O.O.O.O"),
            ("натрий фосфорнокислый двузамещенный", "[Na+].[Na+].OP(=O)([O-])[O-]"),
            ("кислота 4-аминобензойная", "Nc1ccc(cc1)C(=O)O"),
            ("кислота лимонная моногидрат", "OC(=O)CC(O)(CC(=O)O)C(=O)O.O"),
            ("спирт изопропиловый", "CC(C)O"),
            ("гидразин сернокислый", "NN.OS(O)(=O)=O"),
            // Salts of phenols and imides, oxides of amines.
            ("натриевая соль п-нитрофенола", "[Na+].[O-]c1ccc(cc1)[N+](=O)[O-]"),
            ("калиевая соль фталимида", "[K+].O=C1[N-]C(=O)c2ccccc12"),
            ("окись триметиламина", "C[N+](C)(C)[O-]"),
            ("этиловый эфир угольной кислоты", "CCOC(=O)OCC"),
            // One place of an acid with several.
            ("моноэтиловый эфир малоновой кислоты", "CCOC(=O)CC(=O)O"),
            ("монометилтерефталат", "COC(=O)c1ccc(cc1)C(=O)O"),
            ("мононатриевая соль щавелевой кислоты", "[Na+].[O-]C(=O)C(=O)O"),
            ("кислая калиевая соль фталевой кислоты", "[K+].[O-]C(=O)c1ccccc1C(=O)O"),
            ("динатриевая соль фосфорной кислоты", "[Na+].[Na+].OP(=O)([O-])[O-]"),
            ("мононатрийфосфат", "[Na+].OP(=O)(O)[O-]"),
            ("моноамид щавелевой кислоты", "NC(=O)C(=O)O"),
            ("монохлоруксусная кислота", "OC(=O)CCl"),
            // Hydrides and other reagents, also in one word.
            ("боргидрид натрия", "[Na+].[BH4-]"),
            ("натрийборгидрид", "[Na+].[BH4-]"),
            ("литийалюминийгидрид", "[Li+].[AlH4-]"),
            ("триацетоксиборгидрид натрия", "[Na+].CC(=O)O[BH-](OC(C)=O)OC(C)=O"),
            ("тетрабутиламмонийперхлорат", "CCCC[N+](CCCC)(CCCC)CCCC.[O-]Cl(=O)(=O)=O"),
            ("дибутилоловодилаурат", "CCCC[Sn](CCCC)(OC(=O)CCCCCCCCCCC)OC(=O)CCCCCCCCCCC"),
            ("гидрид трибутилолова", "CCCC[SnH](CCCC)CCCC"),
            // Salts named after their base.
            ("сульфат гидразина", "NN.OS(O)(=O)=O"),
            ("новокаина гидрохлорид", "CCN(CC)CCOC(=O)c1ccc(N)cc1.Cl"),
            ("холинхлорид", "C[N+](C)(C)CCO.[Cl-]"),
            // The state of the metal in the word.
            ("хлористая медь", "[Cu+].[Cl-]"),
            ("хлорная медь", "[Cu+2].[Cl-].[Cl-]"),
            ("закись железа", "[Fe+2].[O-2]"),
            ("окись железа", "[Fe+3].[Fe+3].[O-2].[O-2].[O-2]"),
            ("хлористый никель", "[Ni+2].[Cl-].[Cl-]"),
            ("сернистый свинец", "[Pb+2].[S-2]"),
            ("сульфат меди", "[Cu+2].[O-]S(=O)(=O)[O-]"),
            ("хлорид палладия", "[Pd+2].[Cl-].[Cl-]"),
            ("тетраизопропилат титана", "[Ti+4].CC(C)[O-].CC(C)[O-].CC(C)[O-].CC(C)[O-]"),
            ("октоат олова", "[Sn+2].CCCCC(CC)C(=O)[O-].CCCCC(CC)C(=O)[O-]"),
            ("трифлат меди", "[Cu+2].[O-]S(=O)(=O)C(F)(F)F.[O-]S(=O)(=O)C(F)(F)F"),
            ("кислый сернокислый калий", "[K+].OS(=O)(=O)[O-]"),
            ("бихромат калия", "[K+].[K+].[O-][Cr](=O)(=O)O[Cr](=O)(=O)[O-]"),
            ("пятиокись фосфора", "O=P(=O)OP(=O)=O"),
            ("медный купорос", "[Cu+2].[O-]S(=O)(=O)[O-].O.O.O.O.O"),
            ("ДМФ", "CN(C)C=O"),
        ]);
        // More than one compound has these names, or they are said of another one: the last two
        // are esters.
        for name in ["бензилат натрия", "хлорид железа", "хлорид меди", "сульфат железа", "оксид марганца", "окись никеля", "роданистое железо", "монохлорангидрид щавелевой кислоты", "этаноламинфосфат", "тиаминфосфат"] {
            assert!(crate::names::typed_name(name).is_err(), "{name}");
        }
    }

    /// Usual parents and groups with others on them, "окси" for "гидрокси", oxides of rings.
    #[test]
    fn usual_russian_parents_with_groups_are_read() {
        all_read(&[
            ("1-адамантиламин", "NC12CC3CC(CC(C3)C1)C2"),
            ("4-хлорстирол", "C=Cc1ccc(Cl)cc1"),
            ("п-метоксиацетофенон", "COc1ccc(cc1)C(C)=O"),
            ("4-нитроанизол", "COc1ccc(cc1)[N+](=O)[O-]"),
            ("4-нитрокоричная кислота", "OC(=O)C=Cc1ccc(cc1)[N+](=O)[O-]"),
            ("5-хлорсалициловая кислота", "OC(=O)c1cc(Cl)ccc1O"),
            ("2,3-дибромянтарная кислота", "OC(=O)C(Br)C(Br)C(=O)O"),
            ("м-хлорнадбензойная кислота", "OOC(=O)c1cccc(Cl)c1"),
            ("γ-аминомасляная кислота", "NCCCC(=O)O"),
            ("5-фторурацил", "O=c1[nH]cc(F)c(=O)[nH]1"),
            ("7-гидрокси-4-метилкумарин", "Cc1cc(=O)oc2cc(O)ccc12"),
            ("2-метил-1,4-нафтохинон", "CC1=CC(=O)c2ccccc2C1=O"),
            ("5,5-дифенилгидантоин", "O=C1NC(=O)C(N1)(c1ccccc1)c1ccccc1"),
            ("3,5-диметилизоксазол", "Cc1cc(C)on1"),
            ("2-меркаптобензотиазол", "Sc1nc2ccccc2s1"),
            ("2-(метилтио)бензойная кислота", "CSc1ccccc1C(=O)O"),
            ("4-ацетоксибензойная кислота", "CC(=O)Oc1ccc(cc1)C(=O)O"),
            ("4-морфолинобензальдегид", "O=Cc1ccc(cc1)N1CCOCC1"),
            ("N-(2-пиридил)ацетамид", "CC(=O)Nc1ccccn1"),
            ("1-нафтилуксусная кислота", "OC(=O)Cc1cccc2ccccc12"),
            ("дифенилкарбинол", "OC(c1ccccc1)c1ccccc1"),
            ("1,3-бутадиен", "C=CC=C"),
            ("18-краун-6", "C1COCCOCCOCCOCCOCCO1"),
            // Whole names.
            ("ε-капролактам", "O=C1CCCCCN1"),
            ("сахарин", "O=C1NS(=O)(=O)c2ccccc12"),
            ("меламин", "Nc1nc(N)nc(N)n1"),
            ("диазоуксусный эфир", "CCOC(=O)C=[N+]=[N-]"),
            ("метилендиакриламид", "C=CC(=O)NCNC(=O)C=C"),
            ("трибутилоловогидрид", "CCCC[SnH](CCCC)CCCC"),
            // The older "окси".
            ("п-оксибензойная кислота", "OC(=O)c1ccc(O)cc1"),
            ("2,4-диоксиацетофенон", "CC(=O)c1ccc(O)cc1O"),
            ("4-метокси-3-оксибензальдегид", "COc1ccc(C=O)cc1O"),
            ("4,4′-диоксидифенилметан", "Oc1ccc(cc1)Cc1ccc(O)cc1"),
            ("оксид стирола", "C1OC1c1ccccc1"),
            // Esters named after their alcohol.
            ("диацетат этиленгликоля", "CC(=O)OCCOC(C)=O"),
            ("триацетат глицерина", "CC(=O)OCC(OC(C)=O)COC(C)=O"),
            ("глицеринтриацетат", "CC(=O)OCC(OC(C)=O)COC(C)=O"),
            ("глицерина тринитрат", "O=[N+]([O-])OCC(O[N+](=O)[O-])CO[N+](=O)[O-]"),
            ("дибензоат диэтиленгликоля", "O=C(OCCOCCOC(=O)c1ccccc1)c1ccccc1"),
            ("дитозилат этиленгликоля", "Cc1ccc(cc1)S(=O)(=O)OCCOS(=O)(=O)c1ccc(C)cc1"),
            ("диацетат бутан-1,4-диола", "CC(=O)OCCCCOC(C)=O"),
            ("диацетат гидрохинона", "CC(=O)Oc1ccc(OC(C)=O)cc1"),
            // Esters and other derivatives of phosphorus, sulfur and thiocarbonic acids.
            ("диэтилфосфорохлоридат", "CCOP(=O)(Cl)OCC"),
            ("диметилметилфосфонит", "COP(C)OC"),
            ("O,O,O-триэтилфосфоротиоат", "CCOP(=S)(OCC)OCC"),
            ("дихлорангидрид фенилфосфоновой кислоты", "O=P(Cl)(Cl)c1ccccc1"),
            ("хлорангидрид дифенилфосфинистой кислоты", "ClP(c1ccccc1)c1ccccc1"),
            ("этиловый эфир метилфосфоновой кислоты", "CCOP(C)(=O)O"),
            ("диэтиловый эфир фосфорной кислоты", "CCOP(=O)(O)OCC"),
            ("этилксантогенат калия", "[K+].CCOC(=S)[S-]"),
            ("никотиновой кислоты амид", "NC(=O)c1cccnc1"),
            // Oxides of rings.
            ("3-бромпиридин-1-оксид", "[O-][n+]1cccc(Br)c1"),
            ("4,4′-бипиридин-1,1′-диоксид", "[O-][n+]1ccc(cc1)-c1cc[n+]([O-])cc1"),
        ]);
    }

    /// "окси" is not "гидрокси" in an oxide's name.
    /// Amino acids with groups on them, sugars, the number behind its word, ions of complexes,
    /// and what the table of usual names adds.
    #[test]
    fn names_of_textbooks_are_read() {
        all_read(&[
            ("N-ацетил-L-валин", "CC(C)C(NC(C)=O)C(=O)O"),
            ("глицил-L-лейцин", "CC(C)CC(NC(=O)CN)C(=O)O"),
            ("Boc-L-пролин", "CC(C)(C)OC(=O)N1CCCC1C(=O)O"),
            ("Cbz-L-серин", "OCC(NC(=O)OCc1ccccc1)C(=O)O"),
            ("гидрохлорид этилового эфира L-лейцина", "Cl.CCOC(=O)C(N)CC(C)C"),
            ("N-пропионилсаркозин", "CCC(=O)N(C)CC(=O)O"),
            ("4-бром-L-фенилаланин", "NC(Cc1ccc(Br)cc1)C(=O)O"),
            ("этил-β-D-галактопиранозид", "CCOC1OC(CO)C(O)C(O)C1O"),
            ("L-фукоза", "O=CC(O)C(O)C(O)C(O)C"),
            ("5-хлоруридин", "OCC1OC(C(O)C1O)n1cc(Cl)c(=O)[nH]c1=O"),
            ("гексанол-2", "CC(O)CCCC"),
            ("3-этилпентен-1", "C=CC(CC)CC"),
            ("гептадиен-1,6", "C=CCCCC=C"),
            ("гексин-3-диол-2,5", "CC(O)C#CC(C)O"),
            ("пентен-4-овая кислота", "C=CCCC(=O)O"),
            ("нафталинсульфокислота-1", "OS(=O)(=O)c1cccc2ccccc12"),
            ("γ-фенилпропиловый спирт", "OCCCc1ccccc1"),
            ("бромид гексаамминникеля(II)", "[Br-].[Br-].[Ni+2](N)(N)(N)(N)(N)N"),
            ("тетрагидроксоцинкат калия", "[K+].[K+].[Zn-2](O)(O)(O)O"),
            ("тетрабромоплатинат(II) калия", "[K+].[K+].[Pt-2](Br)(Br)(Br)Br"),
            ("нитрат диамминсеребра(I)", "[Ag+](N)N.[O-][N+](=O)[O-]"),
            ("дибромид бис(трифенилфосфин)палладия(II)", "Br[Pd](Br)(P(c1ccccc1)(c1ccccc1)c1ccccc1)P(c1ccccc1)(c1ccccc1)c1ccccc1"),
            ("этил-4-хлорфенилкетон", "CCC(=O)c1ccc(Cl)cc1"),
            ("2-пиридилфенилкетон", "O=C(c1ccccc1)c1ccccn1"),
            ("N-ацетил-3-аминофенол", "CC(=O)Nc1cccc(O)c1"),
            ("пинаколовый эфир бензилбороновой кислоты", "CC1(C)OB(Cc2ccccc2)OC1(C)C"),
            ("третбутилбензол", "CC(C)(C)c1ccccc1"),
            ("оксид азота(IV)", "[O]N=O"),
            ("гипосульфит натрия", "[Na+].[Na+].[O-]S(=O)(=O)[S-].O.O.O.O.O"),
        ]);
        // Two salts are meant, or none that the words settle.
        for name in ["хлорид меди", "сульфат железа", "тиоцианат меди", "гексацианоферрат калия", "хлорид гексаамминкобальта"] {
            assert!(crate::names::typed_name(name).is_err(), "{name}");
        }
    }

    #[test]
    fn an_oxide_is_no_hydroxide() {
        for name in ["оксид натрия", "диоксид серы", "оксид", "оксида", "метоксибензол", "2-этоксиэтанол", "диоксид азота"] {
            assert_eq!(super::old_hydroxy(name), None, "{name}");
        }
        assert_eq!(super::old_hydroxy("п-оксибензойная кислота").as_deref(), Some("п-гидроксибензойная кислота"));
        assert_eq!(super::old_hydroxy("3-метокси-4-оксифенол").as_deref(), Some("3-метокси-4-гидроксифенол"));
    }

    /// Names that Formula itself writes: complexes, mixtures, a hydrogen atom behind its number,
    /// long names whose parts can be cut in many ways.
    #[test]
    fn its_own_russian_names_are_read() {
        for smiles in [
            "[Ni](=C=O)(=C=O)(=C=O)=C=O",
            "Cl[Pd](Cl)([P](c1ccccc1)(c1ccccc1)c1ccccc1)[P](c1ccccc1)(c1ccccc1)c1ccccc1",
            "[Fe+2].[Fe+2].[C-]#N",
            "FB(F)F.c1ccc2occc2c1",
            "O=C1NC(=O)C2C1c1ccccc1N2CC",
            "CO[Si](C)(C)c1ccc(cc1)[Si](C)(C)OC",
            "CC#[N+][O-]",
        ] {
            let d = crate::formats::parse_smiles(smiles).unwrap();
            let Some(name) = crate::localname::names(crate::localname::grammar("ru"), || crate::names::structure_names(&d)).0 else { continue };
            if !name.chars().any(|c| ('а'..='я').contains(&c)) {
                continue;
            }
            let read = crate::names::typed_name(&name).unwrap_or_else(|_| panic!("{name} not read"));
            assert!(crate::names::same_structure(&crate::formats::expand_labels(&read), &d), "{name}: read as {}", crate::formats::write_smiles(&read));
        }
        all_read(&[
            ("гексацианидоферрат(II)", "[Fe-4](C#N)(C#N)(C#N)(C#N)(C#N)C#N"),
            ("1-бензофуран—трифторид бора (1/1)", "FB(F)F.c1ccc2occc2c1"),
            ("2-фенил-4-этил-4,8b-дигидропирроло[3,4-b]индол-1,3(2H,3aH)-дион", "CCN1c2ccccc2C2C1C(=O)N(c1ccccc1)C2=O"),
        ]);
    }
}
