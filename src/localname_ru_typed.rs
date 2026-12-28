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
    ("коричный спирт", "3-phenylprop-2-en-1-ol"), ("анисовый спирт", "(4-methoxyphenyl)methanol"), ("пропиленгликоль", "propane-1,2-diol"), ("триметиленгликоль", "propane-1,3-diol"),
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
    // Quinones and dyes.
    ("антрахинон", "anthraquinone"), ("1,4-нафтохинон", "naphthalene-1,4-dione"), ("хлоранил", "2,3,5,6-tetrachlorocyclohexa-2,5-diene-1,4-dione"), ("ддх", "4,5-dichloro-3,6-dioxocyclohexa-1,4-diene-1,2-dicarbonitrile"),
    // More compounds that have only a usual name.
    ("хлористый циан", "cyanogen chloride"), ("меламин", "melamine"), ("цианурхлорид", "cyanuric chloride"), ("аллоксан", "alloxan"), ("трифосген", "triphosgene"), ("тиофосген", "thiophosgene"),
    ("фтороформ", "fluoroform"), ("бензотрихлорид", "benzotrichloride"), ("бензотрифторид", "benzotrifluoride"), ("бензальхлорид", "benzal chloride"), ("бензилиденхлорид", "benzal chloride"),
    ("метилглиоксаль", "methylglyoxal"), ("фенилглиоксаль", "phenylglyoxal"), ("дезоксибензоин", "deoxybenzoin"), ("мезитилоксид", "mesityl oxide"), ("кислота мельдрума", "meldrum's acid"),
    ("пинаколон", "pinacolone"), ("путресцин", "putrescine"), ("кадаверин", "cadaverine"), ("спермидин", "spermidine"), ("спермин", "spermine"), ("цистеамин", "cysteamine"), ("цистамин", "cystamine"),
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
    ("бензилпенициллин", "penicillin G"), ("β-фенилаланин", "phenylalanine"), ("глицилглицин", "glycylglycine"), ("саркозин", "sarcosine"), ("орнитин", "ornithine"), ("гомоцистеин", "homocysteine"),
    ("этилмеркурхлорид", "chlorido(ethyl)mercury"),
    // Inorganic compounds under their old names.
    ("перекись водорода", "hydrogen peroxide"), ("пероксид водорода", "hydrogen peroxide"), ("хлористый водород", "hydrogen chloride"), ("бромистый водород", "hydrogen bromide"), ("иодистый водород", "hydrogen iodide"),
    ("фтористый водород", "hydrogen fluoride"), ("цианистый водород", "hydrogen cyanide"), ("синильная кислота", "hydrogen cyanide"), ("плавиковая кислота", "hydrogen fluoride"), ("угарный газ", "carbon monoxide"),
    ("окись углерода", "carbon monoxide"), ("углекислый газ", "carbon dioxide"), ("сернистый газ", "sulfur dioxide"), ("закись азота", "nitrous oxide"), ("окись азота", "nitric oxide"),
    ("едкий натр", "sodium hydroxide"), ("едкое кали", "potassium hydroxide"), ("каустическая сода", "sodium hydroxide"), ("поваренная соль", "sodium chloride"), ("сода", "sodium carbonate"), ("питьевая сода", "sodium hydrogen carbonate"),
    ("пищевая сода", "sodium hydrogen carbonate"), ("поташ", "potassium carbonate"), ("нашатырь", "ammonium chloride"), ("аммиачная селитра", "ammonium nitrate"), ("калийная селитра", "potassium nitrate"), ("натриевая селитра", "sodium nitrate"),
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
    ("двухромовокисл", "dichromate"), ("хлорноватокисл", "chlorate"), ("хлорнокисл", "perchlorate"),
];

/// Salts of bases with acids, in the older way: "солянокислый анилин".
const OF_BASES: &[(&str, &str)] = &[
    ("солянокисл", "hydrochloride"), ("хлористоводородн", "hydrochloride"), ("бромистоводородн", "hydrobromide"), ("иодистоводородн", "hydroiodide"),
];

/// What an acid is turned into: "хлорангидрид … кислоты".
const DERIVATIVES: &[(&str, &str)] = &[
    ("ангидрид", "anhydride"), ("хлорангидрид", "chloride"), ("бромангидрид", "bromide"), ("фторангидрид", "fluoride"), ("иодангидрид", "iodide"), ("дихлорангидрид", "dichloride"), ("дибромангидрид", "dibromide"),
    ("трихлорангидрид", "trichloride"), ("амид", "amide"), ("диамид", "diamide"), ("анилид", "anilide"), ("дианилид", "dianilide"), ("нитрил", "nitrile"), ("динитрил", "dinitrile"), ("гидразид", "hydrazide"),
    ("дигидразид", "dihydrazide"), ("азид", "azide"), ("имид", "imide"),
];

/// Metals and ammonium as adjectives: "натриевая соль".
const SALTS_OF: &[(&str, &str)] = &[
    ("литиев", "lithium"), ("натриев", "sodium"), ("калиев", "potassium"), ("цезиев", "caesium"), ("рубидиев", "rubidium"), ("аммониев", "ammonium"), ("аммонийн", "ammonium"), ("магниев", "magnesium"),
    ("кальциев", "calcium"), ("бариев", "barium"), ("стронциев", "strontium"), ("цинков", "zinc"), ("серебрян", "silver"), ("алюминиев", "aluminium"), ("медн", "copper(II)"), ("свинцов", "lead(II)"), ("никелев", "nickel(II)"),
];

const MANY: &[(&str, &str)] = &[("моно", ""), ("ди", "di"), ("три", "tri"), ("тетра", "tetra")];

/// Anions of alcohols: "этилат натрия", "изопропилат алюминия".
const ALKOXIDES: &[(&str, &str)] = &[
    ("метилат", "methoxide"), ("этилат", "ethoxide"), ("пропилат", "propoxide"), ("изопропилат", "propan-2-olate"), ("бутилат", "butoxide"), ("трет-бутилат", "tert-butoxide"), ("третбутилат", "tert-butoxide"),
    ("втор-бутилат", "butan-2-olate"), ("изобутилат", "2-methylpropan-1-olate"), ("трет-амилат", "2-methylbutan-2-olate"),
];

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
    let mut r = ru::readings(g.trim_matches('-'));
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
        "chromium" => "chromium(III)",
        "iron" | "tin" => return None,
        en => en,
    })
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
            out.extend(back::two_groups(head, "ил", ru::parts()).into_iter().filter(|x| x.1.is_empty()).map(|x| format!("{} {en}", x.0)));
            out.extend(groups(head).into_iter().filter(|g| g.starts_with("di") || g.starts_with("bis(")).map(|g| format!("{g} {en}")));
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
    // Organic compounds of metals: "бутиллитий", "диэтилцинк", "метилмагнийбромид".
    let (body, halide) = [("фторид", " fluoride"), ("хлорид", " chloride"), ("бромид", " bromide"), ("иодид", " iodide"), ("гидрид", " hydride")].iter().find_map(|(r, e)| Some((name.strip_suffix(r)?.trim_end(), *e))).unwrap_or((name, ""));
    for e in ru::ELEMENTS.iter().filter(|e| e.0 != "ammonium" && crate::elements::ELEMENTS.iter().enumerate().any(|(z, x)| x.name.eq_ignore_ascii_case(e.0) && (crate::complex::is_metal(z as u8) || crate::salts::is_metal(z as u8)))) {
        if let Some(g) = body.strip_suffix(e.1).filter(|g| g.ends_with("ил") || g.ends_with(')')) {
            out.extend(groups(g).into_iter().map(|g| format!("{g}{}{halide}", e.0)));
        }
    }
    out
}

/// The class first, then what it is made of in the genitive: "иодид метила", "изоцианат фенила",
/// "окись этилена", "перекись бензоила", "хлорид трибутилолова", "двуокись серы".
fn of_group(name: &str) -> Vec<String> {
    const OXIDES: [(&str, &str); 9] = [
        ("оксид", "oxide"), ("окись", "oxide"), ("N-оксид", "N-oxide"), ("N-окись", "N-oxide"), ("перекись", "peroxide"), ("гидроперекись", "hydroperoxide"), ("двуокись", "dioxide"), ("диоксид", "dioxide"), ("дисульфид", "disulfide"),
    ];
    let Some((class, of)) = name.split_once(' ') else { return Vec::new() };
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
        out.extend(ru::readings(&nominative).into_iter().filter(|x| !x.contains(' ')).take(6).map(|x| format!("{x} {en}")));
    }
    out
}

/// An adjective and what it belongs to: "хлористый метил", "четыреххлористый углерод",
/// "уксуснокислый натрий", "солянокислый анилин".
fn by_adjective(name: &str) -> Vec<String> {
    let Some((word, of)) = name.split_once(' ') else { return Vec::new() };
    let Some(stem) = adjective(word) else { return Vec::new() };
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
    out
}

/// What is made of an acid: "хлорангидрид бензойной кислоты", "диметиламид муравьиной кислоты",
/// "натриевая соль уксусной кислоты"; and "янтарный ангидрид".
fn of_acid(name: &str) -> Vec<String> {
    let acids = |genitive: &str| -> Vec<String> { ru::nominatives(genitive).iter().flat_map(|n| inner(n)).filter(|a| a.ends_with(" acid")).take(6).collect() };
    if let Some((metal, acid)) = name.split_once(" соль ") {
        let Some(stem) = adjective(metal) else { return Vec::new() };
        let Some((many, en)) = [("", "")].iter().chain(MANY).find_map(|(m, e)| stem.strip_prefix(m).and_then(|s| SALTS_OF.iter().find(|x| x.0 == s)).map(|x| (*e, x.1))) else { return Vec::new() };
        return acids(acid).iter().filter_map(|a| Some(format!("{many}{en} {}", anion_of(a)?))).collect();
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
    // "phenylphosphonic dichloride", "diphenylphosphinous chloride": no "acid" for these.
    let of_phosphorus = |a: &str| a.strip_suffix(" acid").filter(|s| ["phosphonic", "phosphinic", "phosphonous", "phosphinous"].iter().any(|e| s.ends_with(e))).map(str::to_string);
    classes.iter().flat_map(|c| acids.iter().flat_map(move |a| of_phosphorus(a).map(|s| format!("{s} {c}")).into_iter().chain([format!("{a} {c}")]))).collect()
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
    let mut out = Vec::new();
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
        if let Some((_, en)) = ALKOXIDES.iter().find(|x| x.0 == anion) {
            let (word, state) = cation.find('(').map_or((cation, ""), |k| cation.split_at(k));
            out.extend(ru::ELEMENTS.iter().filter(|e| e.2 == word).map(|e| format!("{}{state} {en}", e.0)));
            return out;
        }
        out.extend(by_adjective(name));
        out.extend(of_acid(name));
        out.extend(of_carbonyl(name));
        out.extend(in_words(name));
        out.extend(of_group(name));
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
    out.extend(one_of(name));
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
        let free = !oxide && before.chars().last().is_none_or(|c| !c.is_alphabetic());
        out.push_str(if free { "гидрокси" } else { "окси" });
        rest = &tail["окси".len()..];
    }
    out.push_str(rest);
    (out != name).then_some(out)
}

/// "монохлоруксусная кислота", "моноэтаноламин": the "mono" that is as well left out.
fn one_of(name: &str) -> Vec<String> {
    let without = name.replace("моно", "");
    if without == name { Vec::new() } else { inner(&without) }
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
