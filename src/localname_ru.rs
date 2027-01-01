//! Compound names in Russian: "3-метил-4-этилгексан", "3-метилбутановая кислота",
//! "этил 3-метилбутаноат", "хлорид железа(III)".

use super::{Lexicon, enclose};
use std::sync::OnceLock;

/// Chains, endings and multipliers.
const CHAINS: &[(&str, &str)] = &[
    ("meth", "мет"), ("eth", "эт"), ("prop", "проп"), ("but", "бут"), ("pent", "пент"), ("hex", "гекс"), ("hept", "гепт"), ("oct", "окт"),
    ("non", "нон"), ("dec", "дек"), ("undec", "ундек"), ("dodec", "додек"), ("tridec", "тридек"), ("tetradec", "тетрадек"), ("pentadec", "пентадек"),
    ("hexadec", "гексадек"), ("heptadec", "гептадек"), ("octadec", "октадек"), ("nonadec", "нонадек"), ("icos", "икоз"), ("henicos", "геникоз"), ("docos", "дикоз"), ("tricos", "трикоз"), ("tetracos", "тетракоз"), ("pentacos", "пентакоз"), ("hexacos", "гексакоз"), ("heptacos", "гептакоз"), ("octacos", "октакоз"), ("nonacos", "нонакоз"), ("triacont", "триаконт"), ("hentriacont", "гентриаконт"), ("dotriacont", "дотриаконт"), ("tritriacont", "тритриаконт"), ("tetratriacont", "тетратриаконт"), ("pentatriacont", "пентатриаконт"), ("hexatriacont", "гексатриаконт"), ("heptatriacont", "гептатриаконт"), ("octatriacont", "октатриаконт"), ("nonatriacont", "нонатриаконт"), ("tetracont", "тетраконт"), ("hentetracont", "гентетраконт"), ("dotetracont", "дотетраконт"), ("tritetracont", "тритетраконт"), ("tetratetracont", "тетратетраконт"), ("pentatetracont", "пентатетраконт"), ("hexatetracont", "гексатетраконт"), ("heptatetracont", "гептатетраконт"), ("octatetracont", "октатетраконт"), ("nonatetracont", "нонатетраконт"), ("pentacont", "пентаконт"), ("henpentacont", "генпентаконт"), ("dopentacont", "допентаконт"), ("tripentacont", "трипентаконт"), ("tetrapentacont", "тетрапентаконт"), ("pentapentacont", "пентапентаконт"), ("hexapentacont", "гексапентаконт"), ("heptapentacont", "гептапентаконт"), ("octapentacont", "октапентаконт"), ("nonapentacont", "нонапентаконт"), ("hexacont", "гексаконт"),
    ("an(e)", "ан"), ("en(e)", "ен"), ("yn(e)", "ин"), ("a$", "а"),
    ("cyclo", "цикло"), ("bicyclo", "бицикло"), ("spiro", "спиро"), ("bi", "би"), ("ter", "тер"), ("quater", "кватер"), ("quinque", "квинкве"), ("sexi", "секси"), ("septi", "септи"), ("octi", "окти"), ("novi", "нови"), ("deci", "деци"),
    ("di", "ди"), ("tri", "три"), ("tetra", "тетра"), ("penta", "пента"), ("hexa", "гекса"), ("hepta", "гепта"), ("octa", "окта"), ("nona", "нона"),
    ("deca", "дека"), ("undeca", "ундека"), ("dodeca", "додека"), ("icosa", "икоза"), ("henicosa", "геникоза"), ("docosa", "дикоза"), ("tricosa", "трикоза"), ("tetracosa", "тетракоза"), ("pentacosa", "пентакоза"), ("hexacosa", "гексакоза"), ("heptacosa", "гептакоза"), ("octacosa", "октакоза"), ("nonacosa", "нонакоза"), ("triaconta", "триаконта"), ("tetr", "тетр"),
    ("bis", "бис"), ("tris", "трис"), ("tetrakis", "тетракис"), ("pentakis", "пентакис"), ("hexakis", "гексакис"), ("heptakis", "гептакис"), ("octakis", "октакис"),
    ("tert", "трет"), ("sec", "втор"), ("cis", "цис"), ("trans", "транс"),
];

/// Main groups as endings, and the words before "acid".
const ENDINGS: &[(&str, &str)] = &[
    ("ol", "ол"), ("thiol", "тиол"), ("selenol", "селенол"), ("tellurol", "теллурол"), ("one", "он"), ("thione", "тион"), ("al$", "аль"),
    ("amin(e)", "амин"), ("imin(e)", "имин"), ("amid(e)", "амид"), ("nitrile", "нитрил"), ("carbaldehyde", "карбальдегид"), ("carbonitrile", "карбонитрил"),
    ("carboxamid(e)", "карбоксамид"), ("sulfonamid(e)", "сульфонамид"), ("sulfonimidamid(e)", "сульфонимидамид"), ("sulfinamid(e)", "сульфинамид"), ("hydrazid(e)", "гидразид"), ("ferrocen(e)", "ферроцен"), ("ferrocenyl", "ферроценил"),
    ("ruthenocen(e)", "рутеноцен"), ("ruthenocenyl", "рутеноценил"), ("osmocen(e)", "осмоцен"), ("osmocenyl", "осмоценил"), ("nickelocen(e)", "никелоцен"), ("nickelocenyl", "никелоценил"),
    ("cobaltocen(e)", "кобальтоцен"), ("cobaltocenyl", "кобальтоценил"), ("chromocen(e)", "хромоцен"), ("chromocenyl", "хромоценил"), ("vanadocen(e)", "ванадоцен"), ("vanadocenyl", "ванадоценил"),
    ("carbothioat(e)", "карботиоат"), ("carbodithioat(e)", "карбодитиоат"), ("carbamothioat(e)", "карбамотиоат"), ("carbamodithioat(e)", "карбамодитиоат"), ("carbothioamid(e)", "карботиоамид"), ("thioamid(e)", "тиоамид"), ("carboselenoamid(e)", "карбоселеноамид"), ("selenoamid(e)", "селеноамид"), ("carboximidamid(e)", "карбоксимидамид"), ("imidamid(e)", "имидамид"), ("carbohydrazid(e)", "карбогидразид"), ("benzohydrazid(e)", "бензогидразид"), ("acetohydrazid(e)", "ацетогидразид"), ("formohydrazid(e)", "формогидразид"), ("carbamat(e)", "карбамат"), ("oat(e)", "оат"), ("carboxylat(e)", "карбоксилат"), ("sulfonat(e)", "сульфонат"), ("sulfinat(e)", "сульфинат"), ("sulfonimidat(e)", "сульфонимидат"), ("imidat(e)", "имидат"), ("carboximidat(e)", "карбоксимидат"), ("imidothioat(e)", "имидотиоат"), ("carboximidothioat(e)", "карбоксимидотиоат"), ("hydrazonat(e)", "гидразонат"), ("carbohydrazonat(e)", "карбогидразонат"), ("carbonimidat(e)", "карбонимидат"), ("carbonimidothioat(e)", "карбонимидотиоат"), ("carbonimidodithioat(e)", "карбонимидодитиоат"), ("carbamimidat(e)", "карбамимидат"), ("carbamimidothioat(e)", "карбамимидотиоат"), ("dionato", "дионато"), ("methanide", "метанид"), ("phosphonat(e)", "фосфонат"),
    ("olat(e)", "олат"), ("thiolat(e)", "тиолат"), ("ium", "ий"),
    ("diazonium", "диазоний"), ("azanid(e)", "азанид"), ("boranuid(e)", "борануид"), ("uid(e)", "уид"), ("ide", "ид"),
    ("thioic", "тиовая"), ("carbothioic", "карботиовая"), ("carbamothioic", "карбамотиовая"), ("carbamodithioic", "карбамодитиовая"),
    ("imidic", "имидовая"), ("carboximidic", "карбоксимидовая"), ("imidothioic", "имидотиовая"), ("carboximidothioic", "карбоксимидотиовая"), ("hydrazonic", "гидразоновая"), ("carbohydrazonic", "карбогидразоновая"),
    ("oic", "овая"), ("carboxylic", "карбоновая"), ("sulfonic", "сульфоновая"), ("sulfinic", "сульфиновая"), ("phosphonic", "фосфоновая"), ("arsonic", "арсоновая"), ("arsinic", "арсиновая"), ("boronic", "бороновая"),
    ("acetic", "уксусная"), ("formic", "муравьиная"), ("benzoic", "бензойная"), ("carbamic", "карбаминовая"),
    ("acetat(e)", "ацетат"), ("format(e)", "формиат"), ("benzoat(e)", "бензоат"), ("phenolat(e)", "фенолат"),
    ("acetamid(e)", "ацетамид"), ("formamid(e)", "формамид"), ("benzamid(e)", "бензамид"), ("acetonitrile", "ацетонитрил"), ("benzonitrile", "бензонитрил"),
    ("acetaldehyde", "ацетальдегид"), ("formaldehyde", "формальдегид"), ("benzaldehyde", "бензальдегид"),
    ("phosphinat(e)", "фосфинат"), ("phosphinamid(e)", "фосфинамид"),
    ("selone", "селон"), ("tellone", "теллон"), ("peroxol", "пероксол"), ("carbodithioic", "карбодитиовая"), ("carbothialdehyde", "карботиальдегид"),
    ("phosphinic", "фосфиновая"), ("phosphinous", "фосфинистая"), ("phosphonous", "фосфонистая"), ("borinic", "бориновая"),
    ("sulfonohydrazid(e)", "сульфоногидразид"), ("sulfinohydrazid(e)", "сульфиногидразид"), ("carbothiohydrazid(e)", "карботиогидразид"), ("thiohydrazid(e)", "тиогидразид"),
    ("oxalohydrazid(e)", "оксалогидразид"), ("cyanohydrazid(e)", "цианогидразид"), ("oxalonitrile", "оксалонитрил"), ("oxamid(e)", "оксамид"), ("oxamic", "оксаминовая"), ("oxamat(e)", "оксамат"), ("carbamimidic", "карбамимидовая"), ("carbamimidothioic", "карбамимидотиовая"), ("oxalat(e)", "оксалат"),
    ("sulfamic", "сульфаминовая"), ("sulfamat(e)", "сульфамат"), ("silicat(e)", "силикат"), ("cyanat(e)", "цианат"), ("thiocyanat(e)", "тиоцианат"), ("selenocyanat(e)", "селеноцианат"),
    ("peroxoic", "пероксовая"), ("carboperoxoic", "карбопероксовая"), ("peroxoat(e)", "пероксоат"), ("carboperoxoat(e)", "карбопероксоат"),
    ("thiouronium", "тиоуроний"), ("uronium", "уроний"), ("guanidinium", "гуанидиний"),
    // Acids of phosphorus with several atoms of it, or with other atoms in place of its oxygen.
    ("phosphoric", "фосфорная"), ("phosphoramidat(e)", "фосфорамидат"), ("phosphonamidat(e)", "фосфонамидат"),
    ("hydrazonamid(e)", "гидразонамид"), ("carbohydrazonamid(e)", "карбогидразонамид"), ("hydrazonohydrazid(e)", "гидразоногидразид"), ("imidohydrazid(e)", "имидогидразид"), ("carboximidohydrazid(e)", "карбоксимидогидразид"),
];

/// Groups named as prefixes.
const GROUPS: &[(&str, &str)] = &[
    ("yl", "ил"), ("yliden(e)", "илиден"), ("sulfanylidene", "сульфанилиден"), ("selanylidene", "селанилиден"), ("ylidyne", "илидин"), ("oyl", "оил"), ("oxy", "окси"),
    ("fluoro", "фтор"), ("chloro", "хлор"), ("bromo", "бром"), ("iodo", "иод"),
    ("hydroxy", "гидрокси"), ("methoxy", "метокси"), ("ethoxy", "этокси"), ("propoxy", "пропокси"), ("butoxy", "бутокси"), ("phenoxy", "фенокси"),
    ("oxo", "оксо"), ("thioxo", "тиоксо"), ("amino", "амино"), ("imino", "имино"), ("nitro", "нитро"), ("nitroso", "нитрозо"), ("cyano", "циано"), ("azido", "азидо"), ("diazo", "диазо"),
    ("isocyano", "изоциано"), ("cyanato", "цианато"), ("isocyanato", "изоцианато"), ("thiocyanato", "тиоцианато"), ("isothiocyanato", "изотиоцианато"), ("isoselenocyanato", "изоселеноцианато"),
    ("acetohydrazido", "ацетогидразидо"), ("benzohydrazido", "бензогидразидо"), ("carbohydrazido", "карбогидразидо"), ("hydrazido", "гидразидо"),
    ("selenocyanato", "селеноцианато"), ("oxamoyl", "оксамоил"), ("oxalo", "оксало"), ("iodosyl", "иодозил"), ("iodyl", "иодил"), ("chlorosyl", "хлорозил"), ("chloryl", "хлорил"), ("perchloryl", "перхлорил"),
    ("phenyl", "фенил"), ("benzyl", "бензил"), ("benzylidene", "бензилиден"), ("benzoyl", "бензоил"), ("allyl", "аллил"), ("anilino", "анилино"), ("phen", "фен"),
    ("formyl", "формил"), ("acetyl", "ацетил"), ("acetamido", "ацетамидо"), ("formamido", "формамидо"), ("benzamido", "бензамидо"), ("amido", "амидо"),
    ("carboxamido", "карбоксамидо"), ("sulfonamido", "сульфонамидо"), ("sulfinamido", "сульфинамидо"), ("carbothioamido", "карботиоамидо"), ("thioamido", "тиоамидо"), ("carboximidamido", "карбоксимидамидо"), ("imidamido", "имидамидо"),
    ("carboxy", "карбокси"), ("carbonyl", "карбонил"), ("carbamoyl", "карбамоил"), ("carbamothioyl", "карбамотиоил"), ("carbamimidoyl", "карбамимидоил"), ("imidoyl", "имидоил"), ("carboximidoyl", "карбоксимидоил"), ("carbonimidoyl", "карбонимидоил"), ("carbonochloridimidoyl", "карбонохлоридимидоил"), ("hydrazonoyl", "гидразоноил"), ("carbohydrazonoyl", "карбогидразоноил"), ("carbamohydrazonoyl", "карбамогидразоноил"), ("carbonohydrazonoyl", "карбоногидразоноил"), ("carbamimidamido", "карбамимидамидо"),
    ("carbonofluoridoyl", "карбонофторидоил"), ("carbonochloridoyl", "карбонохлоридоил"), ("carbonobromidoyl", "карбонобромидоил"), ("carbonoiodidoyl", "карбоноиодидоил"), ("carbonocyanidoyl", "карбоноцианидоил"), ("carbonazidoyl", "карбоназидоил"), ("carbonisocyanatidoyl", "карбонизоцианатидоил"), ("carbonisothiocyanatidoyl", "карбонизотиоцианатидоил"), ("carbonochloridothioyl", "карбонохлоридотиоил"), ("carbonocyanidothioyl", "карбоноцианидотиоил"),
    ("phosphonoyl", "фосфоноил"), ("phosphoramidoyl", "фосфорамидоил"), ("phosphorodiamidoyl", "фосфородиамидоил"), ("phosphorochloridoyl", "фосфорохлоридоил"), ("phosphorodichloridoyl", "фосфородихлоридоил"),
    ("phosphorimidoyl", "фосфоримидоил"), ("phosphonimidoyl", "фосфонимидоил"), ("phosphonothioyl", "фосфонотиоил"), ("phosphorodichloridothioyl", "фосфородихлоридотиоил"),
    ("arsono", "арсоно"), ("arsoryl", "арсорил"), ("arsonoyl", "арсоноил"), ("stibono", "стибоно"),
    ("phosphorothioyl", "фосфоротиоил"), ("sulfo", "сульфо"), ("oxido", "оксидо"), ("sulfino", "сульфино"), ("sulfonato", "сульфонато"), ("sulfinato", "сульфинато"), ("sulfonothioato", "сульфонотиоато"), ("carbothioato", "карботиоато"), ("carbodithioato", "карбодитиоато"), ("sulfanyl", "сульфанил"), ("selanyl", "селанил"), ("tellanyl", "телланил"),
    ("sulfinyl", "сульфинил"), ("sulfonyl", "сульфонил"), ("sulfonimidoyl", "сульфонимидоил"), ("sulfinimidoyl", "сульфинимидоил"), ("iodanyl", "иоданил"), ("peroxy", "перокси"), ("sulfamoyl", "сульфамоил"), ("seleninyl", "селенинил"), ("selenonyl", "селенонил"), ("tellurinyl", "теллуринил"), ("telluronyl", "теллуронил"),
    ("hydrazinyl", "гидразинил"), ("diazenyl", "диазенил"), ("azanyl", "азанил"), ("hydro", "гидро"), ("dehydro", "дегидро"),
    ("phosphoryl", "фосфорил"), ("phosphinoyl", "фосфиноил"), ("phosphanyl", "фосфанил"), ("phosphono", "фосфоно"), ("phosphonato", "фосфонато"), ("borono", "бороно"), ("arsanyl", "арсанил"), ("stibanyl", "стибанил"), ("bismuthanyl", "висмутанил"),
    ("nitrilo", "нитрило"), ("carbothioyl", "карботиоил"), ("carbonothioyl", "карбонотиоил"), ("carboselenoyl", "карбоселеноил"), ("carbamoselenoyl", "карбамоселеноил"),
    // Bridges: "1,4-эпоксинафталин", "4,7-метаноиндол".
    ("methano", "метано"), ("ethano", "этано"), ("propano", "пропано"), ("butano", "бутано"), ("metheno", "метено"), ("etheno", "этено"), ("benzeno", "бензено"),
    ("epoxy", "эпокси"), ("azano", "азано"), ("epimino", "эпимино"), ("sulfano", "сульфано"), ("epithio", "эпитио"), ("epidioxy", "эпидиокси"),
];

/// Rings with names of their own, and the parts ring names are built from.
const RINGS: &[(&str, &str)] = &[
    ("chalcone", "халкон"),
    ("benzen(e)", "бензол"), ("phenol", "фенол"), ("anilin(e)", "анилин"), ("toluen(e)", "толуол"), ("naphthalen(e)", "нафталин"), ("anthracen(e)", "антрацен"),
    ("chroman(e)", "хроман"), ("isochroman(e)", "изохроман"), ("thiochroman(e)", "тиохроман"), ("benziodoxol(e)", "бензиодоксол"), ("benziodazol(e)", "бензиодазол"), ("phenanthren(e)", "фенантрен"), ("azulen(e)", "азулен"), ("pentalen(e)", "пентален"), ("inden(e)", "инден"), ("fluoren(e)", "флуорен"), ("pyren(e)", "пирен"),
    ("chrysen(e)", "хризен"), ("tetracen(e)", "тетрацен"), ("annulen(e)", "аннулен"), ("acenaphthylen(e)", "аценафтилен"),
    ("furan", "фуран"), ("pyran", "пиран"), ("thiophen(e)", "тиофен"), ("selenophen(e)", "селенофен"), ("tellurophen(e)", "теллурофен"), ("thiopyran", "тиопиран"), ("selenopyran", "селенопиран"), ("telluropyran", "теллуропиран"),
    ("pyrrol(e)", "пиррол"), ("pyrrolidin(e)", "пирролидин"), ("imidazol(e)", "имидазол"), ("imidazolidin(e)", "имидазолидин"), ("pyrazol(e)", "пиразол"), ("pyrazolidin(e)", "пиразолидин"),
    ("pyridin(e)", "пиридин"), ("pyridazin(e)", "пиридазин"), ("pyrimidin(e)", "пиримидин"), ("pyrazin(e)", "пиразин"), ("piperidin(e)", "пиперидин"), ("piperazin(e)", "пиперазин"),
    ("morpholin(e)", "морфолин"), ("thiomorpholin(e)", "тиоморфолин"), ("selenomorpholin(e)", "селеноморфолин"), ("telluromorpholin(e)", "теллуроморфолин"), ("indol(e)", "индол"), ("isoindol(e)", "изоиндол"), ("indolizin(e)", "индолизин"), ("indazol(e)", "индазол"),
    ("benzimidazol(e)", "бензимидазол"), ("purin(e)", "пурин"), ("quinolin(e)", "хинолин"), ("isoquinolin(e)", "изохинолин"), ("quinazolin(e)", "хиназолин"), ("quinoxalin(e)", "хиноксалин"),
    ("quinolizin(e)", "хинолизин"), ("cinnolin(e)", "циннолин"), ("phthalazin(e)", "фталазин"), ("naphthyridin(e)", "нафтиридин"), ("pteridin(e)", "птеридин"), ("pyrrolizin(e)", "пирролизин"),
    ("acridin(e)", "акридин"), ("carbazol(e)", "карбазол"), ("xanthen(e)", "ксантен"), ("thioxanthen(e)", "тиоксантен"), ("selenoxanthen(e)", "селеноксантен"), ("telluroxanthen(e)", "теллуроксантен"), ("phenothiazin(e)", "фенотиазин"), ("porphyrin", "порфирин"), ("phenoxazin(e)", "феноксазин"),
    ("phenazin(e)", "феназин"), ("oxanthren(e)", "оксантрен"), ("thianthren(e)", "тиантрен"), ("phenanthridin(e)", "фенантридин"), ("perimidin(e)", "перимидин"), ("phenanthrolin(e)", "фенантролин"),
    ("benzo", "бензо"), ("benz", "бенз"), ("furo", "фуро"), ("thieno", "тиено"), ("pyrrolo", "пирроло"), ("imidazo", "имидазо"), ("pyrazolo", "пиразоло"), ("pyrido", "пиридо"),
    ("pyrimido", "пиримидо"), ("pyrazino", "пиразино"), ("pyridazino", "пиридазино"), ("naphtho", "нафто"), ("indeno", "индено"), ("indolo", "индоло"), ("quinolino", "хинолино"),
    ("thiazolo", "тиазоло"), ("oxazolo", "оксазоло"), ("triazolo", "триазоло"),
    // Other fusion prefixes: the ring name with "о" ("пирано", "[1]бензопирано", "азулено"),
    // and the Hantzsch–Widman endings as prefixes ("тетраз-оло", "оксаз-ино", "аз-епино").
    ("pyrano", "пирано"), ("thiopyrano", "тиопирано"), ("selenopyrano", "селенопирано"), ("selenopheno", "селенофено"),
    ("azuleno", "азулено"), ("isoxazolo", "изоксазоло"), ("isothiazolo", "изотиазоло"), ("chromeno", "хромено"),
    ("olo", "оло"), ("ino", "ино"), ("epino", "епино"), ("ocino", "оцино"),
    // Hantzsch–Widman and replacement names: "оксокан", "1,3-тиазол", "8-азабицикло…".
    ("oxa", "окса"), ("ox", "окс"), ("thia", "тиа"), ("thi", "ти"), ("selena", "селена"), ("selen", "селен"), ("tellura", "теллура"), ("tellur", "теллур"), ("aza", "аза"), ("az", "аз"), ("ioda", "иода"),
    ("phospha", "фосфа"), ("phosph", "фосф"), ("arsa", "арса"), ("ars", "арс"), ("stiba", "стиба"), ("stib", "стиб"), ("bisma", "висма"), ("bism", "висм"), ("sila", "сила"), ("sil", "сил"),
    ("germa", "герма"), ("germ", "герм"), ("stanna", "станна"), ("stann", "станн"), ("plumba", "плюмба"), ("plumb", "плюмб"), ("boranuida", "борануида"), ("bora", "бора"), ("bor", "бор"),
    ("iridin(e)", "иридин"), ("iran(e)", "иран"), ("etidin(e)", "етидин"), ("etan(e)", "етан"), ("olidin(e)", "олидин"), ("olan(e)", "олан"), ("inan(e)", "инан"), ("epan(e)", "епан"), ("ocan(e)", "окан"),
    ("onan(e)", "онан"), ("ecan(e)", "екан"), ("irin(e)", "ирин"), ("iren(e)", "ирен"), ("et(e)", "ет"), ("ol(e)", "ол"), ("in(e)", "ин"), ("inin(e)", "инин"), ("epin(e)", "епин"), ("ocin(e)", "оцин"),
    ("onin(e)", "онин"), ("ecin(e)", "ецин"),
    // Rings of several rings with names of their own.
    ("adamantan(e)", "адамантан"), ("cuban(e)", "кубан"), ("perylen(e)", "перилен"), ("fluoranthen(e)", "флуорантен"), ("picen(e)", "пицен"), ("pentacen(e)", "пентацен"), ("hexacen(e)", "гексацен"), ("heptacen(e)", "гептацен"),
    ("tetraphen(e)", "тетрафен"), ("pentaphen(e)", "пентафен"), ("hexaphen(e)", "гексафен"), ("heptaphen(e)", "гептафен"), ("coronen(e)", "коронен"), ("rubicen(e)", "рубицен"), ("ovalen(e)", "овален"), ("pleiaden(e)", "плеяден"), ("pyranthren(e)", "пирантрен"),
    ("helicen(e)", "гелицен"), ("aceanthrylen(e)", "ацеантрилен"), ("acephenanthrylen(e)", "ацефенантрилен"), ("trinaphthylen(e)", "тринафтилен"), ("indacen(e)", "индацен"), ("heptalen(e)", "гептален"), ("octalen(e)", "октален"),
    ("phosphindol(e)", "фосфиндол"), ("isophosphindol(e)", "изофосфиндол"), ("phosphinolin(e)", "фосфинолин"), ("isophosphinolin(e)", "изофосфинолин"), ("phosphinolizin(e)", "фосфинолизин"), ("phosphanthridin(e)", "фосфантридин"), ("acridophosphin(e)", "акридофосфин"),
    ("arsindol(e)", "арсиндол"), ("isoarsindol(e)", "изоарсиндол"), ("arsinolin(e)", "арсинолин"), ("isoarsinolin(e)", "изоарсинолин"), ("arsanthridin(e)", "арсантридин"), ("acridarsin(e)", "акридарсин"), ("boranthren(e)", "борантрен"),
    ("pyrylium", "пирилий"), ("thiopyrylium", "тиопирилий"), ("selenopyrylium", "селенопирилий"), ("telluropyrylium", "теллуропирилий"), ("xanthylium", "ксантилий"), ("thioxanthylium", "тиоксантилий"), ("selenoxanthylium", "селеноксантилий"), ("telluroxanthylium", "теллуроксантилий"),
    // More fusion prefixes.
    ("phenanthro", "фенантро"), ("anthra", "антра"), ("isoindolo", "изоиндоло"), ("indazolo", "индазоло"), ("indolizino", "индолизино"), ("quinolizino", "хинолизино"), ("isoquinolino", "изохинолино"), ("quinazolino", "хиназолино"),
    ("quinoxalino", "хиноксалино"), ("cinnolino", "циннолино"), ("phthalazino", "фталазино"), ("acridino", "акридино"), ("pentaleno", "пенталено"), ("indaceno", "индацено"), ("ireno", "ирено"), ("irino", "ирино"), ("azeto", "азето"), ("oxeto", "оксето"), ("thieto", "тието"),
];

/// Hydrides of other elements as parent compounds.
const HYDRIDES: &[(&str, &str)] = &[
    ("hydrazin(e)", "гидразин"), ("ammonia", "аммиак"), ("ammonium", "аммоний"), ("phosphin(e)", "фосфин"), ("phosphan(e)", "фосфан"), ("phosphonium", "фосфоний"), ("arsonium", "арсоний"), ("sulfanium", "сульфаний"), ("iodanium", "иоданий"), ("phosphanium", "фосфаний"), ("azanium", "азаний"), ("selan(e)", "селан"), ("tellan(e)", "теллан"), ("iodan(e)", "иодан"), ("arsin(e)", "арсин"),
    ("stibin(e)", "стибин"), ("bismin(e)", "висмутин"), ("bismuthan(e)", "висмутан"), ("boran(e)", "боран"), ("urea", "мочевина"), ("thiourea", "тиомочевина"), ("selenourea", "селеномочевина"), ("guanidin(e)", "гуанидин"), ("water", "вода"),
    ("sulfan(e)", "сульфан"), ("oxidan(e)", "оксидан"), ("oxidanium", "оксиданий"), ("hydroxylamin(e)", "гидроксиламин"), ("nitramid(e)", "нитрамид"), ("cyanamid(e)", "цианамид"), ("formazan", "формазан"),
];

/// Ligands of complexes.
const LIGANDS: &[(&str, &str)] = &[
    ("hydrido", "гидридо"), ("fluorido", "фторидо"), ("chlorido", "хлоридо"), ("bromido", "бромидо"), ("iodido", "иодидо"), ("oxido", "оксидо"), ("hydroxido", "гидроксидо"), ("aqua", "аква"),
    ("sulfido", "сульфидо"), ("sulfanido", "сульфанидо"), ("ammine", "аммин"), ("azanido", "азанидо"), ("nitrosyl", "нитрозил"), ("cyanido", "цианидо"),
    ("acetato", "ацетато"), ("formato", "формиато"), ("benzoato", "бензоато"), ("oato", "оато"), ("carboxylato", "карбоксилато"), ("olato", "олато"), ("thiolato", "тиолато"), ("phenolato", "фенолато"),
];

/// Elements: the name, the genitive, and the stem of complex anions ("феррат").
pub(super) const ELEMENTS: &[(&str, &str, &str, &str)] = &[
    ("hydrogen", "водород", "водорода", ""), ("helium", "гелий", "гелия", ""), ("lithium", "литий", "лития", ""), ("beryllium", "бериллий", "бериллия", "бериллат"), ("boron", "бор", "бора", "борат"),
    ("carbon", "углерод", "углерода", ""), ("nitrogen", "азот", "азота", ""), ("oxygen", "кислород", "кислорода", ""), ("fluorine", "фтор", "фтора", ""), ("neon", "неон", "неона", ""),
    ("sodium", "натрий", "натрия", ""), ("magnesium", "магний", "магния", "магнезат"), ("aluminium", "алюминий", "алюминия", "алюминат"), ("silicon", "кремний", "кремния", "силикат"),
    ("phosphorus", "фосфор", "фосфора", "фосфат"), ("sulfur", "сера", "серы", "сульфат"), ("chlorine", "хлор", "хлора", ""), ("argon", "аргон", "аргона", ""), ("potassium", "калий", "калия", ""),
    ("calcium", "кальций", "кальция", "кальциат"), ("scandium", "скандий", "скандия", "скандат"), ("titanium", "титан", "титана", "титанат"), ("vanadium", "ванадий", "ванадия", "ванадат"),
    ("chromium", "хром", "хрома", "хромат"), ("manganese", "марганец", "марганца", "манганат"), ("iron", "железо", "железа", "феррат"), ("cobalt", "кобальт", "кобальта", "кобальтат"),
    ("nickel", "никель", "никеля", "никелат"), ("copper", "медь", "меди", "купрат"), ("zinc", "цинк", "цинка", "цинкат"), ("gallium", "галлий", "галлия", "галлат"), ("germanium", "германий", "германия", "германат"),
    ("arsenic", "мышьяк", "мышьяка", "арсенат"), ("selenium", "селен", "селена", ""), ("bromine", "бром", "брома", ""), ("krypton", "криптон", "криптона", ""), ("rubidium", "рубидий", "рубидия", ""),
    ("strontium", "стронций", "стронция", ""), ("yttrium", "иттрий", "иттрия", "иттрат"), ("zirconium", "цирконий", "циркония", "цирконат"), ("niobium", "ниобий", "ниобия", "ниобат"),
    ("molybdenum", "молибден", "молибдена", "молибдат"), ("technetium", "технеций", "технеция", "технетат"), ("ruthenium", "рутений", "рутения", "рутенат"), ("rhodium", "родий", "родия", "родат"),
    ("palladium", "палладий", "палладия", "палладат"), ("silver", "серебро", "серебра", "аргентат"), ("cadmium", "кадмий", "кадмия", "кадмат"), ("indium", "индий", "индия", "индат"), ("tin", "олово", "олова", "станнат"),
    ("antimony", "сурьма", "сурьмы", "антимонат"), ("tellurium", "теллур", "теллура", ""), ("iodine", "иод", "иода", ""), ("xenon", "ксенон", "ксенона", ""), ("caesium", "цезий", "цезия", ""), ("cesium", "цезий", "цезия", ""),
    ("barium", "барий", "бария", ""), ("lanthanum", "лантан", "лантана", "лантанат"), ("cerium", "церий", "церия", "церат"), ("praseodymium", "празеодим", "празеодима", ""), ("neodymium", "неодим", "неодима", ""),
    ("promethium", "прометий", "прометия", ""), ("samarium", "самарий", "самария", ""), ("europium", "европий", "европия", ""), ("gadolinium", "гадолиний", "гадолиния", ""), ("terbium", "тербий", "тербия", ""),
    ("dysprosium", "диспрозий", "диспрозия", ""), ("holmium", "гольмий", "гольмия", ""), ("erbium", "эрбий", "эрбия", ""), ("thulium", "тулий", "тулия", ""), ("ytterbium", "иттербий", "иттербия", ""),
    ("lutetium", "лютеций", "лютеция", ""), ("hafnium", "гафний", "гафния", "гафнат"), ("tantalum", "тантал", "тантала", "танталат"), ("tungsten", "вольфрам", "вольфрама", "вольфрамат"), ("rhenium", "рений", "рения", "ренат"),
    ("osmium", "осмий", "осмия", "осмат"), ("iridium", "иридий", "иридия", "иридат"), ("platinum", "платина", "платины", "платинат"), ("gold", "золото", "золота", "аурат"), ("mercury", "ртуть", "ртути", "меркурат"),
    ("thallium", "таллий", "таллия", "таллат"), ("lead", "свинец", "свинца", "плюмбат"), ("bismuth", "висмут", "висмута", "висмутат"), ("polonium", "полоний", "полония", ""), ("astatine", "астат", "астата", ""),
    ("radon", "радон", "радона", ""), ("francium", "франций", "франция", ""), ("radium", "радий", "радия", ""), ("actinium", "актиний", "актиния", ""), ("thorium", "торий", "тория", "торат"),
    ("protactinium", "протактиний", "протактиния", ""), ("uranium", "уран", "урана", "уранат"), ("neptunium", "нептуний", "нептуния", ""), ("plutonium", "плутоний", "плутония", ""), ("americium", "америций", "америция", ""),
    ("ammonium", "аммоний", "аммония", ""),
];

/// Anions of salts, and what binary compounds end in.
pub(super) const ANIONS: &[(&str, &str)] = &[
    ("oxide", "оксид"), ("peroxide", "пероксид"), ("hydroxide", "гидроксид"), ("hydride", "гидрид"), ("fluoride", "фторид"), ("chloride", "хлорид"), ("bromide", "бромид"), ("iodide", "иодид"),
    ("sulfide", "сульфид"), ("selenide", "селенид"), ("telluride", "теллурид"), ("nitride", "нитрид"), ("phosphide", "фосфид"), ("azide", "азид"), ("cyanide", "цианид"), ("cyanate", "цианат"),
    ("thiocyanate", "тиоцианат"), ("nitrate", "нитрат"), ("nitrite", "нитрит"), ("sulfate", "сульфат"), ("sulfite", "сульфит"), ("thiosulfate", "тиосульфат"), ("disulfite", "дисульфит"),
    ("peroxydisulfate", "пероксодисульфат"), ("phosphate", "фосфат"), ("diphosphate", "дифосфат"), ("phosphonate", "фосфонат"), ("phosphite", "фосфит"), ("carbonate", "карбонат"), ("oxalate", "оксалат"), ("borate", "борат"),
    ("tetrafluoroborate", "тетрафтороборат"), ("phosphinate", "фосфинат"), ("triphosphate", "трифосфат"), ("tetraphosphate", "тетрафосфат"), ("pentaphosphate", "пентафосфат"), ("hydrogen diphosphate", "гидродифосфат"), ("phosphorochloridate", "фосфорохлоридат"), ("phosphorodichloridite", "фосфородихлоридит"), ("phosphoramidite", "фосфорамидит"), ("phosphorodithioate", "фосфородитиоат"), ("hexafluoroantimonate", "гексафтороантимонат"), ("hexafluoroarsenate", "гексафтороарсенат"), ("tetrahydridoaluminate", "тетрагидридоалюминат"), ("tetrachloridoaluminate", "тетрахлоридоалюминат"), ("tetrabromidoaluminate", "тетрабромидоалюминат"), ("tetrafluoridoaluminate", "тетрафторидоалюминат"), ("hexafluoridoaluminate", "гексафторидоалюминат"), ("tetrahydroxidoaluminate", "тетрагидроксидоалюминат"), ("tris(acetyloxy)hydridoborate", "трис(ацетилокси)гидридоборат"), ("cyanotrihydridoborate", "цианотригидридоборат"), ("tetrahydridoborate", "тетрагидридоборат"), ("(²H₄)borohydride", "(²H₄)борогидрид"), ("amide", "амид"), ("trithiocarbonate", "тритиокарбонат"), ("sulfamate", "сульфамат"), ("chlorosulfamate", "хлорсульфамат"), ("pertechnetate", "пертехнетат"), ("perrhenate", "перренат"), ("trioxidophosphate(3−)", "триоксидофосфат(3−)"), ("triiodide", "трииодид"), ("tribromide", "трибромид"), ("trichloride", "трихлорид"), ("aluminate", "алюминат"), ("silicate", "силикат"), ("hexafluorosilicate", "гексафторосиликат"), ("hexafluorophosphate", "гексафторофосфат"),
    ("perchlorate", "перхлорат"), ("chlorate", "хлорат"), ("chlorite", "хлорит"), ("hypochlorite", "гипохлорит"), ("perbromate", "пербромат"), ("bromate", "бромат"), ("hypobromite", "гипобромит"),
    ("periodate", "периодат"), ("iodate", "иодат"), ("permanganate", "перманганат"), ("manganate", "манганат"), ("chromate", "хромат"), ("dichromate", "дихромат"), ("molybdate", "молибдат"),
    ("tungstate", "вольфрамат"), ("vanadate", "ванадат"), ("arsenate", "арсенат"), ("arsenite", "арсенит"), ("selenate", "селенат"), ("selenite", "селенит"), ("carbide", "карбид"), ("boride", "борид"),
    ("silicide", "силицид"), ("arsenide", "арсенид"), ("xenide", "ксенид"), ("tartrate", "тартрат"), ("citrate", "цитрат"), ("lactate", "лактат"), ("phthalate", "фталат"), ("benzene-1,2-dicarboxylate", "фталат"), ("stearate", "стеарат"),
    ("palmitate", "пальмитат"), ("oleate", "олеат"), ("salicylate", "салицилат"), ("succinate", "сукцинат"), ("malonate", "малонат"), ("maleate", "малеат"), ("fumarate", "фумарат"), ("ascorbate", "аскорбат"),
    // The alkoxides the book keeps (P-72.2.2.2.2), whose Russian names are built the same way.
    ("methoxide", "метоксид"), ("ethoxide", "этоксид"), ("propoxide", "пропоксид"), ("butoxide", "бутоксид"),
    ("tert-butoxide", "трет-бутоксид"), ("phenoxide", "феноксид"),
];

const HYDRATES: &[(&str, &str)] = &[
    ("hydrate", "гидрат"), ("monohydrate", "моногидрат"), ("dihydrate", "дигидрат"), ("trihydrate", "тригидрат"), ("tetrahydrate", "тетрагидрат"), ("pentahydrate", "пентагидрат"), ("hexahydrate", "гексагидрат"),
    ("heptahydrate", "гептагидрат"), ("octahydrate", "октагидрат"), ("nonahydrate", "нонагидрат"), ("decahydrate", "декагидрат"), ("undecahydrate", "ундекагидрат"), ("dodecahydrate", "додекагидрат"),
];

const MULTIPLIERS: &[(&str, &str)] = &[
    ("mono", "моно"), ("mon", "мон"), ("di", "ди"), ("tri", "три"), ("tetra", "тетра"), ("penta", "пента"), ("hexa", "гекса"), ("hepta", "гепта"), ("octa", "окта"), ("nona", "нона"), ("deca", "дека"), ("undeca", "ундека"), ("dodeca", "додека"),
];

fn lexicon() -> &'static Lexicon {
    static L: OnceLock<Lexicon> = OnceLock::new();
    L.get_or_init(|| Lexicon::new([CHAINS, ENDINGS, GROUPS, RINGS, HYDRIDES, LIGANDS].into_iter().flatten().copied(), str::to_string, |out, part| out.push_str(part)).fused())
}

fn find(table: &[(&'static str, &'static str)], w: &str) -> Option<&'static str> {
    table.iter().find(|x| x.0 == w).map(|x| x.1)
}

pub fn piece(s: &str) -> Option<String> {
    lexicon().piece(s).map(soft_ten)
}

/// The "к" of "дек" turns into "ц" before "ил", "ен" and "ин", also with locants between:
/// "децил", "додецил", "дец-1-ен", but "декан", "дека-1,3-диен".
fn soft_ten(name: String) -> String {
    const TEN: &str = "дек";
    let (mut out, mut rest) = (String::with_capacity(name.len()), name.as_str());
    while let Some(k) = rest.find(TEN) {
        let tail = &rest[k + TEN.len()..];
        let past_locants = tail.strip_prefix('-').and_then(|t| t.split_once('-')).filter(|x| !x.0.chars().any(|c| ('а'..='я').contains(&c)));
        let next = past_locants.map_or(tail, |x| x.1);
        out.push_str(&rest[..k]);
        out.push_str(if ["ил", "ен", "ин"].iter().any(|e| next.starts_with(e)) { "дец" } else { TEN });
        rest = tail;
    }
    out + rest
}

/// "iron(III)" → "железа(III)", and a complex: "гексаамминкобальта(III)".
fn cation(w: &str) -> Option<String> {
    let (name, state) = w.find('(').map_or((w, ""), |k| w.split_at(k));
    let bare = if state.chars().all(|c| "()0IVX".contains(c)) { ELEMENTS.iter().find(|e| e.0 == name).map(|e| format!("{}{}", e.2, state)) } else { None };
    bare.or_else(|| complex_in(w, true))
}

/// A word without the brackets that close it: "benzene-1,2-bis(thiolate)" ends in "-ate" too.
fn unclosed(word: &str) -> &str {
    word.trim_end_matches([')', ']', '}'])
}

/// Whether a word closes with several like endings: "benzene-1,2-bis(thiolate)",
/// "2,2′-oxydi(ethan-1-olate)". Not "bis(methoxyacetate)", which is several anions.
fn like_endings(word: &str) -> bool {
    let mut depth = 0;
    let open = word.char_indices().rev().find(|(_, c)| {
        match c {
            ')' | ']' | '}' => depth += 1,
            '(' | '[' | '{' => depth -= 1,
            _ => {}
        }
        depth == 0
    });
    let head = open.map_or("", |(i, _)| &word[..i]);
    head.len() + 1 < word.len()
        && ["bis", "tris", "tetrakis", "pentakis", "hexakis", "di", "tri", "tetra"].iter().any(|m| head.strip_suffix(m).is_some_and(|h| !h.is_empty()))
}

/// An organic cation in the genitive: "1-methylpyridin-1-ium" → "1-метилпиридин-1-ия",
/// "ethane-1,2-bis(aminium)" → "этан-1,2-бис(аминия)". Several like cations are not counted, as
/// metals are not: "bis(N,N,N-trimethylmethanaminium)" → "N,N,N-триметилметанаминия".
fn organic_cation(word: &str) -> Option<String> {
    let one = ["bis", "tris", "tetrakis", "di", "tri", "tetra"].iter().find_map(|m| word.strip_prefix(m).and_then(crate::iupac::enclosure_inner));
    let name = piece(one.unwrap_or(word))?;
    let (stem, close) = name.split_at(unclosed(&name).len());
    Some(format!("{}ия{close}", stem.strip_suffix("ий")?))
}

/// "dihydrogen phosphate" → "дигидрофосфат", "3-methylbutanoate" → "3-метилбутаноат".
fn anion(words: &[&str]) -> Option<String> {
    let (acid, word) = match words {
        [w] => ("", *w),
        ["hydrogen", w] => ("гидро", *w),
        ["dihydrogen", w] => ("дигидро", *w),
        _ => return None,
    };
    // "гидрофталат", but "гидробензол-…" would be a hydrogenated benzene: only with the short names.
    // Also N⁻ and B⁻ anions: "5-фенил-2H-тетразол-2-ид", "трифтор(фенил)борануид".
    let ring_ide = word.strip_suffix("-ide").is_some_and(crate::iupac::ends_in_locant);
    // And anions named as whole compounds: the cage borates ("…-1-борануидабицикло[2.2.2]октан"),
    // names with "oxido" or "sulfonato" ("N-[…-1-сульфонатоазетидин-3-ил]ацетамид").
    let whole_anion = word.contains("uida") || word.contains("oxido") || word.contains("sulfonato") || word.contains("phosphonato");
    let ends_in_ate = word.ends_with("ate") || unclosed(word).ends_with("ate") && like_endings(word);
    let systematic = || if acid.is_empty() && (ends_in_ate || ring_ide || ["azanide", "methanide", "uide", "aminide", "anilinide", "phosphanide"].iter().any(|e| word.ends_with(e)) || whole_anion) { piece(word) } else { None };
    let whole_complex = || if acid.is_empty() && word.ends_with(')') { complex(word) } else { None };
    let name = find(ANIONS, word).map(str::to_string).or_else(systematic).or_else(whole_complex)?;
    Some(format!("{acid}{name}"))
}

/// Salts, oxides and other compounds named by two classes: "сульфат натрия", "оксид
/// ванадия(V)", "пентаоксид диазота".
fn salt(words: &[&str]) -> Option<String> {
    let k = words.iter().take_while(|w| cation(w).is_some()).count();
    // "hydrogen" is an element, and also part of "hydrogen carbonate".
    let k = if k > 1 && words[k - 1] == "hydrogen" { k - 1 } else { k };
    if k > 0 && k < words.len() {
        let cations: Vec<String> = words[..k].iter().map(|w| cation(w)).collect::<Option<_>>()?;
        if let Some(a) = anion(&words[k..]) {
            return Some(format!("{} {}", a, cations.join("-")));
        }
    }
    // "dinitrogen pentaoxide", "carbon monoxide".
    let [a, b] = words else { return None };
    let split = |w: &str, ok: &dyn Fn(&str) -> Option<String>| -> Option<String> {
        if let Some(x) = ok(w) {
            return Some(x);
        }
        MULTIPLIERS.iter().find_map(|(en, ru)| Some(format!("{}{}", ru, ok(w.strip_prefix(en)?)?)))
    };
    let first = split(a, &|w| cation(w))?;
    let second = split(b, &|w| if w.ends_with("ide") { find(ANIONS, w).map(str::to_string) } else { None })?;
    Some(format!("{second} {first}"))
}

/// The hydrogen atoms an acid ester keeps.
const HYDROGENS: &[(&str, &str)] = &[
    ("hydrogen", "гидро"), ("dihydrogen", "дигидро"), ("trihydrogen", "тригидро"), ("tetrahydrogen", "тетрагидро"), ("pentahydrogen", "пентагидро"),
];

/// Where the last bracket of a name that closes one opens.
fn last_bracket(name: &str) -> Option<usize> {
    let mut level = 0;
    if !name.ends_with([')', ']', '}']) {
        return None;
    }
    name.char_indices().rev().find_map(|(k, c)| {
        match c {
            ')' | ']' | '}' => level += 1,
            '(' | '[' | '{' => level -= 1,
            _ => {}
        }
        (level == 0).then_some(k)
    })
}

/// Several like acids: "methylenebis(phosphonic acid)" → "метиленбис(фосфоновая кислота)".
/// Several esters of one group: "ethane-1,2-diyl bis(dihydrogen phosphate)" →
/// "(этан-1,2-диил)бис(дигидрофосфат)", "tetraethyl methylenebis(phosphonate)" → "тетраэтил
/// метиленбис(фосфонат)".
fn several_like(name: &str) -> Option<String> {
    let open = last_bracket(name)?;
    const MANY: [&str; 5] = ["bis", "tris", "tetrakis", "pentakis", "hexakis"];
    let (head, inner) = (&name[..open], &name[open + 1..name.len() - 1]);
    if !MANY.iter().any(|m| head.ends_with(m)) {
        return None;
    }
    if let Some(acid) = inner.strip_suffix(" acid").filter(|a| !a.contains(' ') && !head.contains(' ')) {
        let close = &name[name.len() - 1..];
        let n = piece(&format!("{head}{}{acid}{close}", &name[open..=open]))?;
        return n.strip_suffix(close).filter(|n| n.ends_with("ая")).map(|n| format!("{n} кислота{close}"));
    }
    // The groups in front, apart by spaces outside brackets.
    let mut level = 0;
    let space = head.char_indices().filter_map(|(k, c)| {
        match c {
            '(' | '[' | '{' => level += 1,
            ')' | ']' | '}' => level -= 1,
            _ => {}
        }
        (c == ' ' && level == 0).then_some(k)
    });
    let spaces: Vec<usize> = space.collect();
    let (group, many) = head.split_at(*spaces.last()?);
    let many = &many[1..];
    if spaces.len() != 1 || !unclosed(group).ends_with("yl") && !group.ends_with("phenylene") {
        return None;
    }
    if MANY.contains(&many) {
        let acid = match inner.split(' ').collect::<Vec<_>>()[..] {
            [h, "phosphate"] => format!("{}фосфат", find(HYDROGENS, h)?),
            _ => return None,
        };
        return Some(format!("{}{}({acid})", enclose(&piece(group)?), piece(many)?));
    }
    if inner.contains(' ') || !inner.ends_with("ate") {
        return None;
    }
    let g = piece(group)?;
    let g = if g.chars().any(|c| c.is_ascii_digit() || "([{".contains(c)) && !multiplied(&g) { enclose(&g) } else { g };
    Some(format!("{g} {}", piece(&name[group.len() + 1..])?))
}

/// Esters of phosphoric, phosphorous, phosphonic and sulfuric acid, and their salts, as for
/// carboxylic esters ("этил 3-метилбутаноат"): the groups, then the acid's word,
/// "диэтил [2-(…)фенил]фосфонат", "(пиридин-3-ил)метилгидрофосфат", "бис(дифенилметил)фосфат
/// калия", "пропилсульфат натрия".
fn ester_of_p_or_s(words: &[&str]) -> Option<String> {
    let [head @ .., last] = words else { return None };
    let class_ok = ["phosphate", "phosphite", "phosphonate", "phosphinate", "sulfate", "sulfite"].iter().any(|c| last.ends_with(c));
    if !class_ok || head.is_empty() {
        return None;
    }
    let mut rest = head;
    // A metal first: "potassium …", "disodium …".
    let mut metal = None;
    if let [first, more @ ..] = rest {
        let bare = MULTIPLIERS.iter().find_map(|(en, _)| first.strip_prefix(en).filter(|r| ELEMENTS.iter().any(|e| e.0 == *r))).unwrap_or(first);
        if let Some(e) = ELEMENTS.iter().find(|e| e.0 == bare) {
            metal = Some(e.2);
            rest = more;
        }
    }
    // "hydrogen", "dihydrogen" just before the acid's word.
    let mut hyd = "";
    if let [more @ .., h] = rest {
        if let Some(ru) = find(HYDROGENS, h) {
            hyd = ru;
            rest = more;
        }
    }
    if (rest.is_empty() && metal.is_none()) || !rest.iter().all(|w| w.ends_with("yl") || w.ends_with("yl)") || w.ends_with("yl]") || w.ends_with("yl}")) {
        return None;
    }
    // Groups with locants or brackets are enclosed, unless they are one enclosure already or
    // a multiplied group ("бис(дифенилметил)").
    let one_enclosure = |g: &str| {
        let ch: Vec<char> = g.chars().collect();
        if !ch.first().is_some_and(|c| "([{".contains(*c)) {
            return false;
        }
        let mut depth = 0;
        for (k, c) in ch.iter().enumerate() {
            match c {
                '(' | '[' | '{' => depth += 1,
                ')' | ']' | '}' => {
                    depth -= 1;
                    if depth == 0 && k + 1 < ch.len() {
                        return false;
                    }
                }
                _ => {}
            }
        }
        true
    };
    let groups: Vec<String> = rest
        .iter()
        .map(|w| piece(w).map(|g| if g.chars().any(|c| c.is_ascii_digit() || "([{".contains(c)) && !one_enclosure(&g) && !multiplied(&g) { enclose(&g) } else { g }))
        .collect::<Option<_>>()?;
    let plain_acid = find(ANIONS, last);
    let acid = plain_acid.map(str::to_string).or_else(|| piece(last))?;
    let mut out = groups.join("-");
    // "гидро" is one word with the alcohol's group and with an acid word that opens a bracket, and
    // has a hyphen before another one with a group of its own: "этилгидро(4-хлорфенил)фосфонат",
    // "этилгидро-фенилфосфонат".
    let glued = hyd.is_empty() || plain_acid.is_some() || acid.starts_with(['(', '[', '{']);
    let tail = format!("{hyd}{}{acid}", if glued { "" } else if stands_apart(&acid) { " " } else { "-" });
    // Also before an acid word with its own group after two or more ester groups:
    // "метил-(2-фенилэтил)-этенилфосфонат", or the acid's group would read as part of the last
    // ester group.
    if !out.is_empty() {
        if stands_apart(&tail) {
            out.push(' ');
        } else if groups.len() >= 2 && plain_acid.is_none() {
            out.push('-');
        }
    }
    out.push_str(&tail);
    Some(match metal {
        Some(m) => format!("{out} {m}"),
        None => out,
    })
}

/// The acids of adducts: "hydrochloride" → "гидрохлорид".
const ADDUCT_ACIDS: [(&str, &str); 3] = [("hydrochloride", "гидрохлорид"), ("hydrobromide", "гидробромид"), ("hydroiodide", "гидроиодид")];

/// An adduct with HCl, HBr, HI or water: the class word first and the compound in the
/// genitive, "гидрохлорид пиридин-2-амина"; where the genitive can't be made, the compound
/// first: "… гидрохлорид". Water stands after the name of the salt or compound, as in English:
/// "сульфат меди(II) пентагидрат", "гидрохлорид пиридин-2-амина дигидрат".
fn adduct(words: &[&str]) -> Option<String> {
    let mut rest = words;
    let mut water = None;
    if let [head @ .., last] = rest {
        if let Some(h) = find(HYDRATES, last) {
            water = Some(h);
            rest = head;
        }
    }
    let mut acid = None;
    if let [head @ .., last] = rest {
        for (en, ru) in ADDUCT_ACIDS {
            for (m_en, m_ru) in [("", ""), ("di", "ди"), ("tri", "три"), ("tetra", "тетра"), ("penta", "пента"), ("hexa", "гекса"), ("hepta", "гепта"), ("octa", "окта"), ("nona", "нона"), ("deca", "дека")] {
                if *last == format!("{m_en}{en}") {
                    acid = Some(format!("{m_ru}{ru}"));
                }
            }
        }
        if acid.is_some() {
            rest = head;
        }
    }
    if (water.is_none() && acid.is_none()) || rest.is_empty() {
        return None;
    }
    let base = whole(&rest.join(" "))?;
    let named = match acid {
        Some(a) => genitive(&base).map_or_else(|| format!("{base} {a}"), |g| format!("{a} {g}")),
        None => base,
    };
    Some(water.map_or(named.clone(), |w| format!("{named} {w}")))
}

/// A compound name in the genitive: "пиридин-2-амин" → "пиридин-2-амина", "…бутановая
/// кислота" → "…бутановой кислоты", "…-1-ий" → "…-1-ия", "этил 4-аминобензоат" → "этил
/// 4-аминобензоата". None for other names of several words.
pub(super) fn genitive(name: &str) -> Option<String> {
    if let Some(head) = name.strip_suffix(" кислота") {
        let adj = head.strip_suffix("ая").map(|h| format!("{h}ой")).or_else(|| head.strip_suffix("яя").map(|h| format!("{h}ей")))?;
        if adj.contains(' ') {
            return None;
        }
        return Some(format!("{adj} кислоты"));
    }
    if let Some((groups, acid)) = name.rsplit_once(' ') {
        let ester = groups.split(' ').all(|g| ["ил", "илен", "амино"].iter().any(|e| unclosed(g).ends_with(e))) && acid.ends_with("ат");
        return ester.then(|| genitive(acid)).flatten().map(|a| format!("{groups} {a}"));
    }
    let last = name.chars().last()?;
    let cut = |k: usize| name.chars().take(name.chars().count() - k).collect::<String>();
    Some(match last {
        'й' if name.ends_with("ий") => format!("{}ия", cut(2)),
        'ь' => format!("{}я", cut(1)),
        'а' => {
            let before = name.chars().rev().nth(1)?;
            format!("{}{}", cut(1), if "кгхжшщч".contains(before) { 'и' } else { 'ы' })
        }
        c if "бвгджзклмнпрстфхцчшщ".contains(c) => format!("{name}а"),
        _ => return None,
    })
}

/// The nominative of a compound name in the genitive, as candidates: "пиридин-2-амина" →
/// "пиридин-2-амин", "…бутановой кислоты" → "…бутановая кислота", "ацетата натрия" → "ацетат
/// натрия".
pub(super) fn nominatives(g: &str) -> Vec<String> {
    let mut out = Vec::new();
    if let Some((anion, cation)) = g.split_once(' ').filter(|(_, c)| !c.contains(' ')) {
        let (word, close) = anion.split_at(unclosed(anion).len());
        if let Some(h) = word.strip_suffix('а') {
            out.push(format!("{h}{close} {cation}"));
        }
    }
    if let Some(head) = g.strip_suffix(" кислоты") {
        if let Some(h) = head.strip_suffix("ой") {
            out.push(format!("{h}ая кислота"));
        }
        if let Some(h) = head.strip_suffix("ей") {
            out.push(format!("{h}яя кислота"));
        }
        return out;
    }
    if let Some(h) = g.strip_suffix("ия") {
        out.push(format!("{h}ий"));
    }
    if let Some(h) = g.strip_suffix('я') {
        out.push(format!("{h}ь"));
    }
    if let Some(h) = g.strip_suffix('а') {
        out.push(h.to_string());
    }
    if let Some(h) = g.strip_suffix('ы').or_else(|| g.strip_suffix('и')) {
        out.push(format!("{h}а"));
    }
    out.push(g.to_string());
    out
}

/// Reads an adduct in either order: "гидрохлорид пиридин-2-амина", "пиридин-2-амин
/// гидрохлорид", "анилина гидрохлорид", "дигидрат гидрохлорида …", "… дигидрат".
fn adduct_readings(name: &str) -> Vec<String> {
    let classes: Vec<(String, String)> = {
        let mut v = Vec::new();
        for (en, ru) in ADDUCT_ACIDS {
            for (m_en, m_ru) in [("", ""), ("di", "ди"), ("tri", "три"), ("tetra", "тетра"), ("penta", "пента"), ("hexa", "гекса"), ("hepta", "гепта"), ("octa", "окта"), ("nona", "нона"), ("deca", "дека")] {
                v.push((format!("{m_ru}{ru}"), format!("{m_en}{en}")));
            }
        }
        for (en, ru) in HYDRATES {
            v.push((ru.to_string(), en.to_string()));
            // "дигидрат гидрохлорида …".
            for (aen, aru) in ADDUCT_ACIDS {
                for (m_en, m_ru) in [("", ""), ("di", "ди"), ("tri", "три")] {
                    v.push((format!("{ru} {m_ru}{aru}а"), format!("{m_en}{aen} {en}")));
                }
            }
        }
        // Longer forms first: "дигидрохлорид" before "гидрохлорид".
        v.sort_by_key(|x| std::cmp::Reverse(x.0.len()));
        v
    };
    let mut out = Vec::new();
    for (ru, en) in &classes {
        // The class word first, the compound in the genitive.
        if let Some(rest) = name.strip_prefix(&format!("{ru} ")) {
            for nom in nominatives(rest) {
                out.extend(readings(&nom).into_iter().map(|r| format!("{r} {en}")));
            }
            if !out.is_empty() {
                return out;
            }
        }
        // The compound first: "пиридин-2-амин гидрохлорид".
        if !ru.contains(' ') {
            if let Some(rest) = name.strip_suffix(&format!(" {ru}")) {
                out.extend(readings(rest).into_iter().map(|r| format!("{r} {en}")));
                // (Or in the genitive, as pharmacists write it: "анилина гидрохлорид".)
                for nom in nominatives(rest).iter().filter(|n| *n != rest) {
                    out.extend(readings(nom).into_iter().map(|r| format!("{r} {en}")));
                }
                if !out.is_empty() {
                    return out;
                }
            }
        }
    }
    out
}

/// Where the acid's part of an ester stands apart, after a space: its name begins with a number,
/// a letter for one, a bracket or a configuration ("этил 3-метилбутаноат", "диметил
/// N-цианокарбонимидодитиоат"). Otherwise the two are one word, "метилацетат".
fn stands_apart(acid: &str) -> bool {
    !acid.starts_with(|c: char| c.is_lowercase())
}

/// What stands inside the brackets that enclose a whole piece of a name.
fn in_brackets(g: &str) -> Option<&str> {
    g.strip_prefix(['(', '[', '{']).and_then(|x| x.strip_suffix([')', ']', '}'])).filter(|x| {
        let mut d = 0;
        x.chars().all(|c| {
            match c {
                '(' | '[' | '{' => d += 1,
                ')' | ']' | '}' => d -= 1,
                _ => {}
            }
            d >= 0
        })
    })
}

/// The readings of a group, of what stands inside its brackets first.
fn group_readings(g: &str) -> Vec<String> {
    let mut r = in_brackets(g).map(readings).unwrap_or_default();
    r.extend(readings(g));
    r.retain(|x| !x.contains(' '));
    r
}

/// "этилгидро" → ("этил", "гидро"): the hydrogen an acid ester keeps, written as one word with
/// the alcohol's group.
fn kept_hydrogen(part: &str) -> Option<(&str, &str)> {
    ["пентагидро", "тетрагидро", "тригидро", "дигидро", "гидро"].iter().find_map(|w| part.strip_suffix(w).map(|g| (g, *w))).filter(|(g, _)| unclosed(g).ends_with("ил"))
}

/// Reads an ester whose alcohols and acid stand apart, by a space or, where there are two
/// alcohols or more, by hyphens: "этил 3-метилбутаноат", "метил-(2-фенилэтил)
/// (4-хлорфенил)фосфонат", "бензил-дифенилметил-бутандиоат", "этилгидро (4-хлорфенил)фосфонат".
fn apart_readings(name: &str) -> Vec<String> {
    let mut parts: Vec<&str> = Vec::new();
    let (mut depth, mut from) = (0i32, 0);
    // (After the last space all is the acid's: "… 6′-метил-1′,2′-дигидро[1,1′-бифенил]-2-карботиоат".)
    let mut space = None;
    for (k, c) in name.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            ' ' if depth == 0 => space = Some(k),
            _ => {}
        }
    }
    for (k, c) in name.char_indices() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            ' ' | '-' if depth == 0 && space.is_none_or(|s| k <= s) => {
                let part = &name[from..k];
                let group = ["ил", "илен", "амино"].iter().any(|e| unclosed(part).ends_with(e)) || find_russian(HYDROGENS, part);
                if let Some((g, h)) = kept_hydrogen(part) {
                    parts.extend([g, h]);
                    from = k + 1;
                } else if c == ' ' || group {
                    parts.push(part);
                    from = k + 1;
                }
            }
            _ => {}
        }
    }
    let acid = &name[from..];
    if parts.is_empty() || parts.len() > 5 || parts.len() == 1 && !name.contains(' ') || !["ат", "ит"].iter().any(|e| unclosed(acid).ends_with(e)) || find_russian(HYDRATES, acid) {
        return Vec::new();
    }
    let mut heads = vec![String::new()];
    for p in parts {
        let words: Vec<String> = match p {
            _ if find_russian(HYDROGENS, p) => HYDROGENS.iter().filter(|x| x.1 == p).map(|x| x.0.to_string()).collect(),
            _ => group_readings(p).into_iter().filter(|g| ["yl", "ylene", "amino"].iter().any(|e| unclosed(g).ends_with(e))).take(3).collect(),
        };
        heads = heads.iter().flat_map(|h| words.iter().map(move |w| if h.is_empty() { w.clone() } else { format!("{h} {w}") })).take(9).collect();
    }
    let acids: Vec<String> = readings(acid).into_iter().filter(|a| !a.contains(' ')).take(6).collect();
    acids.iter().flat_map(|a| heads.iter().map(move |h| format!("{h} {a}"))).collect()
}

/// Reads an ester of one group with several acids whose name is in brackets, written as one
/// word: "(этан-1,2-диил)бис(хлорацетат)", "1,4-фениленбис(4-метилбензоат)",
/// "(бутан-1,4-диил)ди(метансульфонат)".
fn counted_acids_readings(name: &str) -> Vec<String> {
    if !["ат", "ит"].iter().any(|e| unclosed(name).ends_with(e)) {
        return Vec::new();
    }
    // Where the last bracket opens, and the multiplier in front of it.
    let mut level = 0;
    let open = name.char_indices().rev().find_map(|(k, c)| {
        match c {
            ')' | ']' | '}' => level += 1,
            '(' | '[' | '{' => level -= 1,
            _ => {}
        }
        (level == 0).then_some(k)
    });
    let Some(head) = open.filter(|_| name.ends_with([')', ']', '}'])).map(|k| &name[..k]) else { return Vec::new() };
    const MANY: [(&str, &str); 8] = [("бис", "bis"), ("трис", "tris"), ("тетракис", "tetrakis"), ("пентакис", "pentakis"), ("гексакис", "hexakis"), ("ди", "di"), ("три", "tri"), ("тетра", "tetra")];
    let Some((before, many)) = MANY.iter().find_map(|(m, en)| head.strip_suffix(m).map(|h| (h, *en))) else { return Vec::new() };
    let group = before.trim_end_matches('-');
    // (Not a parent named twice, whose numbers come first: "4,4′-(пропан-1,3-диил)бис(3-хлорбензоат)".)
    let parent = group.trim_start_matches(|c: char| c.is_ascii_digit() || ",′'″".contains(c)).strip_prefix('-').is_some_and(|r| in_brackets(r).is_some());
    if parent || !["ил", "илен", "илиден"].iter().any(|e| unclosed(group).ends_with(e)) {
        return Vec::new();
    }
    let groups: Vec<String> = group_readings(group).into_iter().filter(|g| ["yl", "ylene", "ylidene"].iter().any(|e| unclosed(g).ends_with(e))).take(3).collect();
    let mut acids: Vec<String> = readings(&name[before.len()..]).into_iter().filter(|a| !a.contains(' ')).take(6).collect();
    // ("…бис(диэтилфосфат)", "…бис(дигидрофосфат)": the acid with its other groups.)
    if let Some(acid) = in_brackets(&name[head.len()..]).filter(|a| a.ends_with("фосфат")) {
        acids.splice(0..0, readings(acid).into_iter().filter(|a| a.contains(' ')).take(2).map(|a| format!("{many}({a})")));
    }
    acids.iter().flat_map(|a| groups.iter().map(move |g| format!("{g} {a}"))).collect()
}

/// Whether a word is one of the Russian words of a table.
fn find_russian(table: &[(&str, &str)], word: &str) -> bool {
    table.iter().any(|x| x.1 == word)
}

/// Reads an ester of phosphoric, phosphorous, phosphonic or sulfuric acid as written by
/// `ester_of_p_or_s`: "[2-(…)фенил]-диэтилфосфат" → "2-(…)phenyl diethyl phosphate",
/// "этилгидро-фенилфосфонат" → "ethyl hydrogen phenylphosphonate".
fn ester_readings(name: &str) -> Vec<String> {
    const CLASSES: [(&str, &str); 12] = [("дигидрофосфит", "dihydrogen phosphite"), ("гидрофосфит", "hydrogen phosphite"), ("гидросульфит", "hydrogen sulfite"), ("сульфит", "sulfite"), ("гидрокарбонат", "hydrogen carbonate"), ("карбонат", "carbonate"), ("дигидрофосфат", "dihydrogen phosphate"), ("гидрофосфат", "hydrogen phosphate"), ("фосфат", "phosphate"), ("фосфит", "phosphite"), ("гидросульфат", "hydrogen sulfate"), ("сульфат", "sulfate")];
    if name.contains(' ') || !["фосфат", "фосфит", "фосфонат", "фосфинат", "сульфат", "сульфит", "карбонат"].iter().any(|c| name.ends_with(c)) {
        return Vec::new();
    }
    // The parts joined by hyphens outside any brackets.
    let mut parts: Vec<String> = Vec::new();
    let mut cur = String::new();
    let mut depth = 0i32;
    for c in name.chars() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        // A hyphen between parts follows a bracket or a letter and comes before one.
        if c == '-' && depth == 0 && cur.ends_with(|x: char| x.is_alphabetic() || ")]}".contains(x)) {
            parts.push(std::mem::take(&mut cur));
            continue;
        }
        cur.push(c);
    }
    parts.push(cur);
    // Only splits where each part is a group or the acid word: groups start with a bracket
    // or a letter, not a locant.
    if parts.iter().any(|p| p.is_empty() || p.starts_with(|c: char| c.is_ascii_digit())) || parts.len() > 6 {
        return Vec::new();
    }
    let group = group_readings;
    let last = parts.pop().unwrap_or_default();
    let mut hyd = "";
    if let Some((g, h)) = parts.last().and_then(|p| kept_hydrogen(p)).map(|(g, h)| (g.to_string(), h.to_string())) {
        parts.pop();
        parts.extend([g, h]);
    }
    if parts.last().is_some_and(|p| p == "гидро" || p == "дигидро") {
        hyd = if parts.pop().as_deref() == Some("гидро") { "hydrogen " } else { "dihydrogen " };
    }
    // The groups before the last part, each in English.
    let mut heads: Vec<String> = vec![String::new()];
    for p in &parts {
        let gs = group(p);
        if gs.is_empty() {
            return Vec::new();
        }
        heads = heads.iter().flat_map(|h| gs.iter().take(2).map(move |g| if h.is_empty() { g.clone() } else { format!("{h} {g}") })).collect();
    }
    // The last part: a group glued to the acid word, or the acid word alone.
    let mut tails: Vec<String> = Vec::new();
    // ("…тетрагидротрифосфат": the acids of several phosphorus atoms with their hydrogens first.)
    let chains = ["пентафосфат", "тетрафосфат", "трифосфат", "дифосфат"].iter().find(|w| last.ends_with(**w)).and_then(|w| {
        let en = ANIONS.iter().find(|x| x.1 == *w)?.0;
        let head = last.strip_suffix(w)?;
        let (h, more) = HYDROGENS.iter().rev().find_map(|x| head.strip_suffix(x.1).map(|r| (r, x.0)))?;
        Some((h.to_string(), format!("{more} {en}")))
    });
    if let Some((g, acid)) = chains {
        let is_group = |x: &String| ["yl", "ylene"].iter().any(|e| x.trim_end_matches([')', ']', '}']).ends_with(e));
        tails.extend(if g.is_empty() { vec![acid.clone()] } else { group(&g).into_iter().filter(is_group).take(2).map(|x| format!("{x} {acid}")).collect() });
    }
    for (ru, en) in CLASSES {
        if let Some(g) = last.strip_suffix(ru) {
            if g.is_empty() {
                tails.push(en.to_string());
            } else {
                // ("диэтилхлорфосфат" has no group "хлор": it is the acid's.)
                tails.extend(two_esters(&last));
                let is_group = |x: &String| ["yl", "ylene"].iter().any(|e| x.trim_end_matches([')', ']', '}']).ends_with(e));
                for x in group(g).into_iter().filter(is_group).take(2) {
                    tails.push(format!("{x} {en}"));
                }
            }
            break;
        }
    }
    if last.ends_with("фосфонат") || last.ends_with("фосфинат") {
        // "фенилфенилфосфонат", "(4-нитрофенил)фенилфосфонат": the group first, then the acid
        // with its own group. One group and the bare acid are the acid's anion first: "фенилфосфонат
        // натрия" is the salt of phenylphosphonic acid, but "диметилфосфонат" an ester. So they are
        // after two groups: "бис{…}-(…)фосфонат".
        let mut later = Vec::new();
        let full = parts.is_empty() || parts.iter().any(|p| p.starts_with("ди") || p.starts_with("бис"));
        for k in super::back::group_ends(&last, "ил") {
            let (g, acid) = last.split_at(k);
            for x in group(g).into_iter().take(1) {
                let one = full && matches!(acid, "фосфонат" | "фосфинат") && !["di", "tri", "bis("].iter().any(|m| x.starts_with(m));
                let to = if one { &mut later } else { &mut tails };
                to.extend(readings_plain(acid).into_iter().take(1).map(|a| format!("{x} {hyd}{a}")));
            }
        }
        tails.extend(readings_plain(&last).into_iter().take(1).map(|a| format!("{hyd}{a}")));
        tails.extend(later);
    }
    let mut out = Vec::new();
    for h in &heads {
        for t in &tails {
            out.push(if h.is_empty() { t.clone() } else { format!("{h} {t}") });
        }
    }
    out
}

/// Reads a salt: the anion, then the cation in the genitive: "хлорид натрия", "хлорид
/// триэтилазания", "хлорид анилиния", "3-метилбутаноат натрия", "гидросульфат …аммония",
/// "этил (4-хлорфенил)фосфонат натрия"; also with the cation first, as pharmacists write it:
/// "натрия хлорид", "меди(II) сульфат".
fn salt_readings(name: &str) -> Vec<String> {
    let after = name.rsplit_once(' ').map(|(an, cat)| salt_of(an, cat)).unwrap_or_default();
    if !after.is_empty() {
        return after;
    }
    name.split_once(' ').map(|(cat, an)| salt_of(an, cat)).unwrap_or_default()
}

/// Anions of reagents and older words for anions. They are read, never written.
pub(super) const OTHER_ANIONS: &[(&str, &str)] = &[
    ("borohydride", "боргидрид"), ("borohydride", "борогидрид"), ("aluminium hydride", "алюмогидрид"), ("aluminium hydride", "алюминийгидрид"),
    ("cyanoborohydride", "цианборгидрид"), ("cyanoborohydride", "цианоборгидрид"), ("cyanoborohydride", "цианоборогидрид"), ("cyanoborohydride", "цианборогидрид"),
    ("triacetoxyborohydride", "триацетоксиборгидрид"), ("triacetoxyborohydride", "триацетоксиборогидрид"), ("triethylborohydride", "триэтилборгидрид"),
    ("triethylborohydride", "триэтилборогидрид"), ("tri-sec-butylborohydride", "три-втор-бутилборгидрид"), ("tri-sec-butylborohydride", "три-втор-бутилборогидрид"),
    ("borodeuteride", "бородейтерид"), ("deuteride", "дейтерид"), ("bisulfate", "бисульфат"), ("disulfite", "метабисульфит"), ("disulfite", "пиросульфит"),
    ("persulfate", "персульфат"), ("peroxydisulfate", "пероксидисульфат"), ("dithionite", "дитионит"), ("hypophosphite", "гипофосфит"), ("pyrophosphate", "пирофосфат"),
    ("triphosphate", "триполифосфат"), ("hexafluoroantimonate", "гексафторантимонат"), ("hexafluoroarsenate", "гексафторарсенат"),
    ("hexafluorosilicate", "гексафторсиликат"), ("hexafluorosilicate", "кремнефторид"), ("dichromate", "бихромат"), ("hydrogen phthalate", "бифталат"), ("chlorochromate", "хлорхромат"),
    ("chlorochromate", "хлорохромат"), ("saccharinate", "сахаринат"), ("pyrrolidide", "пирролидид"), ("piperidide", "пиперидид"), ("morpholide", "морфолид"),
    ("tetramethylpiperidide", "тетраметилпиперидид"), ("2,2,6,6-tetramethylpiperidide", "2,2,6,6-тетраметилпиперидид"), ("thiomethoxide", "тиометилат"),
    ("thiomethoxide", "метилмеркаптид"), ("thioethoxide", "тиоэтилат"), ("thioethoxide", "этилмеркаптид"),
    ("bis(trifluoromethanesulfonyl)imide", "бис(трифторметансульфонил)имид"), ("bis(trifluoromethanesulfonyl)imide", "бис(трифторметилсульфонил)имид"),
    ("bis(trifluoromethanesulfonyl)imide", "трифлимид"), ("bis(fluorosulfonyl)imide", "бис(фторсульфонил)имид"), ("acetylacetonate", "ацетилацетонат"),
    ("metasilicate", "метасиликат"), ("picrate", "пикрат"), ("metavanadate", "метаванадат"), ("tetrahydroborate", "тетрагидроборат"), ("tetrahydroaluminate", "тетрагидроалюминат"),
    ("hexamethyldisilazane", "гексаметилдисилазан"), ("bitartrate", "битартрат"), ("2-ethylhexanoate", "октоат"), ("acetylide", "ацетиленид"), ("phenylacetylide", "фенилацетиленид"), ("phenylacetylide", "фенилацетилид"),
];

/// The readings of a salt with this anion and this cation, which is in the genitive.
fn salt_of(an: &str, cat: &str) -> Vec<String> {
    // (A salt of benzilic acid and the alcoholate of benzyl alcohol have the same name.)
    if an == "бензилат" {
        return Vec::new();
    }
    // (A cation is quickly told, and most names end in none.)
    let cations = cation_readings(cat);
    if cations.is_empty() {
        return Vec::new();
    }
    // The anion: a word of the table (also with "гидро"/"дигидро"), or an organic one.
    let mut anions: Vec<String> = Vec::new();
    for (pre_ru, pre_en) in [("", ""), ("гидро", "hydrogen "), ("дигидро", "dihydrogen ")] {
        if let Some(a) = an.strip_prefix(pre_ru) {
            if let Some((en, _)) = ANIONS.iter().chain(OTHER_ANIONS).find(|x| x.1 == a) {
                anions.push(format!("{pre_en}{en}"));
            }
        }
    }
    // (An anion may be named as a whole compound: "…-1-сульфонатоазетидин-3-он натрия".)
    if anions.is_empty() && (["ат", "ит", "ид"].iter().any(|e| unclosed(an).ends_with(e)) || ["оксидо", "сульфонато", "сульфинато", "фосфонато", "карбоксилато", "борануида"].iter().any(|w| an.contains(w))) {
        anions.extend(readings(an));
    }
    if anions.is_empty() {
        anions.extend(complex_readings(an, false));
    }
    if anions.is_empty() {
        return Vec::new();
    }
    let mut out = Vec::new();
    for c in &cations {
        for a in &anions {
            out.push(format!("{c} {a}"));
        }
    }
    out
}

/// The half esters of the usual dicarboxylic acids: "метилгидросукцинат", "этил гидромалонат".
/// They are read, never written.
fn half_ester_readings(name: &str) -> Vec<String> {
    const ACIDS: [(&str, &str); 16] = [
        ("оксалат", "oxalate"), ("малонат", "malonate"), ("сукцинат", "succinate"), ("глутарат", "glutarate"), ("адипат", "adipate"), ("пимелат", "pimelate"), ("суберат", "suberate"), ("азелат", "azelate"),
        ("себацинат", "sebacate"), ("малеат", "maleate"), ("малеинат", "maleate"), ("фумарат", "fumarate"), ("изофталат", "isophthalate"), ("терефталат", "terephthalate"), ("фталат", "phthalate"), ("бутандиоат", "butanedioate"),
    ];
    let Some((group, acid)) = ACIDS.iter().find_map(|(ru, en)| name.strip_suffix(ru)?.strip_suffix("гидро").map(|g| (g.trim_end_matches([' ', '-']), *en))) else { return Vec::new() };
    if group.is_empty() || crate::smallacids::off() {
        return Vec::new();
    }
    group_readings(group).into_iter().filter(|g| ["yl", "ylene"].iter().any(|e| unclosed(g).ends_with(e))).take(2).map(|g| format!("{g} hydrogen {acid}")).collect()
}

/// The cations of a salt in the genitive, one or several: "натрия", "калия-натрия",
/// "метанаминия-свинца(II)".
fn cation_readings(cat: &str) -> Vec<String> {
    let one = one_cation(cat);
    if !one.is_empty() {
        return one;
    }
    for (k, _) in cat.match_indices('-') {
        let Some(first) = one_cation(&cat[..k]).into_iter().next() else { continue };
        let Some(others) = cation_readings(&cat[k + 1..]).into_iter().next() else { continue };
        let mut words = vec![first.as_str()];
        words.extend(others.split(' '));
        words.sort_unstable();
        return vec![words.join(" ")];
    }
    Vec::new()
}

/// One cation in the genitive: a metal ("натрия", "железа(III)"), an organic one ("анилиния"),
/// a complex ("гексаамминкобальта(III)").
fn one_cation(cat: &str) -> Vec<String> {
    let (name, state) = match cat.strip_suffix(')').and_then(|c| c.rfind('(')) {
        Some(k) if cat[k + 1..cat.len() - 1].chars().all(|c| "0IV−-+123456789".contains(c)) => cat.split_at(k),
        _ => (cat, ""),
    };
    let mut out: Vec<String> = ELEMENTS.iter().filter(|e| e.2 == name).map(|e| format!("{}{}", e.0, state)).collect();
    // ("Гидрофосфат динатрия", "фосфат тринатрия": the metal with its number.)
    if out.is_empty() && state.is_empty() && !crate::smallacids::off() {
        for (ru, en) in [("ди", "di"), ("три", "tri"), ("тетра", "tetra")] {
            let Some(one) = name.strip_prefix(ru) else { continue };
            out.extend(ELEMENTS.iter().filter(|e| e.2 == one).map(|e| format!("{en}{}", e.0)));
            if one == "аммония" {
                out.push(format!("{en}ammonium"));
            }
        }
    }
    if out.is_empty() {
        let (word, close) = cat.split_at(unclosed(cat).len());
        if let Some(h) = word.strip_suffix("ия") {
            out.extend(readings(&format!("{h}ий{close}")));
        }
    }
    if out.is_empty() {
        out.extend(complex_readings(cat, true));
    }
    out
}

/// Complexes read back: "дихлоридобис(пиридин)платина(II)", "гексацианидоферрат(II)"; as the
/// cation of a salt with the metal in the genitive, "гексаамминкобальта(III)".
fn complex_readings(name: &str, genitive: bool) -> Vec<String> {
    let (body, number) = match name.strip_suffix(')').and_then(|n| n.rfind('(')) {
        Some(k) if name[k + 1..name.len() - 1].chars().all(|c| "0IV−-+123456789".contains(c)) => name.split_at(k),
        _ => return Vec::new(),
    };
    let mut out = Vec::new();
    for (z, e) in crate::elements::ELEMENTS.iter().enumerate().skip(1) {
        if !crate::complex::is_metal(z as u8) {
            continue;
        }
        let Some(ru) = ELEMENTS.iter().find(|x| x.0.eq_ignore_ascii_case(e.name)) else { continue };
        for (anionic, metal) in [(false, if genitive { ru.2 } else { ru.1 }), (true, if genitive { "" } else { ru.3 })] {
            let Some(ligands) = body.strip_suffix(metal).filter(|l| !l.is_empty() && !metal.is_empty()) else { continue };
            let metal = crate::complex::metal_word(z as u8, anionic);
            out.extend(super::back::pieces(ligands, parts()).into_iter().take(24).map(|l| format!("{l}{metal}{}", number.replace('-', "−"))));
        }
    }
    out
}

/// Complexes: the metal comes last, "тетраамминмедь(II)", "гексацианидоферрат(II)".
fn complex(name: &str) -> Option<String> {
    complex_in(name, false)
}

/// The same, or the cation of a salt in the genitive: "тетраамминмеди(II)".
fn complex_in(name: &str, genitive: bool) -> Option<String> {
    if genitive && !name.ends_with(')') {
        return None;
    }
    // The oxidation or charge number at the end, if there is one.
    let (body, number) = match name.strip_suffix(')').and_then(|n| n.rfind('(')) {
        Some(k) if name[k + 1..name.len() - 1].chars().all(|c| "0IV−+123456789".contains(c)) => name.split_at(k),
        _ => (name, ""),
    };
    for (z, e) in crate::elements::ELEMENTS.iter().enumerate().skip(1) {
        if !crate::complex::is_metal(z as u8) {
            continue;
        }
        let Some(ru) = ELEMENTS.iter().find(|x| x.0.eq_ignore_ascii_case(e.name)) else { continue };
        for anionic in [false, true] {
            let Some(ligands) = body.strip_suffix(crate::complex::metal_word(z as u8, anionic).as_str()) else { continue };
            if anionic && genitive {
                continue;
            }
            let metal = if anionic { ru.3 } else if genitive { ru.2 } else { ru.1 };
            if metal.is_empty() || ligands.is_empty() {
                continue;
            }
            if let Some(l) = piece(ligands) {
                return Some(format!("{l}{metal}{number}"));
            }
        }
    }
    None
}

/// The letters of an ion of several carbamic acids on one group: "N,N′-(этан-1,2-диил)бис(карбамодитиоат)".
/// Without them the Russian name would be that of the ester of the diol, whose group is not
/// parted from the acid by a space: "(этан-1,2-диил)бис(карбамодитиоат)".
fn carbamate_letters(w: &str) -> &'static str {
    let acid = ["carbamate", "carbamothioate", "carbamodithioate"].iter().any(|a| w.trim_end_matches([')', ']', '}']).ends_with(a));
    let count = |many: &str, like: &str| [")", "]", "}"].iter().any(|b| w.contains(&format!("{b}{many}(")) || w.contains(&format!("{b}{many}[")) || w.ends_with(&format!("{b}{like}carbamate")));
    match () {
        _ if !acid || !w.starts_with(['(', '[', '{']) || crate::smallacids::off() => "",
        _ if count("bis", "di") => "N,N′-",
        _ if count("tris", "tri") => "N,N′,N″-",
        _ => "",
    }
}

pub fn whole(name: &str) -> Option<String> {
    if let Some(n) = find(super::ru_common::COMMON, name) {
        return Some(n.to_string());
    }
    // A formula that several compounds share: "butane or 2-methylpropane".
    if let Some((a, b)) = name.split_once(" or ") {
        let b = match b.strip_prefix("one of its isomers") {
            Some("") => "один из его изомеров".to_string(),
            Some(rest) => {
                let (count, formula) = rest.strip_prefix(" (")?.strip_suffix(')')?.split_once(" alkanes are ")?;
                format!("один из его изомеров (алканов с формулой {formula}: {count})")
            }
            None => whole(b)?,
        };
        return Some(format!("{} или {b}", whole(a)?));
    }
    let words: Vec<&str> = name.split(' ').collect();
    // Sulfonic anhydrides and diacyl peroxides: "ангидрид трифторметансульфоновой кислоты",
    // "дибензоилпероксид".
    if let Some(acid) = name.strip_suffix(" anhydride") {
        // A mixed anhydride is named in English alone for now ("acetic benzoic anhydride").
        if acid.contains(' ') {
            return None;
        }
        let a = whole(&format!("{acid} acid"))?;
        let stem = a.strip_suffix("ая кислота")?;
        return Some(format!("ангидрид {stem}ой кислоты"));
    }
    if let Some(head) = name.strip_suffix(" peroxide").filter(|h| !h.contains(' ')) {
        return Some(format!("{}пероксид", piece(head)?));
    }
    // An anion of the table on its own: "гексафторофосфат".
    if let Some(a) = find(ANIONS, name) {
        return Some(a.to_string());
    }
    if let Some(n) = adduct(&words) {
        return Some(n);
    }
    if let Some(n) = ester_of_p_or_s(&words) {
        return Some(n);
    }
    if let Some(n) = several_like(name) {
        return Some(n);
    }
    match words[..] {
        [w] => {
            if let Some(n) = complex(w) {
                return Some(n);
            }
            let n = piece(w)?;
            // An ending that belongs before "acid" doesn't stand alone.
            (!n.ends_with("ая")).then(|| format!("{}{n}", carbamate_letters(w)))
        }
        [w, "acid"] => piece(w).filter(|n| n.ends_with("ая")).map(|n| format!("{n} кислота")),
        // "P,P-диметилфосфинамид".
        [w, "amide"] if w.ends_with("phosphinic") => piece(&format!("{}amide", w.strip_suffix("ic")?)),
        // Thioic acids: "этантиовая S-кислота", "бензолкарботиовая O-кислота".
        [w, l @ ("S-acid" | "O-acid")] => piece(w).filter(|n| n.ends_with("тиовая")).map(|n| format!("{n} {}-кислота", &l[..1])),
        _ => salt(&words).or_else(|| class(&words)).or_else(|| two_alcohols(&words)),
    }
}

/// Whether a group has a multiplier in front of its brackets: "бис(4-нитрофенил)",
/// "ди(пиридин-2-ил)".
fn multiplied(group: &str) -> bool {
    ["бис", "трис", "тетракис"].iter().any(|m| group.starts_with(m)) || MULTIPLIERS.iter().any(|(_, m)| group.strip_prefix(m).is_some_and(|r| r.starts_with(['(', '[', '{'])))
}

/// Whether a group is counted: "дибутил", "бис(2-метилпропил)".
fn many_like(group: &str) -> bool {
    ["ди", "три", "тетра", "бис(", "бис[", "бис{", "трис(", "трис[", "трис{"].iter().any(|m| group.starts_with(m))
}

/// Esters of one acid with two alcohols: "метил-этил-карбонат", "метилэтилпропандиоат",
/// "(2-ацетамидоэтил)-метил-карбонат".
fn two_alcohols(words: &[&str]) -> Option<String> {
    let [a, b, acid] = *words else { return None };
    // Places on the acid ("4-benzyl 1-methyl 2-fluorobutanedioate", "O-ethyl S-methyl …") have no
    // settled form in Russian yet. (The numbers of two groups may be alike: "2-chloroethyl
    // 2-methylpropyl"; carbonic acid has no numbers.)
    let number = |w: &str| w.split_once('-').filter(|x| x.0.chars().all(|c| c.is_ascii_digit() || matches!(c, ',' | '′' | '″' | '‴'))).map(|x| x.0.to_string());
    if acid != "carbonate" && number(a).is_some() && number(b).is_some() && number(a) != number(b) || [a, b].iter().any(|w| w.starts_with(|c: char| c.is_ascii_uppercase())) {
        return None;
    }
    let closed = |w: &str| w.matches(['(', '[', '{']).count() == w.matches([')', ']', '}']).count();
    // (A group cited twice only beside an acid cited twice: "bis(2-methylpropyl) ethane-1,2-diyl
    // bis(ethenylphosphonate)".)
    let twice = like_endings(&format!("x{acid}")) && ["bis", "tris"].iter().any(|m| acid.starts_with(m));
    let group = |w: &str| (closed(w) && unclosed(w).ends_with("yl")).then(|| piece(w)).flatten().filter(|g| twice || !multiplied(g));
    let (first, second) = (group(a)?, group(b)?);
    let last = if acid == "carbonate" { find(ANIONS, acid)?.to_string() } else { piece(acid).filter(|x| unclosed(x).ends_with("ат"))? };
    // Two short groups and a chain are one word.
    let chain = |w: &str| ["methyl", "ethyl", "propyl", "butyl", "pentyl", "hexyl", "heptyl", "octyl", "nonyl", "decyl"].contains(&w);
    if chain(a) && chain(b) && last.ends_with("диоат") && last.starts_with(|c: char| c.is_lowercase()) {
        return Some(format!("{first}{second}{last}"));
    }
    // The group between two like acids is one word with them and with the groups at the ends, with
    // a hyphen where no bracket parts it from these: "бис(2-метилпропил)этан-1,2-диилбис(…)",
    // "дибутил-октан-1,8-диилбис(…)". (Its brackets stay where it begins with a number or has
    // brackets of its own.)
    if twice && many_like(&first) && ["diyl", "triyl"].iter().any(|e| unclosed(b).ends_with(e)) {
        let between = if stands_apart(&second) || second.contains(['(', '[', '{']) { enclose(&second) } else { second };
        let hyphen = if first.ends_with([')', ']', '}']) || between.starts_with(['(', '[', '{']) { "" } else { "-" };
        return Some(format!("{first}{hyphen}{between}{last}"));
    }
    let apart = |g: String| if g.chars().any(|c| c.is_ascii_digit() || "([{".contains(c)) && !multiplied(&g) { enclose(&g) } else { g };
    Some(format!("{}-{}{}{last}", apart(first), apart(second), if stands_apart(&last) { " " } else { "-" }))
}

/// Esters and other names of two organic parts: "этил 3-метилбутаноат", "(пропан-2-ил)ацетат",
/// "ацетилхлорид", "трифенилфосфиноксид".
fn class(words: &[&str]) -> Option<String> {
    // "N-butyl-N,N-diethylbutan-1-aminium hydrogen sulfate": a quaternary ammonium ion is named
    // from its amine, here and in English both.
    if let [a, "hydrogen", b] = *words {
        return Some(format!("гидро{} {}", find(ANIONS, b)?, organic_cation(a)?));
    }
    let [a, b] = *words else { return None };
    // An organic cation's salt: the anion, then the cation in the genitive, as for metal salts:
    // "хлорид тетраметиламмония", "иодид 1-пентилтиолан-1-ия"; also with an "-олат" anion.
    if let Some(cation) = organic_cation(a) {
        let ending = |x: &String| ["ат", "ит", "ид"].iter().any(|e| unclosed(x).ends_with(e));
        if let Some(an) = find(ANIONS, b).map(str::to_string).or_else(|| piece(b).filter(ending)).or_else(|| if b.ends_with(')') { complex(b) } else { None }) {
            return Some(format!("{an} {cation}"));
        }
    }
    // (Halides of acids named by an adjective, "diphenylphosphinous chloride", have no settled
    // form in Russian yet.)
    let first = piece(a).filter(|f| !f.ends_with("ая"))?;
    // Azoxy compounds: "(Z)-дифенилдиазеноксид", "…диазен-1-оксид".
    if first.ends_with("диазен") {
        if let Some(place) = b.strip_suffix("oxide").filter(|p| p.is_empty() || p.strip_suffix('-').is_some_and(|k| k.chars().all(|c| c.is_ascii_digit()))) {
            return Some(format!("{first}{}{place}оксид", if place.is_empty() { "" } else { "-" }));
        }
    }
    // Several like acids with brackets of their own, on one group: "(этан-1,2-диил)бис(хлорацетат)",
    // "[1,4-фениленбис(метилен)]бис(4-метилбензоат)".
    if like_endings(&format!("x{b}")) && ["bis", "tris", "tetrakis"].iter().any(|m| b.strip_prefix(m).is_some_and(|r| in_brackets(r).is_some())) && unclosed(b).ends_with("ate") {
        let many = ["диил", "триил", "тетраил", "фенилен", "метилен"].iter().any(|e| unclosed(&first).ends_with(e));
        // (Not "1,2-бис(тиоцианато)этан".)
        let acids = piece(b).filter(|x| unclosed(x).ends_with("ат") && !unclosed(x).ends_with("цианат"))?;
        return (many && first.contains(|c: char| c.is_ascii_digit())).then(|| format!("{}{acids}", enclose(&first)));
    }
    if b.ends_with("ate") || b == "nitrite" {
        // An N group as the alcohol part (an O-acyl hydroxylamine), enclosed and apart:
        // "[ацетил(бутил)амино]-метансульфонат" (glued it would be an aminosulfonate).
        if first.ends_with("амино") && a.ends_with("amino") {
            let acid = piece(b).filter(|x| x.ends_with("ат"))?;
            return Some(format!("{}{}{acid}", enclose(&first), if stands_apart(&acid) { " " } else { "-" }));
        }
        // ("(2-хлор-1,4-фенилен)диацетат", "метилендиацетат": one group for two acids.)
        let two_acids = ["фенилен", "метилен"].iter().any(|e| first.ends_with(e)) && ["di", "bis("].iter().any(|m| b.starts_with(m));
        if !two_acids && !["ил", "окси", "циано", ")", "]", "}"].iter().any(|e| first.ends_with(e)) {
            return None;
        }
        // Nitrates and nitrites, and carbonates of two like groups: "этилнитрат",
        // "(этан-1,2-диил)динитрат", "ди(пиридин-2-ил)карбонат".
        let many = MULTIPLIERS.iter().find_map(|(en, ru)| b.strip_prefix(en).filter(|r| *r == "nitrate").map(|_| *ru));
        let acid = match b {
            "nitrate" | "nitrite" => find(ANIONS, b)?.to_string(),
            "carbonate" if multiplied(&first) || first.starts_with("ди") => return Some(format!("{first}{}", find(ANIONS, b)?)),
            _ => match many {
                Some(m) => format!("{m}{}", find(ANIONS, "nitrate")?),
                None => piece(b)?,
            },
        };
        if !acid.ends_with("ат") && b != "nitrite" {
            return None;
        }
        // (Not the brackets of a multiplier again: "ди(пропан-2-ил)бутандиоат".)
        let group = if first.chars().any(|c| c.is_ascii_digit() || "([{".contains(c)) && !multiplied(&first) { enclose(&first) } else { first };
        return Some(format!("{group}{}{acid}", if stands_apart(&acid) { " " } else { "" }));
    }
    // Acid halides with any groups, glued: "пиридин-2-карбонилхлорид", "бутандиоилдихлорид".
    if ["oyl", "carbonyl", "sulfonyl", "acetyl", "formyl"].iter().any(|e| a.ends_with(e)) {
        for m in ["", "di", "tri", "tetra"] {
            if let Some(x) = b.strip_prefix(m).filter(|x| matches!(*x, "fluoride" | "chloride" | "bromide" | "iodide")) {
                let mr = ["", "ди", "три", "тетра"][["", "di", "tri", "tetra"].iter().position(|y| *y == m)?];
                return Some(format!("{first}{mr}{}", find(ANIONS, x)?));
            }
        }
    }
    if matches!(b, "fluoride" | "chloride" | "bromide" | "iodide" | "cyanide" | "azide" | "oxide" | "sulfide" | "selenide") && first.chars().all(|c| c.is_lowercase() || c == '-') {
        return Some(format!("{first}{}", find(ANIONS, b)?));
    }
    // Oxides and sulfides of phosphines and arsanes with any groups:
    // "(1-бензил-1H-1,2,3-триазол-4-ил)(дифенил)фосфиноксид", "трис(пропан-2-ил)арсанселенид".
    if matches!(b, "oxide" | "sulfide" | "selenide") && ["фосфин", "фосфан", "арсин", "арсан", "стибин", "стибан"].iter().any(|h| first.ends_with(h)) {
        return Some(format!("{first}{}", find(ANIONS, b)?));
    }
    None
}

/// Acids of phosphorus, sulfur and boron with several atoms of these in a row, several like
/// acids on one middle group, their esters, ylides and onium ions: written in Russian, and the
/// Russian name read as the same structure.
#[cfg(test)]
#[test]
fn acids_of_phosphorus_and_ylides_in_russian() {
    let g = super::grammar("ru");
    let mut wrong = Vec::new();
    for (smiles, name) in [
        ("CCOP(=O)(O)OP(=O)(O)O", "этилтригидродифосфат"),
        ("CCOP(=O)(O)OP(=O)(O)OP(=O)(O)O", "этилтетрагидротрифосфат"),
        ("OP(=O)(O)CP(=O)(O)O", "метиленбис(фосфоновая кислота)"),
        ("NC(P(=O)(O)O)P(=O)(O)O", "(аминометилен)бис(фосфоновая кислота)"),
        ("CCOP(=O)(OCC)CP(=O)(OCC)OCC", "тетраэтил метиленбис(фосфонат)"),
        ("CCOP(=O)(OCC)C(C)(O)P(=O)(OCC)OCC", "тетраэтил (1-гидроксиэтан-1,1-диил)бис(фосфонат)"),
        ("CCOP(=O)(OCC)Cc1ccc(cc1)CP(=O)(OCC)OCC", "тетраэтил [1,4-фениленбис(метилен)]бис(фосфонат)"),
        ("CCOP(C)(=O)CCP(C)(=O)OCC", "диэтил (этан-1,2-диил)бис(метилфосфинат)"),
        ("OP(=O)(O)OCCOP(=O)(O)O", "(этан-1,2-диил)бис(дигидрофосфат)"),
        ("OP(=O)(O)OCC(COP(=O)(O)O)OP(=O)(O)O", "(пропан-1,2,3-триил)трис(дигидрофосфат)"),
        ("OP(=O)(O)Oc1ccc(OP(=O)(O)O)cc1", "(1,4-фенилен)бис(дигидрофосфат)"),
        ("CC(C)COP(=O)(C=C)OCCOP(=O)(C=C)OCC(C)C", "бис(2-метилпропил)этан-1,2-диилбис(этенилфосфонат)"),
        ("CCCCOP(=O)(C=C)OCCCCCCOP(=O)(C=C)OCCCC", "дибутил-гексан-1,6-диилбис(этенилфосфонат)"),
        ("CCCCOP(=O)(C=C)OCC(c1ccccc1)OP(=O)(C=C)OCCCC", "дибутил(1-фенилэтан-1,2-диил)бис(этенилфосфонат)"),
        ("CC(C)COP(=O)(C=C)OCC(c1ccccc1)OP(=O)(C=C)OCC(C)C", "бис(2-метилпропил)(1-фенилэтан-1,2-диил)бис(этенилфосфонат)"),
        ("[Na+].OC(=O)CCP(=O)(O)[O-]", "гидро(2-карбоксиэтил)фосфонат натрия"),
        ("OP(=O)(Cl)OP(=O)(O)Cl", "1,3-дихлордифосфорная кислота"),
        ("CNP(=O)(O)OP(=O)(O)O", "N-метиламидодифосфорная кислота"),
        ("COP(=O)(C)CCC(=O)O", "3-[метокси(метилфосфоноил)]пропановая кислота"),
        ("OC(=O)CNP(=O)(O)O", "(фосфоноамино)уксусная кислота"),
        ("CB(O)CCB(C)O", "(этан-1,2-диил)бис(метилбориновая кислота)"),
        ("CP(C)(C)=C(C)C", "2-(триметилфосфанийил)пропан-2-ид"),
        ("C=P(c1ccccc1)(c1ccccc1)c1ccccc1", "(трифенилфосфанийил)метанид"),
        ("CCOC(=O)C=P(c1ccccc1)(c1ccccc1)c1ccccc1", "2-оксо-1-(трифенилфосфанийил)-2-этоксиэтан-1-ид"),
        ("C[S+](C)[CH-]C(=O)c1ccccc1", "1-(диметилсульфанийил)-2-оксо-2-фенилэтан-1-ид"),
        ("C=S(C)C", "диметил(метилиден)-λ⁴-сульфан"),
        ("COS(OC)(OC)OC", "тетраметокси-λ⁴-сульфан"),
        ("FS(F)(F)(F)(F)c1ccccc1", "фенилпента(фтор)-λ⁶-сульфан"),
        ("FS(F)(F)(F)(F)c1cccc(c1)S(F)(F)(F)(F)F", "(1,3-фенилен)бис(пентафтор-λ⁶-сульфан)"),
        ("C[P+](C)(C)O", "гидрокситри(метил)фосфаний"),
        ("Cl[P+](Cl)(Cl)Cl", "тетрахлорфосфаний"),
        ("C[Sb+](C)(C)C", "тетраметилстибаний"),
        ("C[AsH+](C)C", "триметиларсаний"),
        ("CP(C)(=O)c1ccc(cc1)P(C)(C)=O", "(1,4-фенилен)бис(диметил-λ⁵-фосфанон)"),
        ("OC(=O)CN(Cc1ccccc1)CC(=O)O", "2,2′-(бензилазандиил)диуксусная кислота"),
        ("PCCP", "(этан-1,2-диил)бис(фосфан)"),
        ("OCC12CC3CC(C1)CC(C3)(C2)CO", "(адамантан-1,3-диил)диметанол"),
        ("Nc1ccc(cc1)N(c1ccc(N)cc1)c1ccc(N)cc1", "N¹,N¹-бис(4-аминофенил)бензол-1,4-диамин"),
        ("Nc1ccc(cc1)Nc1ccc(N)cc1", "N¹-(4-аминофенил)бензол-1,4-диамин"),
        ("OS(=O)(=O)Cc1ccc(cc1)CS(=O)(=O)O", "(1,4-фенилен)диметансульфоновая кислота"),
        ("OS(=O)(=O)COCS(=O)(=O)O", "оксидиметансульфоновая кислота"),
        ("NCCNCCN", "N¹-(2-аминоэтил)этан-1,2-диамин"),
        ("CP(C)(C)=C=P(C)(C)C", "метандиилиденбис(триметил-λ⁵-фосфан)"),
        ("C=C=P(C)(C)C", "триметил(этенилиден)-λ⁵-фосфан"),
        ("CN(C)P(=O)(OC)CCC(=O)O", "3-[метокси(N,N-диметилфосфорамидоил)]пропановая кислота"),
        ("CCOP(=O)(OCC)NCc1ccccc1", "диэтил N-бензилфосфорамидат"),
        ("CCCCOP(=O)(OCCCC)NCc1ccccc1", "дибутил N-бензилфосфорамидат"),
        ("OS(=O)(=O)OS(=O)(=O)O", "дисерная кислота"),
        ("OC(=O)CCOP(=O)(O)OP(=O)(O)O", "3-[(1,3,3-тригидрокси-1,3-диоксо-1λ⁵,3λ⁵-дифосфоксан-1-ил)окси]пропановая кислота"),
        ("OP(=O)(O)OP(=O)(O)O", "дифосфорная кислота"),
    ] {
        let d = crate::formats::parse_smiles(smiles).unwrap();
        let own = super::names(g, || crate::names::structure_names(&d)).0.unwrap_or_default();
        if own != name {
            wrong.push(format!("{smiles}: {own}, not {name}"));
        }
        let back = crate::names::name_to_structure(name);
        if !back.is_some_and(|b| crate::names::same_structure(&crate::formats::expand_labels(&b), &crate::formats::expand_labels(&d))) {
            wrong.push(format!("{name} is not read back"));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

#[cfg(test)]
#[test]
fn names_in_russian() {
    let g = super::grammar("ru");
    for (smiles, name) in [
        ("CCC(CC)C(C)CC", "3-метил-4-этилгексан"),
        ("CC(C)CC(O)=O", "3-метилбутановая кислота"),
        ("CCOC(=O)CC(C)C", "этил 3-метилбутаноат"),
        ("CC(=O)OC(C)C", "(пропан-2-ил)ацетат"),
        ("C=CCC=O", "бут-3-еналь"),
        ("Clc1ccc(I)cc1", "1-иод-4-хлорбензол"),
        ("CC(C)(C)c1c[nH]c2ccccc12", "3-трет-бутил-1H-индол"),
        ("[Fe+3].[Cl-].[Cl-].[Cl-]", "хлорид железа(III)"),
        ("[Cu+2].[O-]S(=O)(=O)[O-].O.O.O.O.O", "сульфат меди(II) пентагидрат"),
        ("[Na+].OC(=O)[O-]", "гидрокарбонат натрия"),
        ("CC(C)OC(=O)CCC(=O)OC(C)C", "ди(пропан-2-ил)бутандиоат"),
        ("ClCC(=O)OCCOC(=O)CCl", "(этан-1,2-диил)бис(хлорацетат)"),
        ("Cc1ccc(cc1)S(=O)(=O)OCc1ccc(cc1)COS(=O)(=O)c1ccc(C)cc1", "[1,4-фениленбис(метилен)]бис(4-метилбензол-1-сульфонат)"),
        // An acid ester of phosphorus: the hydrogen it keeps is written with the alcohol.
        ("CCOP(O)(=O)c1ccc(Cl)cc1", "этилгидро(4-хлорфенил)фосфонат"),
        ("CCOP(O)(=O)c1ccccc1", "этилгидро-фенилфосфонат"),
        // Pairs of like rings, one of them hydrogenated.
        ("C1CC=C(CC1)c1ccccc1", "2,3,4,5-тетрагидро-1,1′-бифенил"),
        ("C1CCC(NC1)c1ccccn1", "1,2,3,4,5,6-гексагидро-2,2′-бипиридин"),
        ("C1CCC(=CC1)C1=CCCCC1", "[1,1′-би(циклогексан)]-1,1′-диен"),
        // Rings of several rings, the letters of fused ones, bridges, chalcogen chains.
        ("BrC12CC3CC(CC(C3)C1)C2", "1-бромадамантан"),
        ("O=C(O)C12C3C4C1C5C2C3C45", "кубан-1-карбоновая кислота"),
        ("O=C1c2ccccc2-c2cccc3cccc1c23", "7H-бензо[de]антрацен-7-он"),
        ("Cc1ccc2c(c1)-c1cccc3cccc-2c13", "8-метилфлуорантен"),
        ("C1=CC2OC1c1ccccc12", "1,4-дигидро-1,4-эпоксинафталин"),
        ("C1CC2CC1c1ccccc12", "1,2,3,4-тетрагидро-1,4-метанонафталин"),
        ("CSSSC", "диметилтрисульфан"),
        // Retained names and classes of 0.0.210.
        ("O=C(/C=C/c1ccccc1)c1ccc(F)cc1", "4′-фторхалкон"),
        ("N#CSC1CCCCC1", "циклогексилтиоцианат"),
        ("CC(C)OS(N)(=O)=O", "(пропан-2-ил)сульфамат"),
        ("CNS(=O)(=O)O", "N-метилсульфаминовая кислота"),
        ("NNC(=S)c1cccnc1", "пиридин-3-карботиогидразид"),
        ("NNS(=O)(=O)c1ccc(Cl)cc1", "4-хлорбензол-1-сульфоногидразид"),
        ("CC(C)(C)OOC(C)=O", "трет-бутилэтанпероксоат"),
        ("CCOC(=O)C(=O)OCC", "диэтилоксалат"),
        ("NC(=O)C(=O)O", "оксаминовая кислота"),
        ("CCCO[Si](OCCC)(OCCC)OCCC", "тетрапропилсиликат"),
        // (Classes without a settled Russian form: the name is made without them.)
        ("NNP(c1ccccc1)c1ccccc1", "(дифенилфосфанил)гидразин"),
        ("N#CSCCSC#N", "1,2-бис(тиоцианато)этан"),
        ("CCNCl", "N-хлорэтанамин"),
        ("CN(C)C#N", "диметилцианамид"),
        ("OP(=O)(c1ccccc1)c1ccccc1", "дифенилфосфиновая кислота"),
        ("OB(c1ccccc1)c1ccccc1", "дифенилбориновая кислота"),
        ("S=C(S)c1ccccc1", "бензолкарбодитиовая кислота"),
        // Its chloride has no settled form yet.
        ("ClP(c1ccccc1)c1ccccc1", "diphenylphosphinous chloride"),
        // Esters of nitric, nitrous, carbonic and phosphinic acids, and of one acid with two
        // alcohols.
        ("CCO[N+](=O)[O-]", "этилнитрат"),
        ("CCON=O", "этилнитрит"),
        ("CCOC(=O)OC", "метил-этил-карбонат"),
        ("CC(=O)NCCOC(=O)OC", "(2-ацетамидоэтил)-метил-карбонат"),
        ("O=C(Oc1ccccn1)Oc1ccccn1", "ди(пиридин-2-ил)карбонат"),
        ("CCOC(=O)CC(=O)OC", "метилэтилпропандиоат"),
        ("CC(=O)Oc1ccc(OC(C)=O)c(Cl)c1", "(2-хлор-1,4-фенилен)диацетат"),
        ("CCOP(C)(=O)c1ccccc1", "этилметил(фенил)фосфинат"),
        ("CP(C)(N)=O", "P,P-диметилфосфинамид"),
        // Salts of amides, phosphanides and phosphinic acids, an aryne, an azoxy compound.
        ("[Li+].CC(C)[N-]C(C)C", "N-(пропан-2-ил)пропан-2-аминид лития"),
        ("[Li+].c1ccccc1[P-]c1ccccc1", "дифенилфосфанид лития"),
        ("[Na+].O=P([O-])(c1ccccc1)c1ccccc1", "дифенилфосфинат натрия"),
        ("C1=CC=CC#C1", "1,2-дидегидробензол"),
        ("[O-]/[N+](c1ccccc1)=N\\c1ccccc1", "(Z)-дифенилдиазеноксид"),
        // The acid salt of an organic acid is now named substitutively in English, as P-77.3.2
        // has it, and the Russian name follows it ("гидрофталат натрия" is still read).
        ("[Na+].OC(=O)c1ccccc1C(=O)[O-]", "2-карбоксибензоат натрия"),
        // The alkoxides the book keeps as preferred names (P-72.2.2.2.2).
        ("[Na+].C[O-]", "метоксид натрия"),
        ("[K+].CC(C)(C)[O-]", "трет-бутоксид калия"),
        ("[Na+].CC(C)[O-]", "пропан-2-олат натрия"),
        ("[Na+].[O-]c1ccc(cc1)[N+](=O)[O-]", "4-нитрофенолат натрия"),
        ("[Na+].Oc1ccc([S-])cc1", "4-гидроксибензол-1-тиолат натрия"),
        ("[Na+].OCC[Se-]", "2-гидроксиэтан-1-селенолат натрия"),
        ("[Na+].CC[Te-]", "этантеллуролат натрия"),
        // Several like endings on one anion.
        ("[Na+].[Na+].[S-]c1ccccc1[S-]", "бензол-1,2-бис(тиолат) натрия"),
        ("[Na+].[Na+].[Na+].[S-]c1cc([S-])cc([S-])c1", "бензол-1,3,5-трис(тиолат) натрия"),
        ("[Ca+2].[S-]CC[S-]", "этан-1,2-бис(тиолат) кальция"),
        ("[Na+].[Na+].[O-]CCOCC[O-]", "2,2′-оксиди(этан-1-олат) натрия"),
        ("[Na+].[Na+].[O-]S(=O)(=O)c1ccc(cc1)Cc1ccc(cc1)S(=O)(=O)[O-]", "4,4′-метиленди(бензол-1-сульфонат) натрия"),
        ("[Na+].[Na+].[S-]c1ccccc1[S-].O.O", "бензол-1,2-бис(тиолат) натрия дигидрат"),
        ("[Ca+2].COCC(=O)[O-].COCC(=O)[O-]", "метоксиацетат кальция"),
        ("[Na+].[Na+].[O-]S(=O)(=O)[O-].O.O.O.O.O.O.O.O.O.O", "сульфат натрия декагидрат"),
        ("[Na+].CC(=O)[O-].O.O.O", "ацетат натрия тригидрат"),
        // Several like endings on one cation, and several like cations.
        ("[Cl-].[Cl-].[NH3+]CC[NH3+]", "хлорид этан-1,2-бис(аминия)"),
        ("[NH3+]CC[NH3+].CC(=O)[O-].CC(=O)[O-]", "ацетат этан-1,2-бис(аминия)"),
        ("[NH3+]CC[NH3+].OS(=O)(=O)[O-].OS(=O)(=O)[O-]", "гидросульфат этан-1,2-бис(аминия)"),
        ("C[N+](C)(C)C.C[N+](C)(C)C.[O-]S(=O)(=O)[O-]", "сульфат N,N,N-триметилметанаминия"),
        ("[I-].C[n+]1ccccc1.O", "иодид 1-метилпиридин-1-ия моногидрат"),
        ("[Fe+2].[Cl-].[Cl-].O.O", "хлорид железа(II) дигидрат"),
        ("Nc1ccccn1.Cl.O.O", "гидрохлорид пиридин-2-амина дигидрат"),
        // The acid of an ester stands apart where its name begins with a number, a letter for
        // one, a bracket or a configuration.
        ("CSC(=NC#N)SC", "диметил N-цианокарбонимидодитиоат"),
        ("CCOC(=O)C=C1NC(=O)CS1", "этил (2Ξ)-2-(4-оксо-1,3-тиазолидин-2-илиден)ацетат"),
        ("COP(=O)(OC)c1ccc(Cl)cc1", "диметил (4-хлорфенил)фосфонат"),
        ("COP(=O)(OCCc1ccccc1)c1ccc(Cl)cc1", "метил-(2-фенилэтил) (4-хлорфенил)фосфонат"),
        ("COP(=O)(OCCc1ccccc1)C=C", "метил-(2-фенилэтил)-этенилфосфонат"),
        ("CC(=O)Oc1ccc2OCCCc2c1", "(3,4-дигидро-2H-1-бензопиран-6-ил)ацетат"),
        ("CCOC(=O)c1ccc(N)cc1.Cl", "гидрохлорид этил 4-аминобензоата"),
        ("COC(=O)COC(=O)OCC", "метил [(этоксикарбонил)окси]ацетат"),
        ("CC(C)(C)COC(=O)OCc1ccc(C)cc1", "(2,2-диметилпропил)-[(4-метилфенил)метил]-карбонат"),
        ("[N-]=[N+]=O", "оксид азота(I)"),
        // "дек" is "дец" before "ил", "ен" and "ин".
        ("CCCCCCCCCCP(CCCCCCCCCC)CCCCCCCCCC", "три(децил)фосфан"),
        ("CCCCCCCCCCCCOS(=O)(=O)[O-].[Na+]", "додецилсульфат натрия"),
        ("C=CCCCCCCCC", "дец-1-ен"),
        ("C#CCCCCCCCCCC", "додец-1-ин"),
        ("C=CCCCCCCCCC(O)=O", "ундец-10-еновая кислота"),
        ("CCCCCCCCCC", "декан"),
        ("C=CC=CCCCCCC", "(3Ξ)-дека-1,3-диен"),
        ("CCCCCCCCCC(O)=O", "декановая кислота"),
        // Fusion prefixes, chromanes, class words on any groups, organic-cation salts.
        ("CC1=CC(=O)c2ncccc2O1", "2-метил-4H-пирано[3,2-b]пиридин-4-он"),
        ("FC1=CC2=C(C=C1)OCC=1C2=NOC1", "8-фтор-4H-[1]бензопирано[4,3-c][1,2]оксазол"),
        ("C1Oc2cc3ccccc3cc2O1", "2H-нафто[2,3-d][1,3]диоксол"),
        ("S1CCC(C2=CC=CC=C12)=C(C1=CC=C(C=C1)O)C1=CC=C(C=C1)O", "4-[(4-гидроксифенил)(2,3-дигидро-4H-1-бензотиопиран-4-илиден)метил]фенол"),
        ("O=P(c1ccccc1)(c1ccccc1)c1ccc(F)cc1", "дифенил(4-фторфенил)-λ⁵-фосфанон"),
        ("CCCC[N+](CCCC)(CC)CC.OS(=O)(=O)[O-]", "гидросульфат N-бутил-N,N-диэтилбутан-1-аминия"),
        // Adducts: the class word, then the compound in the genitive.
        ("Nc1ccccn1.Cl", "гидрохлорид пиридин-2-амина"),
        ("NCCCC(=O)O.Cl", "гидрохлорид 4-аминобутановой кислоты"),
        ("Nc1ccccn1.Cl.Cl", "дигидрохлорид пиридин-2-амина"),
        // Esters of phosphorus and sulfur acids.
        ("CCOP(=O)(OCC)Oc1ccc(C(C)=O)cc1", "(4-ацетилфенил)-диэтилфосфат"),
        ("[K+].[O-]P(=O)(OC(c1ccccc1)c1ccccc1)OC(c1ccccc1)c1ccccc1", "бис(дифенилметил)фосфат калия"),
        ("CCCOS(=O)(=O)[O-].[Na+]", "пропилсульфат натрия"),
        ("[NH3][Cu+2]([NH3])([NH3])[NH3]", "тетраамминмедь(II)"),
    ] {
        let d = crate::formats::parse_smiles(smiles).unwrap();
        assert_eq!(super::names(g, || crate::names::structure_names(&d)).0.as_deref(), Some(name), "{smiles}");
    }
    let formula = |t: &str| super::one(g, || crate::inorganic::formula_name(t));
    assert_eq!(formula("H2SO4").as_deref(), Some("серная кислота"));
    assert_eq!(formula("C4H10").as_deref(), Some("бутан или 2-метилпропан"));
    assert_eq!(formula("C8H18").as_deref(), Some("октан или один из его изомеров (алканов с формулой C8H18: 18)"));
    // A name with a part that isn't known stays English, in the English order.
    assert_eq!(whole("3-ethyl-4-unknownylhexane"), None);
    // The order goes back to English after a Russian name.
    let d = crate::formats::parse_smiles("CCC(CC)C(C)CC").unwrap();
    assert_eq!(crate::names::structure_names(&d).0.as_deref(), Some("3-ethyl-4-methylhexane"));
}

/// Older spellings read as well, never written: "эйкозан" (икозан), "генэйкозан", "докозан"
/// (дикозан), "фосфоний" for "фосфаний", "иодоний" for "иоданий".
const OLD_SPELLINGS: &[(&str, &str)] = &[
    ("icos", "эйкоз"), ("icosa", "эйкоза"), ("henicos", "генэйкоз"), ("henicosa", "генэйкоза"),
    ("docos", "докоз"), ("docosa", "докоза"),
    // ("децил" is what is written; the parts of the table have "дек".)
    ("dec", "дец"), ("undec", "ундец"), ("dodec", "додец"), ("tridec", "тридец"), ("tetradec", "тетрадец"), ("pentadec", "пентадец"), ("hexadec", "гексадец"),
    ("heptadec", "гептадец"), ("octadec", "октадец"), ("nonadec", "нонадец"),
    ("phosphanium", "фосфоний"), ("iodanium", "иодоний"), ("iodanium", "иодониум"),
];

/// Whether a name could be an ester's and an anion's: one of its words ends as the anions do
/// ("фенилацетат", "диметилсульфит", "ацетата натрия гидрат").
pub fn ester_or_anion(name: &str) -> bool {
    name.split(' ').any(|w| ["ат", "ит", "ата", "ита"].iter().any(|e| unclosed(w).ends_with(e)))
}

/// Usual words of acids, of their anions and of groups, for names as people type them:
/// "изопропилацетат", "диметилфталат", "метиловый эфир метакриловой кислоты". They are read,
/// never written.
const USUAL: &[(&str, &str)] = &[
    ("isoprop", "изопроп"), ("isobut", "изобут"), ("isopent", "изопент"), ("neopent", "неопент"), ("isoamyl", "изоамил"), ("amyl", "амил"), ("vinyl", "винил"), ("propargyl", "пропаргил"),
    ("tolyl", "толил"), ("phenethyl", "фенэтил"), ("cinnamyl", "циннамил"), ("furfuryl", "фурфурил"), ("geranyl", "геранил"), ("trityl", "тритил"), ("benzhydryl", "бензгидрил"),
    ("lauryl", "лаурил"), ("cetyl", "цетил"), ("stearyl", "стеарил"), ("glycidyl", "глицидил"), ("ethylene glycol ", "этиленгликоль"),
    ("carbonate", "карбонат"), ("phosphate", "фосфат"), ("borate", "борат"), ("nitrate", "нитрат"), ("nitrite", "нитрит"), ("sulfite", "сульфит"), ("phosphinate", "фосфинат"),
    ("orthoformate", "ортоформиат"), ("orthoacetate", "ортоацетат"), ("orthosilicate", "ортосиликат"),
    ("glycinate", "глицинат"), ("alaninate", "аланинат"), ("valinate", "валинат"), ("leucinate", "лейцинат"), ("phenylalaninate", "фенилаланинат"), ("prolinate", "пролинат"),
    ("tyrosinate", "тирозинат"), ("serinate", "серинат"), ("glutamate", "глутамат"), ("aspartate", "аспартат"),
    ("hydroxylamine", "гидроксиламин"), ("semicarbazide", "семикарбазид"), ("cresol", "крезол"), ("toluidine", "толуидин"), ("anisidine", "анизидин"), ("phenylenediamine", "фенилендиамин"),
    ("naphthol", "нафтол"), ("naphthylamine", "нафтиламин"), ("resorcinol", "резорцин"), ("hydroquinone", "гидрохинон"), ("catechol", "пирокатехин"), ("pyrogallol", "пирогаллол"), ("phloroglucinol", "флороглюцин"),
    ("picoline", "пиколин"), ("lutidine", "лутидин"), ("collidine", "коллидин"), ("xylene", "ксилол"), ("cumene", "кумол"), ("mesitylene", "мезитилен"), ("stilbene", "стильбен"), ("azobenzene", "азобензол"),
    ("acetanilide", "ацетанилид"), ("benzanilide", "бензанилид"), ("phthalimide", "фталимид"), ("maleimide", "малеимид"), ("succinimide", "сукцинимид"), ("anthraquinone", "антрахинон"),
    ("toluic", "толуиловая"), ("naphthoic", "нафтойная"), ("picolinic", "пиколиновая"), ("sulfanilic", "сульфаниловая"),
    ("thionyl", "тионил"), ("sulfuryl", "сульфурил"), ("oxalyl", "оксалил"), ("tosyl", "тозил"), ("mesyl", "мезил"), ("propionyl", "пропионил"), ("butyryl", "бутирил"), ("isobutyryl", "изобутирил"), ("pivaloyl", "пивалоил"),
    ("acryloyl", "акрилоил"), ("methacryloyl", "метакрилоил"), ("cinnamoyl", "циннамоил"), ("nicotinoyl", "никотиноил"), ("phthaloyl", "фталоил"), ("succinyl", "сукцинил"), ("malonyl", "малонил"),
    ("hexol", "гексаол"), ("sulfido", "сульфидо"), ("carboxylato", "карбоксилато"),
    ("quinuclidin(e)", "хинуклидин"), ("norbornan(e)", "норборнан"), ("norbornen(e)", "норборнен"), ("norbornadien(e)", "норборнадиен"), ("borneol", "борнеол"), ("isoborneol", "изоборнеол"),
    // Acids, their anions, parents and groups under usual names, with other groups on them:
    // "4-нитрокоричная кислота", "4-метилкумарин", "2-меркаптопиридин", "дифенилкарбинол".
    ("salicylic", "салициловая"), ("cinnamic", "коричная"), ("phthalic", "фталевая"), ("terephthalic", "терефталевая"), ("nicotinic", "никотиновая"), ("propionic", "пропионовая"), ("butyric", "масляная"),
    ("valeric", "валериановая"), ("caproic", "капроновая"), ("heptanoic", "энантовая"), ("nonanoic", "пеларгоновая"), ("docosanoic", "бегеновая"), ("glyoxylic", "глиоксиловая"), ("glycolic", "гликолевая"),
    ("lactic", "молочная"), ("pyruvic", "пировиноградная"), ("tartaric", "винная"), ("malic", "яблочная"), ("citric", "лимонная"), ("succinic", "янтарная"), ("malonic", "малоновая"),
    ("glutaric", "глутаровая"), ("adipic", "адипиновая"), ("pimelic", "пимелиновая"), ("suberic", "пробковая"), ("azelaic", "азелаиновая"), ("oxalic", "щавелевая"), ("maleic", "малеиновая"),
    ("fumaric", "фумаровая"), ("acrylic", "акриловая"), ("stearic", "стеариновая"), ("palmitic", "пальмитиновая"), ("oleic", "олеиновая"), ("trimellitic", "тримеллитовая"),
    ("pyromellitic", "пиромеллитовая"), ("trimesic", "тримезиновая"), ("gallic", "галловая"), ("protocatechuic", "протокатеховая"), ("vanillic", "ванилиновая"), ("syringic", "сиреневая"),
    ("caffeic", "кофейная"), ("ferulic", "феруловая"), ("coumaric", "кумаровая"), ("sinapic", "синаповая"), ("veratric", "вератровая"), ("piperonylic", "пиперониловая"), ("thioglycolic", "тиогликолевая"),
    ("thiosalicylic", "тиосалициловая"), ("barbituric", "барбитуровая"), ("thiobarbituric", "тиобарбитуровая"), ("cyanuric", "циануровая"), ("hippuric", "гиппуровая"), ("propiolic", "пропиоловая"),
    ("thiobenzoic", "тиобензойная"), ("benzilic", "бензиловая"), ("peracetic", "надуксусная"), ("peracetic", "перуксусная"), ("perbenzoic", "надбензойная"), ("perbenzoic", "пербензойная"),
    ("performic", "надмуравьиная"), ("boronic", "борная"),
    ("cyanoacetate", "цианацетат"), ("glyoxylate", "глиоксилат"), ("thioglycolate", "тиогликолат"), ("propiolate", "пропиолат"), ("hippurate", "гиппурат"), ("pimelate", "пимелат"), ("malate", "малат"),
    ("ferulate", "ферулат"), ("phosphorazidate", "фосфоразидат"),
    ("styrene", "стирол"), ("acetophenone", "ацетофенон"), ("propiophenone", "пропиофенон"), ("butyrophenone", "бутирофенон"), ("benzophenone", "бензофенон"), ("anisole", "анизол"),
    ("phenetole", "фенетол"), ("thioanisole", "тиоанизол"), ("veratrole", "вератрол"), ("thiocresol", "тиокрезол"), ("hydantoin", "гидантоин"), ("coumarin", "кумарин"), ("isatin", "изатин"),
    ("adenine", "аденин"), ("guanine", "гуанин"), ("uracil", "урацил"), ("thymine", "тимин"), ("cytosine", "цитозин"), ("xanthine", "ксантин"), ("hypoxanthine", "гипоксантин"), ("flavone", "флавон"),
    ("isoflavone", "изофлавон"), ("chromone", "хромон"), ("phthalide", "фталид"), ("dibenzo-p-dioxin", "дибензо-п-диоксин"), ("dibenzo-1,4-dioxin", "дибензо-1,4-диоксин"), ("xanthone", "ксантон"), ("thioxanthone", "тиоксантон"), ("chromen(e)", "хромен"), ("isochromen(e)", "изохромен"), ("thiochromen(e)", "тиохромен"),
    ("indan(e)", "индан"), ("hydrindan(e)", "гидриндан"), ("tetralone", "тетралон"), ("tropan(e)", "тропан"), ("benzoquinone", "бензохинон"), ("naphthoquinone", "нафтохинон"), ("pyridone", "пиридон"),
    ("pyrrolidone", "пирролидон"), ("piperidone", "пиперидон"), ("rhodanine", "роданин"), ("antipyrine", "антипирин"), ("isoxazol(e)", "изоксазол"), ("isothiazol(e)", "изотиазол"),
    ("isobenzofuran", "изобензофуран"), ("benzisoxazol(e)", "бензизоксазол"), ("benzisothiazol(e)", "бензизотиазол"), ("bipyridyl", "бипиридил"), ("bipyridyl", "дипиридил"),
    ("nicotinonitrile", "никотинонитрил"), ("isonicotinonitrile", "изоникотинонитрил"), ("nicotinamide", "никотинамид"), ("isonicotinamide", "изоникотинамид"), ("salicylamide", "салициламид"),
    ("acrylamide", "акриламид"), ("N,N′-methylenebis(acrylamide)", "метилендиакриламид"), ("methacrylamide", "метакриламид"), ("acrylonitrile", "акрилонитрил"), ("methacrylonitrile", "метакрилонитрил"), ("carbodiimide", "карбодиимид"),
    ("ethanolamine", "этаноламин"), ("butyrolactone", "бутиролактон"), ("valerolactone", "валеролактон"), ("caprolactone", "капролактон"), ("caprolactam", "капролактам"), ("propiolactone", "пропиолактон"),
    ("crown", "краун"), ("methanol", "карбинол"), ("carbaldehyde", "карбоксальдегид"), ("buta", "бута"), ("propa", "пропа"), ("tyramine", "тирамин"), ("tryptamine", "триптамин"),
    ("naphthyl", "нафтил"), ("pyridyl", "пиридил"), ("furyl", "фурил"), ("thienyl", "тиенил"), ("quinolyl", "хинолил"), ("isoquinolyl", "изохинолил"), ("piperidyl", "пиперидил"), ("anthryl", "антрил"),
    ("phenanthryl", "фенантрил"), ("adamantyl", "адамантил"), ("morpholino", "морфолино"), ("piperidino", "пиперидино"), ("pyrrolidino", "пирролидино"), ("piperazino", "пиперазино"), ("thio", "тио"),
    ("acetoxy", "ацетокси"), ("ureido", "уреидо"), ("thioureido", "тиоуреидо"), ("guanidino", "гуанидино"), ("hydrazinyl", "гидразино"), ("ethoxycarbonyl", "карбэтокси"), ("ethoxycarbonyl", "карбоэтокси"),
    ("methoxycarbonyl", "карбометокси"), ("phthalimido", "фталимидо"), ("succinimido", "сукцинимидо"), ("maleimido", "малеимидо"), ("mercapto", "меркапто"), ("oxo", "кето"), ("benzylidene", "бензаль"),
    ("phenacyl", "фенацил"), ("crotyl", "кротил"), ("prenyl", "пренил"), ("mesityl", "мезитил"), ("xylyl", "ксилил"), ("cumyl", "кумил"), ("piperonyl", "пиперонил"), ("menthyl", "ментил"),
    ("bornyl", "борнил"), ("farnesyl", "фарнезил"), ("dansyl", "дансил"), ("vinylidene", "винилиден"), ("adipoyl", "адипоил"), ("terephthaloyl", "терефталоил"), ("isophthaloyl", "изофталоил"),
    ("glutaryl", "глутарил"), ("isonicotinoyl", "изоникотиноил"), ("toluoyl", "толуоил"), ("naphthoyl", "нафтоил"), ("furoyl", "фуроил"), ("anisoyl", "анизоил"), ("salicyloyl", "салицилоил"),
    // More acids and what is left of them, and usual parents: "олеиновая", "олеоил", "ацетон".
    ("arachidic", "арахиновая"), ("margaric", "маргариновая"), ("cerotic", "церотиновая"), ("palmitoleic", "пальмитолеиновая"), ("myristoleic", "миристолеиновая"),
    ("petroselinic", "петрозелиновая"), ("elaidic", "элаидиновая"), ("vaccenic", "вакценовая"), ("gondoic", "гондоиновая"), ("erucic", "эруковая"),
    ("lignoceric", "лигноцериновая"), ("nervonic", "нервоновая"), ("linolenic", "линоленовая"), ("linolelaidic", "линолэлаидиновая"), ("brassidic", "брассидиновая"),
    ("ricinoleic", "рицинолевая"), ("tiglic", "тиглиновая"), ("angelic", "ангеликовая"), ("senecioic", "сенециоевая"), ("geranic", "гераниевая"),
    ("isocrotonic", "изокротоновая"), ("glyceric", "глицериновая"), ("glyoxylic", "глиоксалевая"), ("tropic", "троповая"), ("citraconic", "цитраконовая"),
    ("tartronic", "тартроновая"), ("oxaloacetic", "щавелевоуксусная"), ("oxalosuccinic", "щавелевоянтарная"), ("mesaconic", "мезаконовая"), ("suberic", "субериновая"), ("isovanillic", "изованилиновая"),
    ("brassylic", "брассиловая"), ("resorcylic", "резорциловая"), ("gentisic", "гентизиновая"), ("orsellinic", "орселлиновая"), ("undecylenic", "ундециленовая"),
    ("anisic", "анисовая"), ("isoferulic", "изоферуловая"), ("hemimellitic", "гемимеллитовая"), ("pyromellitic", "пиромеллитовая"), ("mellitic", "меллитовая"),
    ("homophthalic", "гомофталевая"), ("pipecolic", "пипеколиновая"), ("cinchomeronic", "цинхомероновая"), ("nipecotic", "нипекотиновая"),
    ("isonipecotic", "изонипекотиновая"), ("orotic", "оротовая"), ("quinolinic", "хинолиновая"), ("isovaleric", "изовалерияновая"), ("valeric", "валерияновая"),
    ("gluconic", "глюконовая"), ("glucuronic", "глюкуроновая"), ("maleamic", "малеаминовая"), ("succinamic", "сукцинаминовая"), ("phthalamic", "фталаминовая"),
    ("oxamic", "оксаминовая"), ("malonamic", "малонаминовая"), ("salicylhydroxamic", "салицилгидроксамовая"), ("chloranilic", "хлораниловая"), ("squaric", "квадратная"),
    ("parabanic", "парабановая"), ("isocyanuric", "изоциануровая"), ("trichloroisocyanuric", "трихлоризоциануровая"), ("muconic", "муконовая"),
    ("peroxoic", "пероксовая"), ("carboperoxoic", "карбопероксовая"),
    ("lauroyl", "лауроил"), ("myristoyl", "миристоил"), ("palmitoyl", "пальмитоил"), ("stearoyl", "стеароил"), ("oleoyl", "олеоил"), ("linoleoyl", "линолеоил"),
    ("behenoyl", "бегеноил"), ("crotonoyl", "кротоноил"), ("crotonyl", "кротонил"), ("sorboyl", "сорбоил"), ("galloyl", "галлоил"), ("feruloyl", "ферулоил"),
    ("caffeoyl", "кофеоил"), ("vanilloyl", "ванилоил"), ("veratroyl", "вератроил"), ("trimesoyl", "тримезоил"), ("sebacoyl", "себацоил"), ("pimeloyl", "пимелоил"),
    ("suberoyl", "субероил"), ("azelaoyl", "азелаоил"), ("itaconyl", "итаконил"), ("pyruvoyl", "пирувоил"), ("fumaroyl", "фумароил"), ("valeryl", "валерил"),
    ("caproyl", "капроил"), ("capryloyl", "каприлоил"), ("picolinoyl", "пиколиноил"), ("triflyl", "трифлил"),
    ("acetone", "ацетон"), ("vanillin", "ванилин"), ("furfural", "фурфурол"), ("anthraldehyde", "антральдегид"), ("biguanide", "бигуанид"),
    ("butyrolactam", "бутиролактам"), ("valerolactam", "валеролактам"), ("propiolactam", "пропиолактам"), ("octalactone", "окталактон"), ("nonalactone", "ноналактон"),
    ("decalactone", "декалактон"), ("undecalactone", "ундекалактон"), ("glyoxime", "глиоксим"), ("tropinone", "тропинон"), ("sulfolene", "сульфолен"),
    ("dicyclohexano", "дициклогексано"), ("sulfamide", "сульфамид"), ("phenalen(e)", "фенален"), ("azodicarboxylate", "азодикарбоксилат"),
    ("carbonochloridate", "хлоркарбонат"),
    // What their salts and esters are called.
    ("linolenate", "линоленат"), ("elaidate", "элаидат"), ("erucate", "эрукат"), ("enanthate", "энантат"), ("pelargonate", "пеларгонат"), ("behenate", "бегенат"),
    ("arachidate", "арахинат"), ("ricinoleate", "рицинолеат"), ("undecylenate", "ундециленат"), ("tiglate", "тиглат"), ("angelate", "ангелат"), ("geranate", "геранат"),
    ("glycerate", "глицерат"), ("mandelate", "миндалат"), ("benzilate", "бензилат"), ("tropate", "тропат"), ("citraconate", "цитраконат"), ("mesaconate", "мезаконат"),
    ("oxaloacetate", "оксалоацетат"), ("oxalosuccinate", "оксалосукцинат"), ("pimelate", "пимелинат"), ("suberate", "суберат"), ("suberate", "суберинат"), ("azelate", "азелат"), ("azelate", "азелаинат"),
    ("sebacate", "себацат"), ("maleate", "малеинат"), ("valerate", "валерианат"), ("isovalerate", "изовалерианат"), ("pivalate", "пивалоат"), ("vanillate", "ванилат"),
    ("syringate", "сирингат"), ("veratrate", "вератрат"), ("anisate", "анисат"), ("4-methoxybenzoate", "анисат"), ("4-methoxybenzoic", "анисовая"), ("4-methoxybenzoyl", "анизоил"), ("anisoyl", "анисоил"), ("4-methoxybenzoyl", "анисоил"), ("orthoformic", "ортомуравьиная"), ("orthoacetic", "ортоуксусная"), ("orthosilicic", "ортокремниевая"),
    ("caffeate", "кофеат"), ("sinapate", "синапат"), ("picolinate", "пиколинат"), ("orotate", "оротат"), ("pipecolate", "пипеколинат"), ("nipecotate", "нипекотат"),
    ("isonipecotate", "изонипекотат"), ("trimellitate", "тримеллитат"), ("trimesate", "тримезат"), ("pyromellitate", "пиромеллитат"), ("homophthalate", "гомофталат"),
    ("sulfanilate", "сульфанилат"), ("lysinate", "лизинат"), ("aspartate", "аспарагинат"), ("tryptophanate", "триптофанат"), ("besylate", "безилат"),
    ("naphthoate", "нафтоат"), ("furoate", "фуроат"), ("dipicolinate", "дипиколинат"), ("quinolinate", "хинолинат"), ("gluconate", "глюконат"),
    ("glucuronate", "глюкуронат"), ("p-toluenesulfonate", "паратолуолсульфонат"), ("p-toluenesulfonic", "паратолуолсульфоновая"),
    // Esters of phosphorus, sulfur, boron and thiocarbonic acids: "диэтилфосфорохлоридат".
    ("phosphonite", "фосфонит"), ("phosphinite", "фосфинит"), ("phosphoramidite", "фосфорамидит"), ("phosphorochloridite", "фосфорохлоридит"), ("phosphorodichloridite", "фосфородихлоридит"),
    ("phosphoramidate", "фосфорамидат"), ("phosphoramidate", "амидофосфат"), ("phosphonamidate", "фосфонамидат"), ("phosphorochloridate", "фосфорохлоридат"), ("phosphorodichloridate", "фосфородихлоридат"),
    ("phosphorodiamidite", "фосфородиамидит"), ("phosphonamidite", "фосфонамидит"), ("phosphoroselenoate", "фосфороселеноат"), ("phosphorothioselenoate", "фосфоротиоселеноат"),
    ("phosphorofluoridodithioate", "фосфорофторидодитиоат"), ("bromate", "бромат"), ("perchlorate", "перхлорат"), ("sulfinato", "сульфинато"),
    ("phosphorofluoridate", "фосфорофторидат"), ("phosphonochloridate", "фосфонохлоридат"), ("phosphonofluoridate", "фосфонофторидат"), ("phosphorothioate", "фосфоротиоат"), ("phosphorodithioate", "фосфородитиоат"),
    ("phosphoramide", "фосфорамид"), ("thiophosphoramide", "тиофосфорамид"), ("phosphinothioamide", "фосфинотиоамид"), ("benzaldimine", "бензальдимин"), ("salicylaldimine", "салицилальдимин"),
    ("phosphonothioate", "фосфонотиоат"), ("phosphinothioate", "фосфинотиоат"), ("sulfuramidate", "сульфурамидат"), ("sulfurofluoridate", "сульфурофторидат"), ("sulfurochloridate", "сульфурохлоридат"),
    ("sulfonothioate", "сульфонотиоат"), ("borinate", "боринат"), ("boronate", "боронат"), ("carbonothioate", "карбонотиоат"), ("carbonodithioate", "карбонодитиоат"), ("carbonotrithioate", "карбонотритиоат"),
    ("propionate", "пропионат"), ("butyrate", "бутират"), ("isobutyrate", "изобутират"), ("valerate", "валерат"), ("isovalerate", "изовалерат"), ("pivalate", "пивалат"),
    ("caproate", "капронат"), ("caprylate", "каприлат"), ("caprate", "капринат"), ("laurate", "лаурат"), ("laurate", "лауринат"), ("myristate", "миристат"), ("palmitate", "пальмитат"),
    ("stearate", "стеарат"), ("oleate", "олеат"), ("linoleate", "линолеат"), ("sorbate", "сорбат"), ("crotonate", "кротонат"), ("acrylate", "акрилат"), ("methacrylate", "метакрилат"),
    ("oxalate", "оксалат"), ("malonate", "малонат"), ("succinate", "сукцинат"), ("glutarate", "глутарат"), ("adipate", "адипат"), ("adipate", "адипинат"), ("sebacate", "себацинат"),
    ("maleate", "малеат"), ("fumarate", "фумарат"), ("itaconate", "итаконат"), ("lactate", "лактат"), ("glycolate", "гликолат"), ("mandelate", "манделат"), ("tartrate", "тартрат"), ("citrate", "цитрат"),
    ("pyruvate", "пируват"), ("levulinate", "левулинат"), ("acetoacetate", "ацетоацетат"), ("salicylate", "салицилат"), ("acetylsalicylate", "ацетилсалицилат"), ("gallate", "галлат"),
    ("anthranilate", "антранилат"), ("cinnamate", "циннамат"), ("nicotinate", "никотинат"), ("isonicotinate", "изоникотинат"), ("phthalate", "фталат"), ("isophthalate", "изофталат"),
    ("terephthalate", "терефталат"), ("tosylate", "тозилат"), ("mesylate", "мезилат"), ("triflate", "трифлат"), ("ethanethioate", "тиоацетат"),
    ("chloroformic", "хлоругольная"), ("acetoacetic", "ацетоуксусная"), ("cyanoacetic", "циануксусная"), ("ethanethioic", "тиоуксусная"), ("methacrylic", "метакриловая"), ("crotonic", "кротоновая"), ("isobutyric", "изомасляная"),
    // Amino acids with groups on them and in peptides: "N-ацетил-L-цистеин", "глицил-L-аланин".
    ("glycine", "глицин"), ("alanine", "аланин"), ("valine", "валин"), ("leucine", "лейцин"), ("isoleucine", "изолейцин"), ("serine", "серин"),
    ("threonine", "треонин"), ("cysteine", "цистеин"), ("methionine", "метионин"), ("tyrosine", "тирозин"), ("tryptophan", "триптофан"), ("histidine", "гистидин"),
    ("proline", "пролин"), ("lysine", "лизин"), ("arginine", "аргинин"), ("asparagine", "аспарагин"), ("glutamine", "глутамин"), ("glutamic", "глутаминовая"),
    ("aspartic", "аспарагиновая"), ("ornithine", "орнитин"), ("citrulline", "цитруллин"), ("norvaline", "норвалин"), ("norleucine", "норлейцин"),
    ("homoserine", "гомосерин"), ("homocysteine", "гомоцистеин"), ("penicillamine", "пеницилламин"), ("sarcosine", "саркозин"), ("glycyl", "глицил"),
    ("alanyl", "аланил"), ("valyl", "валил"), ("leucyl", "лейцил"), ("isoleucyl", "изолейцил"), ("seryl", "серил"), ("threonyl", "треонил"),
    ("cysteinyl", "цистеинил"), ("methionyl", "метионил"), ("tyrosyl", "тирозил"), ("tryptophyl", "триптофил"), ("histidyl", "гистидил"), ("prolyl", "пролил"),
    ("lysyl", "лизил"), ("arginyl", "аргинил"), ("asparaginyl", "аспарагинил"), ("glutaminyl", "глутаминил"), ("aspartyl", "аспартил"), ("glutamyl", "глутамил"),
    ("glycinamide", "глицинамид"), ("alaninamide", "аланинамид"), ("valinamide", "валинамид"), ("leucinamide", "лейцинамид"), ("prolinamide", "пролинамид"),
    ("serinamide", "серинамид"), ("threoninamide", "треонинамид"), ("tyrosinamide", "тирозинамид"), ("tryptophanamide", "триптофанамид"),
    ("methioninamide", "метионинамид"),
    // Sugars, their glycosides and alcohols, and nucleosides: "метил-α-D-глюкопиранозид".
    ("glucose", "глюкоза"), ("mannose", "манноза"), ("galactose", "галактоза"), ("fructose", "фруктоза"), ("ribose", "рибоза"), ("arabinose", "арабиноза"),
    ("xylose", "ксилоза"), ("lyxose", "ликсоза"), ("allose", "аллоза"), ("altrose", "альтроза"), ("gulose", "гулоза"), ("idose", "идоза"), ("talose", "талоза"),
    ("rhamnose", "рамноза"), ("fucose", "фукоза"), ("erythrose", "эритроза"), ("threose", "треоза"), ("sorbose", "сорбоза"), ("tagatose", "тагатоза"),
    ("ribulose", "рибулоза"), ("xylulose", "ксилулоза"), ("maltose", "мальтоза"), ("lactose", "лактоза"), ("cellobiose", "целлобиоза"), ("trehalose", "трегалоза"),
    ("sucrose", "сахароза"), ("gluco", "глюко"), ("manno", "манно"), ("galacto", "галакто"), ("fructo", "фрукто"), ("ribo", "рибо"), ("arabino", "арабино"),
    ("xylo", "ксило"), ("lyxo", "ликсо"), ("rhamno", "рамно"), ("fuco", "фуко"), ("pyranose", "пираноза"), ("furanose", "фураноза"), ("pyranoside", "пиранозид"),
    ("furanoside", "фуранозид"), ("pyranosyl", "пиранозил"), ("furanosyl", "фуранозил"), ("glucosamine", "глюкозамин"), ("galactosamine", "галактозамин"),
    ("mannosamine", "маннозамин"), ("glucoside", "глюкозид"), ("galactoside", "галактозид"), ("mannoside", "маннозид"), ("deoxy", "дезокси"),
    ("dideoxy", "дидезокси"), ("anhydro", "ангидро"), ("mannitol", "маннит"), ("mannitol", "маннитол"), ("sorbitol", "сорбит"), ("sorbitol", "сорбитол"),
    ("xylitol", "ксилит"), ("xylitol", "ксилитол"), ("erythritol", "эритрит"), ("erythritol", "эритритол"), ("galactitol", "дульцит"), ("galactitol", "галактит"),
    ("ribitol", "рибит"), ("arabitol", "арабит"), ("adenosine", "аденозин"), ("guanosine", "гуанозин"), ("cytidine", "цитидин"), ("uridine", "уридин"),
    ("thymidine", "тимидин"), ("inosine", "инозин"), ("xanthosine", "ксантозин"),
    ("benzothiazol(e)", "бензтиазол"), ("benzotriazol(e)", "бензтриазол"), ("benzothiophen(e)", "бензтиофен"), ("benzofuran", "бензфуран"), ("malononitrile", "малононитрил"),
    ("chalcone", "халкон"), ("naphthaldehyde", "нафтальдегид"), ("benzhydrol", "бензгидрол"), ("theophylline", "теофиллин"), ("theobromine", "теобромин"),
    // Acids of plants and metabolism, dyes and reagents, and what is made of them.
    ("shikimic", "шикимовая"), ("shikimate", "шикимат"), ("quinic", "хинная"), ("quinate", "хинат"), ("chlorogenic", "хлорогеновая"), ("chlorogenate", "хлорогенат"),
    ("abietic", "абиетиновая"), ("abietate", "абиетат"), ("camphoric", "камфорная"), ("camphorate", "камфорат"), ("camphorsulfonic", "камфорсульфоновая"),
    ("camphorsulfonate", "камфорсульфонат"), ("camphorsulfonyl", "камфорсульфонил"), ("naphthoxy", "нафтокси"), ("naphthionic", "нафтионовая"),
    ("naphthionate", "нафтионат"), ("metanilic", "метаниловая"), ("metanilate", "метанилат"), ("kynurenic", "кинуреновая"), ("kynurenate", "кинуренат"),
    ("cacodylic", "какодиловая"), ("cacodylate", "какодилат"), ("jasmonic", "жасмоновая"), ("jasmonate", "жасмонат"), ("lipoic", "липоевая"), ("lipoate", "липоат"),
    ("thioctic", "тиоктовая"), ("abscisic", "абсцизовая"), ("abscisate", "абсцизат"), ("chelidonic", "хелидоновая"), ("chelidonate", "хелидонат"),
    ("meconic", "меконовая"), ("meconate", "меконат"), ("comenic", "коменовая"), ("comenate", "коменат"), ("mevalonic", "мевалоновая"), ("mevalonate", "мевалонат"),
    ("mucic", "слизевая"), ("mucate", "мукат"), ("saccharic", "сахарная"), ("saccharate", "сахарат"), ("glucaric", "глюкаровая"), ("galactaric", "галактаровая"),
    ("tetrolic", "тетроловая"), ("tetrolate", "тетролат"), ("isocitric", "изолимонная"), ("isocitrate", "изоцитрат"), ("aconitic", "аконитовая"),
    ("aconitate", "аконитат"), ("muconate", "муконат"), ("quinaldic", "хинальдиновая"), ("quinaldate", "хинальдинат"), ("glutaconic", "глутаконовая"),
    ("glutaconate", "глутаконат"), ("chrysanthemic", "хризантемовая"), ("chrysanthemate", "хризантемат"), ("nosylate", "нозилат"), ("brosylate", "брозилат"),
    ("camsylate", "камзилат"), ("isovaleryl", "изовалерил"), ("isobutyroyl", "изобутироил"), ("succinoyl", "сукциноил"), ("glutaroyl", "глутароил"), ("carbobenzoxy", "карбобензокси"),
    ("pantothenate", "пантотенат"), ("nitrosonium", "нитрозоний"), ("nitronium", "нитроний"),
    ("isovaleric", "изовалериановая"), ("pivalic", "пивалиновая"), ("caprylic", "каприловая"), ("capric", "каприновая"), ("lauric", "лауриновая"), ("myristic", "миристиновая"),
    ("sebacic", "себациновая"), ("itaconic", "итаконовая"), ("mandelic", "миндальная"), ("anthranilic", "антраниловая"), ("isonicotinic", "изоникотиновая"), ("isophthalic", "изофталевая"), ("levulinic", "левулиновая"),
];

/// The parts that names are cut into, with the English ones.
pub(super) fn parts() -> &'static super::back::Parts {
    static P: OnceLock<super::back::Parts> = OnceLock::new();
    P.get_or_init(|| {
        let mut parts: super::back::Parts = Vec::new();
        for (en, ru) in [CHAINS, ENDINGS, GROUPS, RINGS, HYDRIDES, OLD_SPELLINGS, USUAL, LIGANDS].concat() {
            let part = (ru.to_string(), en.to_string());
            if !parts.contains(&part) {
                parts.push(part);
            }
        }
        parts
    })
}

/// Readings of an ester of a dibasic acid with two unlike groups, written as one word:
/// "метилэтилкарбонат", "бутилбензилфталат".
fn two_esters(name: &str) -> Vec<String> {
    const DIBASIC: [&str; 17] = ["карбонат", "оксалат", "малонат", "сукцинат", "глутарат", "адипат", "адипинат", "себацинат", "малеат", "фумарат", "итаконат", "фталат", "тартрат", "диоат", "дикарбоксилат", "сульфит", "сульфат"];
    if !DIBASIC.iter().any(|a| name.ends_with(a)) {
        return Vec::new();
    }
    let acid = |a: &str| if a == "сульфат" { vec!["sulfate".to_string()] } else { super::back::pieces(a, parts()) };
    super::back::two_groups(name, "ил", parts()).into_iter().filter(|x| !x.1.is_empty()).flat_map(|(g, a)| acid(a).into_iter().take(4).map(move |a| format!("{g} {a}"))).collect()
}

/// Reads an ester in words, "этиловый эфир 3-метилбутановой кислоты", "диэтиловый эфир
/// щавелевой кислоты", also with the acid first, "уксусная кислота, этиловый эфир", in the
/// English form that names the two apart: "3-methylbutanoic acid ethyl ester". The other half
/// must be an acid: "диметиловый эфир этиленгликоля" is an ether.
fn worded_ester_readings(name: &str) -> Vec<String> {
    if let Some((_, en)) = [("малоновый эфир", "diethyl malonate"), ("циануксусный эфир", "ethyl cyanoacetate")].iter().find(|x| x.0 == name) {
        return vec![en.to_string()];
    }
    let halves = name.split_once("овый эфир ").map(|(g, a)| (g, nominatives(a))).or_else(|| {
        let head = name.strip_suffix("овый эфир")?;
        let (a, g) = head.split_once(" кислота, ").map(|(a, g)| (format!("{a} кислота"), g)).or_else(|| head.split_once(" кислоты ").and_then(|(a, g)| Some((nominatives(&format!("{a} кислоты")).pop()?, g))))?;
        Some((g, vec![a]))
    });
    let Some((group, acids)) = halves else {
        let Some(head) = name.strip_suffix("овый эфир") else { return Vec::new() };
        // "уксусноэтиловый эфир": the acid's adjective, then the group.
        if let Some((en, g)) = ENDINGS.iter().chain(USUAL).find_map(|(en, ru)| Some((en, head.strip_prefix(ru.strip_suffix("ая")?)?.strip_prefix('о')?.trim_start_matches('-')))) {
            return readings(g).iter().filter(|g| !g.contains(' ')).take(4).map(|g| format!("{en} acid {g} ester")).collect();
        }
        // An ether: "метилфениловый эфир", "дифениловый эфир".
        let mut out: Vec<String> = super::back::two_groups(head, "ил", parts()).into_iter().filter(|x| x.1.is_empty()).map(|x| format!("{} ether", x.0)).collect();
        out.extend(readings(head).iter().filter(|g| !g.contains(' ')).take(4).map(|g| format!("{g} ether")));
        return out;
    };
    const AMINO: [&str; 16] = ["glycine", "alanine", "valine", "leucine", "serine", "threonine", "tyrosine", "tryptophan", "proline", "methionine", "cysteine", "lysine", "arginine", "histidine", "asparagine", "glutamine"];
    let groups = readings(group);
    let mut out = Vec::new();
    for acid in acids.iter().flat_map(|a| readings(a)).filter(|a| a.ends_with(" acid") || AMINO.iter().any(|w| a.ends_with(w))) {
        for g in groups.iter().filter(|g| !g.contains(' ')).take(4) {
            // ("этиловый эфир угольной кислоты": both places, as of other acids.)
            if acid == "carbonic acid" && !g.starts_with("di") && !g.starts_with("bis(") {
                out.push(format!("di{g} carbonate"));
                continue;
            }
            // "этиловый эфир метилфосфоновой кислоты": what is left of the acid keeps its
            // hydrogen atoms.
            let two = g.starts_with("di") || g.starts_with("bis(");
            let left = match acid.as_str() {
                "sulfuric acid" if !two => Some("hydrogen sulfate".to_string()),
                "phosphoric acid" if two => Some("hydrogen phosphate".to_string()),
                "phosphoric acid" if !g.starts_with("tri") => Some("dihydrogen phosphate".to_string()),
                "orthoformic acid" | "orthoacetic acid" if g.starts_with("tri") => acid.strip_suffix("ic acid").map(|h| format!("{h}ate")),
                "orthosilicic acid" if g.starts_with("tetra") => Some("orthosilicate".to_string()),
                "phosphorous acid" if two => Some("phosphonate".to_string()),
                a if !two => a.strip_suffix("phosphonic acid").map(|h| format!("hydrogen {h}phosphonate")),
                _ => None,
            };
            out.extend(left.map(|l| format!("{g} {l}")));
            out.push(format!("{acid} {g} ester"));
        }
    }
    out
}

/// The name with Latin letters where Russian ones of the same shape were typed for a locant, an
/// element or a descriptor: "1Н-индол", "(Е)-бут-2-ен", "О-метил…", "4а,8а-дигидро…",
/// "бензо[а]пирен". No Russian letter stands beside such a letter.
pub fn latin_letters(name: &str) -> String {
    const SAME: [(char, char); 17] = [
        ('А', 'A'), ('В', 'B'), ('Е', 'E'), ('К', 'K'), ('М', 'M'), ('Н', 'H'), ('О', 'O'), ('Р', 'P'), ('С', 'C'), ('Т', 'T'), ('Х', 'X'),
        ('а', 'a'), ('е', 'e'), ('о', 'o'), ('с', 'c'), ('р', 'p'), ('х', 'x'),
    ];
    let ch: Vec<char> = name.chars().collect();
    let mut out = String::with_capacity(name.len());
    let mut k = 0;
    while k < ch.len() {
        let mut end = k;
        while end < ch.len() && ch[end].is_alphabetic() {
            end += 1;
        }
        let (word, before, after) = (&ch[k..end], k.checked_sub(1).map(|i| ch[i]), ch.get(end));
        let digit = before.is_some_and(|c| c.is_ascii_digit() || "′'".contains(c));
        // (A small letter only after a number or before "]": "о-" at the start is "ortho".)
        let meant = match word {
            [c] => c.is_uppercase() || digit || after == Some(&']'),
            [a, 'Н' | 'H'] => a.is_lowercase() && digit,
            _ => false,
        };
        for &c in word {
            out.push(SAME.iter().find(|s| meant && s.0 == c).map_or(c, |s| s.1));
        }
        if end == k {
            out.push(ch[k]);
            end += 1;
        }
        k = end;
    }
    out
}

/// "п-толил", "метил-п-толуолсульфонат", "(о-нитрофенил)ацетат", "пара-": the letters for two
/// places of a ring, as English writes them, and "н-" of an unbranched chain.
pub(super) fn ring_letters(name: &str) -> String {
    let mut out = String::with_capacity(name.len());
    let mut rest = name;
    while let Some(c) = rest.chars().next() {
        let free = out.chars().last().is_none_or(|p| "-([{ ,".contains(p));
        let word = [
            ("орто-", "o-"), ("мета-", "m-"), ("пара-", "p-"), ("о-", "o-"), ("м-", "m-"), ("п-", "p-"), ("н-", "n-"), ("н.-", "n-"), ("н.", "n-"),
            ("изо-", "изо"), ("третбут", "трет-бут"), ("вторбут", "втор-бут"),
        ].iter().find(|w| free && rest.starts_with(w.0));
        let (put, len) = word.map_or((c.to_string(), c.len_utf8()), |w| (w.1.to_string(), w.0.len()));
        out.push_str(&put);
        rest = &rest[len..];
    }
    out
}

/// Names of two kinds written as one word, with what parts them:
/// "этилгидро(4-хлорфенил)фосфонат" → "этилгидро (4-хлорфенил)фосфонат",
/// "бис(2-метилпропил)этан-1,2-диилбис(этенилфосфонат)" →
/// "бис(2-метилпропил)-(этан-1,2-диил)-бис(этенилфосфонат)".
fn parted(name: &str) -> Vec<String> {
    let mut out = Vec::new();
    if !unclosed(name).ends_with("ат") && !unclosed(name).ends_with("фосфит") {
        return out;
    }
    // The hydrogen an acid keeps, before a bracket. (Not that of a ring: "1,2-дигидро[1,3]…".)
    let of_phosphorus = ["фосфонат", "фосфинат", "фосфат", "фосфит"].iter().any(|e| unclosed(name).ends_with(e));
    for (k, _) in name.match_indices(['(', '[', '{']).filter(|_| of_phosphorus) {
        let kept = ["дигидро", "гидро"].iter().find_map(|h| name[..k].strip_suffix(h));
        if kept.is_some_and(|g| g.is_empty() || unclosed(g.trim_end_matches([' ', '-'])).ends_with("ил")) {
            out.push(format!("{} {}", &name[..k], &name[k..]));
        }
    }
    // The group between two like acids, after those at the ends.
    let acids = last_bracket(name).and_then(|open| ["бис", "трис"].iter().find_map(|m| name[..open].strip_suffix(m)));
    if let Some(head) = acids.filter(|h| many_like(h) && !h.contains(' ') && ["диил", "триил"].iter().any(|e| unclosed(h).ends_with(e))) {
        for k in super::back::group_ends(head, "ил").into_iter().take(3) {
            let between = head[k..].trim_start_matches('-');
            if between.starts_with(|c: char| c.is_lowercase() || "([{".contains(c)) {
                let between = if in_brackets(between).is_some() { between.to_string() } else { enclose(between) };
                out.push(format!("{}-{between}-{}", &head[..k], &name[head.len()..]));
            }
        }
    }
    out.retain(|x| x != name);
    out
}

/// English readings of a whole Russian name, for Name to Structure: the usual names first,
/// then the name cut into parts.
pub fn readings(name: &str) -> Vec<String> {
    let as_words: Vec<String> = parted(name).iter().flat_map(|x| readings_one(x)).collect();
    if !as_words.is_empty() {
        let more = readings_one(name).into_iter().filter(|x| !as_words.contains(x)).collect::<Vec<_>>();
        return as_words.iter().cloned().chain(more).collect();
    }
    // "иодоксибензол" is the older word for "иодилбензол", C₆H₅IO₂.
    if name.contains("иодокси") {
        let r = readings_one(&ring_letters(&name.replace("иодокси", "иодил")));
        if !r.is_empty() {
            return r;
        }
    }
    let mut r = readings_one(name);
    let lettered = ring_letters(name);
    if lettered != name {
        r.extend(readings_one(&lettered));
    }
    // "-олят" is the older way to write "-олат" ("фенолят", "селенолят"): read, never written.
    if name.contains("олят") {
        for x in readings_one(&name.replace("олят", "олат")) {
            if !r.contains(&x) {
                r.push(x);
            }
        }
    }
    r
}

fn readings_one(name: &str) -> Vec<String> {
    // "фенилацетат-анион", "ацетат-ион": the anion, where the name alone is an ester's too.
    if let Some(anion) = ["-анион", " анион", "-ион", " ион"].iter().find_map(|w| name.strip_suffix(w)).filter(|a| a.ends_with("ат")) {
        let mut r = readings_one(anion);
        r.retain(|x| !x.contains(' '));
        return r;
    }
    if name.contains(" эфир") || name.ends_with("эфир") {
        let r = worded_ester_readings(name);
        if !r.is_empty() {
            return r;
        }
    }
    // "Метил(фенил)фосфинат", "(4-метилфенил)(этил)фосфинат": two groups in one word, the second in
    // brackets, are both on the phosphorus atom of the ion.
    if name.strip_suffix("фосфинат").is_some_and(|h| h.ends_with([')', ']', '}'])) && !name.contains(' ') && super::back::group_ends(name, "ил").len() == 2 {
        if let Some(ion) = readings_plain(name).into_iter().find(|x| !x.contains(' ')) {
            return vec![ion];
        }
    }
    // The ester readings first, then the others: names that read before still do.
    let mut r = half_ester_readings(name);
    r.extend(apart_readings(name));
    for x in ester_readings(name).into_iter().chain(readings_plain(name)) {
        if !r.contains(&x) {
            r.push(x);
        }
    }
    // "…фосфинамид", "…диазеноксид", "…диазен-1-оксид": two words in English.
    for x in &mut r {
        for (one, two) in [("phosphinamide", "phosphinic amide"), ("diazenoxide", "diazene oxide"), ("diazen-1-oxide", "diazene 1-oxide"), ("diazen-2-oxide", "diazene 2-oxide")] {
            if let Some(h) = x.strip_suffix(one) {
                *x = format!("{h}{two}");
            }
        }
    }
    // "3-бромпиридин-1-оксид", "4,4′-бипиридин-1,1′-диоксид": the ring's name, then its oxide.
    for x in &mut r {
        let ring = ["-oxide", "-dioxide"].iter().find_map(|o| {
            let (ring, place) = x.strip_suffix(o)?.rsplit_once('-')?;
            (place.starts_with(|c: char| c.is_ascii_digit()) && place.chars().all(|c| c.is_ascii_digit() || matches!(c, ',' | '′'))).then(|| format!("{} {place}{o}", last_e(ring)))
        });
        if let Some(two) = ring {
            *x = two;
        }
    }
    // Each also with the English final "e" put right, which Russian doesn't show.
    for k in 0..r.len() {
        let inside = english_e(&r[k]);
        for x in [last_e(&inside), inside] {
            if !r.contains(&x) {
                r.push(x);
            }
        }
    }
    r.sort_by_key(|x| unlikely(x));
    // A name with no Russian in it is one the rules here left in English, which the app shows
    // as it stands ("acetic benzoic anhydride"): read it as the English name it is.
    if r.is_empty() && !name.chars().any(|c| ('\u{0400}'..='\u{04ff}').contains(&c)) {
        r.push(name.to_string());
    }
    r
}

/// How many parts of a reading are hardly meant, as "phosphynoyl" and "ethinyl" are: Russian
/// has one "ин" for the "in" of rings and the "yn" of chains.
fn unlikely(reading: &str) -> usize {
    const CHAIN: [&str; 10] = ["eth", "prop", "but", "pent", "hex", "hept", "oct", "non", "dec", "cos"];
    let chain = |head: &str| CHAIN.iter().any(|c| head.ends_with(c));
    let letter = |head: &str| head.ends_with(|c: char| c.is_ascii_alphabetic());
    let yn = reading.match_indices("yn").filter(|(k, _)| {
        let head = &reading[..*k];
        letter(head) && !chain(head) && !["di", "tri", "tetra", "ylid"].iter().any(|m| head.ends_with(m))
    });
    yn.count() + reading.match_indices("in").filter(|(k, _)| chain(&reading[..*k])).count()
}

/// The final "e" of a stem before a locant, as English writes it: kept before a consonant
/// ("1,3-dithiole-4-carboxylate", "quinoline-5,8-dione"), dropped before a vowel or "yn"
/// ("hepta-1,9-dien-4,6-diyn-3-yl", "propan-2-ol").
fn english_e(s: &str) -> String {
    let ch: Vec<char> = s.chars().collect();
    let mut out = String::new();
    let mut k = 0;
    while k < ch.len() {
        out.push(ch[k]);
        // At "-" after a letter, followed by locants and "-".
        if ch[k] == '-' && k > 0 && ch[k - 1].is_ascii_lowercase() {
            let mut j = k + 1;
            while j < ch.len() && (ch[j].is_ascii_digit() || matches!(ch[j], ',' | '′' | '\'') || (ch[j].is_ascii_lowercase() && j > k + 1 && ch[j - 1].is_ascii_digit() && ch.get(j + 1).is_some_and(|c| matches!(c, ',' | '-' | '′' | '(')))) {
                j += 1;
                // The added hydrogen: "pyrrole-1,3(2H,3aH)-dione".
                if j > k + 1 && ch.get(j) == Some(&'(') {
                    let close = ch[j..].iter().position(|c| *c == ')').map(|x| x + j);
                    if let Some(c) = close.filter(|&c| ch[j + 1..c].contains(&'H') && ch[j + 1..c].iter().all(|x| x.is_ascii_digit() || matches!(x, 'H' | ',' | '′') || x.is_ascii_lowercase())) {
                        j = c + 1;
                    }
                }
            }
            if j > k + 1 && ch.get(j) == Some(&'-') && ch[k + 1].is_ascii_digit() {
                let rest: String = ch[j + 1..].iter().take(8).collect();
                let rest_m = ["tetra", "tri", "di"].iter().find_map(|m| rest.strip_prefix(m)).unwrap_or(&rest);
                let first = rest.chars().next().unwrap_or('a');
                let vowel = "aeiouy".contains(first) || rest_m.starts_with("yn");
                // The stem just written, before this "-".
                let stem_end_e = out[..out.len() - 1].ends_with("ne") || out[..out.len() - 1].ends_with("le");
                let stem_can_e = ["an", "en", "in", "on", "ol", "yn"].iter().any(|e| out[..out.len() - 1].ends_with(e));
                // Not the "e" of a prefix: "6-methylidene-3-oxo".
                let prefix_e = ["idene", "ylene", "ylidene"].iter().any(|e| out[..out.len() - 1].ends_with(e));
                if vowel && stem_end_e && !prefix_e {
                    out.pop();
                    out.pop();
                    out.push('-');
                } else if !vowel && stem_can_e && !out[..out.len() - 1].ends_with("yn") {
                    out.pop();
                    out.push_str("e-");
                }
            }
        }
        k += 1;
    }
    // "phenylenoxy", "phenylenethane": the "e" of "…ylene" stays.
    for next in ["oxy", "amin", "amid", "imin", "azan", "ethan", "ethen", "ethyn", "oxid"] {
        out = out.replace(&format!("ylen{next}"), &format!("ylene{next}"));
    }
    out
}

/// A ring name at the very end keeps its "e": "…-1,3-thiazol" → "…-1,3-thiazole" (an "-ol"
/// suffix stands after a locant and is left alone).
fn last_e(s: &str) -> String {
    let mut out = s.to_string();
    let last = out.rsplit(|c: char| !c.is_ascii_alphabetic()).next().unwrap_or("");
    let suffix_ol = ["", "di", "tri", "tetr", "tetra"].iter().any(|m| last.strip_prefix(m) == Some("ol"));
    if last.len() > 3 && !suffix_ol && ["ol", "in", "an", "en"].iter().any(|e| last.ends_with(e)) && !last.ends_with("yn") {
        out.push('e');
    }
    out
}

/// As `readings`, without reading the name as a phosphorus or sulfur ester.
fn readings_plain(name: &str) -> Vec<String> {
    let mut extra: Vec<String> = Vec::new();
    if name.contains(' ') {
        extra.extend(adduct_readings(name));
        extra.extend(salt_readings(name));
    }
    let mut r = readings_core(name);
    r.splice(0..0, extra);
    r
}

fn readings_core(name: &str) -> Vec<String> {
    // "(…)(дифенил)фосфиноксид", "трис(пропан-2-ил)арсанселенид": the hydride's name, then
    // the class word.
    for (ru, en) in [("оксид", "oxide"), ("сульфид", "sulfide"), ("селенид", "selenide")] {
        let Some(head) = name.strip_suffix(ru) else { continue };
        if ["фосфин", "фосфан", "арсин", "арсан", "стибин", "стибан"].iter().any(|h| head.ends_with(h)) {
            let r: Vec<String> = readings(head).into_iter().map(|r| format!("{r} {en}")).collect();
            if !r.is_empty() {
                return r;
            }
        }
    }
    // Acid halides, glued: "пиридин-2-карбонилхлорид", "бутандиоилдихлорид".
    for (ru, en) in [("фторид", "fluoride"), ("хлорид", "chloride"), ("бромид", "bromide"), ("иодид", "iodide"), ("цианид", "cyanide"), ("азид", "azide")] {
        let Some(head) = name.strip_suffix(ru) else { continue };
        for (mr, me) in [("тетра", "tetra"), ("три", "tri"), ("ди", "di"), ("", "")] {
            let Some(group) = head.strip_suffix(mr).filter(|g| g.ends_with("ил")) else { continue };
            let r: Vec<String> = readings(group).into_iter().filter(|r| ["oyl", "carbonyl", "sulfonyl", "acetyl", "formyl"].iter().any(|e| r.ends_with(e))).map(|r| format!("{r} {me}{en}")).collect();
            if !r.is_empty() {
                return r;
            }
        }
    }
    if let Some(nitrile) = name.strip_suffix("оксид").filter(|h| h.ends_with("нитрил")) {
        return readings(nitrile).into_iter().map(|r| format!("{r} oxide")).collect();
    }
    // An anion of the table on its own: "гексафторофосфат".
    if let Some((en, _)) = ANIONS.iter().find(|x| x.1 == name) {
        return vec![en.to_string()];
    }
    let complexes = complex_readings(name, false);
    if !complexes.is_empty() {
        return complexes;
    }
    // "…амин-N-оксид": the amine, then its N-oxide.
    if let Some(base) = ["-n-оксид", " n-оксид", "-N-оксид", " N-оксид"].iter().find_map(|w| name.strip_suffix(w)) {
        return readings(base).into_iter().map(|r| format!("{r} N-oxide")).collect();
    }
    let parts = parts();
    // (Names come in small letters: "бисфенол а", "гамк".)
    static USED: OnceLock<std::collections::HashMap<String, Vec<&'static str>>> = OnceLock::new();
    let used = USED.get_or_init(|| {
        let mut m: std::collections::HashMap<String, Vec<&'static str>> = Default::default();
        super::ru_common::COMMON.iter().for_each(|x| m.entry(x.1.to_lowercase()).or_default().push(x.0));
        m
    });
    let mut out: Vec<String> = used.get(&name.to_lowercase()).into_iter().flatten().map(|x| x.to_string()).collect();
    // (The Russian letter looks like the Latin C.)
    if let Some(a) = [" s-кислота", " S-кислота", " c-кислота", " C-кислота", " с-кислота", " С-кислота"].iter().find_map(|e| name.strip_suffix(e)) {
        out.extend(super::back::pieces(a, parts).into_iter().map(|p| format!("{p} S-acid")));
        return out;
    }
    if let Some(a) = name.strip_suffix(" o-кислота").or_else(|| name.strip_suffix(" O-кислота")) {
        out.extend(super::back::pieces(a, parts).into_iter().map(|p| format!("{p} O-acid")));
        return out;
    }
    if let Some(a) = name.strip_suffix(" кислота") {
        out.extend(super::back::pieces(a, parts).into_iter().map(|p| format!("{p} acid")));
        return out;
    }
    // "метиленбис(фосфоновая кислота)": several like acids.
    if let Some((a, close)) = [")", "]", "}"].iter().find_map(|c| name.strip_suffix(&format!(" кислота{c}")).map(|a| (a, *c))) {
        out.extend(super::back::pieces(&format!("{a}{close}"), parts).into_iter().filter_map(|p| p.strip_suffix(close).map(|p| format!("{p} acid{close}"))));
        return out;
    }
    // "бензолсульфокислота": the older word for a sulfonic acid.
    if let Some(a) = name.strip_suffix("сульфокислота") {
        out.extend(super::back::pieces(&format!("{a}сульфоновая"), parts).into_iter().map(|p| format!("{p} acid")));
        return out;
    }
    out.extend(super::back::pieces(name, parts));
    if ["ат", "нитрит", "сульфит", "фосфонит", "фосфинит", "амидит", "хлоридит"].iter().any(|e| name.ends_with(e)) {
        out.extend(two_esters(name));
        out.extend(super::back::glued_ester(name, "ил", parts));
        // "1,4-фенилендиацетат", "этилендиацетат": two places of one group.
        if let Some((head, acid)) = name.split_once("иленди") {
            let head = format!("{head}илен");
            for g in super::back::pieces(&head, parts).iter().take(4) {
                out.extend(super::back::pieces(&format!("ди{acid}"), parts).into_iter().take(4).map(|a| format!("{g} {a}")));
            }
        }
    }
    out.extend(counted_acids_readings(name));
    out
}

#[cfg(test)]
mod back {
    use super::super::back;
    use super::*;

    /// English readings of a whole Russian name.
    fn english(name: &str) -> Vec<String> {
        readings(name)
    }

    /// Adducts in both orders, and salts of ammonium and azanium ions, read in Russian.
    #[test]
    fn russian_salts_and_adducts_are_read() {
        for (name, smiles) in [
            ("гидрохлорид пиридин-2-амина", "Nc1ccccn1.Cl"),
            ("пиридин-2-амин гидрохлорид", "Nc1ccccn1.Cl"),
            ("хлорид триэтилазания", "CC[NH+](CC)CC.[Cl-]"),
            ("хлорид анилиния", "[NH3+]c1ccccc1.[Cl-]"),
            ("хлорид тетраметиламмония", "C[N+](C)(C)C.[Cl-]"),
            ("хлорид натрия", "[Na+].[Cl-]"),
            // The anion of an alcohol, a phenol or a selenol, with the older "-олят" as well.
            ("пропан-2-олят натрия", "[Na+].CC(C)[O-]"),
            ("пропан-2-олат натрия", "[Na+].CC(C)[O-]"),
            ("метоксид натрия", "[Na+].C[O-]"),
            ("4-метилбензол-1-тиолат натрия", "[Na+].Cc1ccc([S-])cc1"),
            ("4-метилбензол-1-тиолят натрия", "[Na+].Cc1ccc([S-])cc1"),
            ("4-нитрофенолат натрия", "[Na+].[O-]c1ccc(cc1)[N+](=O)[O-]"),
            ("4-нитрофенолят натрия", "[Na+].[O-]c1ccc(cc1)[N+](=O)[O-]"),
            ("фенолят натрия", "[Na+].[O-]c1ccccc1"),
            ("2-гидроксиэтан-1-селенолат натрия", "[Na+].OCC[Se-]"),
            ("2-гидроксиэтан-1-селенолят натрия", "[Na+].OCC[Se-]"),
            ("бензолселенолат натрия", "[Na+].[Se-]c1ccccc1"),
            ("бензолтеллуролат натрия", "[Na+].[Te-]c1ccccc1"),
            ("бензолтеллуролят натрия", "[Na+].[Te-]c1ccccc1"),
            ("бензол-1,2-бис(тиолат) натрия", "[Na+].[Na+].[S-]c1ccccc1[S-]"),
            ("бензол-1,3,5-трис(тиолат) натрия", "[Na+].[Na+].[Na+].[S-]c1cc([S-])cc([S-])c1"),
            ("этан-1,2-бис(тиолат) кальция", "[Ca+2].[S-]CC[S-]"),
            ("2,2′-оксиди(этан-1-олат) натрия", "[Na+].[Na+].[O-]CCOCC[O-]"),
            ("4,4′-метиленди(бензол-1-сульфонат) натрия", "[Na+].[Na+].[O-]S(=O)(=O)c1ccc(cc1)Cc1ccc(cc1)S(=O)(=O)[O-]"),
            // Salts with water.
            ("тригидрат ацетата натрия", "[Na+].CC(=O)[O-].O.O.O"),
            ("декагидрат сульфата натрия", "[Na+].[Na+].[O-]S(=O)(=O)[O-].O.O.O.O.O.O.O.O.O.O"),
            ("пентагидрат сульфата меди(II)", "[Cu+2].[O-]S(=O)(=O)[O-].O.O.O.O.O"),
            ("гексагидрат хлорида магния", "[Mg+2].[Cl-].[Cl-].O.O.O.O.O.O"),
            ("дигидрат бензол-1,2-бис(тиолата) натрия", "[Na+].[Na+].[S-]c1ccccc1[S-].O.O"),
            ("моногидрат иодида 1-метилпиридин-1-ия", "[I-].C[n+]1ccccc1.O"),
            ("ацетат натрия тригидрат", "[Na+].CC(=O)[O-].O.O.O"),
            ("сульфат меди(II) пентагидрат", "[Cu+2].[O-]S(=O)(=O)[O-].O.O.O.O.O"),
            ("хлорид железа(II) дигидрат", "[Fe+2].[Cl-].[Cl-].O.O"),
            ("бензол-1,2-бис(тиолат) натрия дигидрат", "[Na+].[Na+].[S-]c1ccccc1[S-].O.O"),
            ("гидрохлорид пиридин-2-амина дигидрат", "Nc1ccccn1.Cl.O.O"),
            // The cation, or the base, first and in the genitive, as pharmacists write it.
            ("натрия хлорид", "[Na+].[Cl-]"),
            ("натрия ацетат тригидрат", "[Na+].CC(=O)[O-].O.O.O"),
            ("меди(II) сульфат пентагидрат", "[Cu+2].[O-]S(=O)(=O)[O-].O.O.O.O.O"),
            ("анилина гидрохлорид", "Nc1ccccc1.Cl"),
            // Salts and hydrochlorides of esters, with a space before the acid and without.
            ("этил (4-хлорфенил)фосфонат натрия", "[Na+].CCOP([O-])(=O)c1ccc(Cl)cc1"),
            ("гидрохлорид этил 4-аминобензоата", "CCOC(=O)c1ccc(N)cc1.Cl"),
            ("гидрохлорид этил-4-аминобензоата", "CCOC(=O)c1ccc(N)cc1.Cl"),
            ("хлорид этан-1,2-бис(аминия)", "[Cl-].[Cl-].[NH3+]CC[NH3+]"),
            ("гидросульфат этан-1,2-бис(аминия)", "[NH3+]CC[NH3+].OS(=O)(=O)[O-].OS(=O)(=O)[O-]"),
            ("сульфат N,N,N-триметилметанаминия", "C[N+](C)(C)C.C[N+](C)(C)C.[O-]S(=O)(=O)[O-]"),
            ("1-оксидопиридин-1-ий", "[O-][n+]1ccccc1"),
            ("гидрохлорид пиридин-2-амина", "Nc1ccccn1.Cl"),
            ("бис(дифенилметил)фосфат калия", "[K+].[O-]P(=O)(OC(c1ccccc1)c1ccccc1)OC(c1ccccc1)c1ccccc1"),
            // A ring name at the end keeps its "e"; a typed "(E)" keeps its case.
            ("4-метил-1,3-тиазол", "Cc1cscn1"),
        ] {
            let d = crate::names::name_to_structure(name).unwrap_or_else(|| panic!("{name} not read"));
            let want = crate::formats::parse_smiles(smiles).unwrap();
            assert!(crate::names::same_structure(&crate::formats::expand_labels(&d), &crate::formats::expand_labels(&want)), "{name}");
        }
        assert!(crate::localname::english_readings("(E)-1,2-дифенилэтен").iter().any(|r| r.starts_with("(E)-")));
        // And in English: "triethylazanium chloride".
        assert!(crate::names::name_to_structure("triethylazanium chloride").is_some());
    }

    /// An ester is one word in Russian, as the anion of an acid is: the ester is read, and the
    /// anion where the name is its own, is said to be the anion's, or stands in a salt.
    #[test]
    fn russian_esters_are_read() {
        for (name, smiles) in [
            ("(пропан-2-ил)ацетат", "CC(C)OC(C)=O"),
            ("Изопропилацетат", "CC(C)OC(C)=O"),
            ("н-бутилацетат", "CCCCOC(C)=O"),
            ("фенилацетат", "CC(=O)Oc1ccccc1"),
            ("(4-нитрофенил)ацетат", "CC(=O)Oc1ccc([N+]([O-])=O)cc1"),
            ("метилфенилацетат", "COC(=O)Cc1ccccc1"),
            ("фенилбензоат", "O=C(Oc1ccccc1)c1ccccc1"),
            ("метилпиридин-3-карбоксилат", "COC(=O)c1cccnc1"),
            ("(этан-1,2-диил)диацетат", "CC(=O)OCCOC(C)=O"),
            ("1,4-фенилендиацетат", "CC(=O)Oc1ccc(OC(C)=O)cc1"),
            // One group with several acids whose name is in brackets.
            ("(пропан-1,3-диил)бис(хлорацетат)", "ClCC(=O)OCCCOC(=O)CCl"),
            ("(этан-1,2-диил)бис(4-метилбензол-1-сульфонат)", "Cc1ccc(cc1)S(=O)(=O)OCCOS(=O)(=O)c1ccc(C)cc1"),
            ("(бутан-1,4-диил)ди(метансульфонат)", "CS(=O)(=O)OCCCCOS(C)(=O)=O"),
            ("(пропан-1,2,3-триил)трис(4-метоксибензоат)", "COc1ccc(cc1)C(=O)OCC(OC(=O)c1ccc(OC)cc1)COC(=O)c1ccc(OC)cc1"),
            ("1,4-фениленбис(4-метилбензоат)", "Cc1ccc(cc1)C(=O)Oc1ccc(cc1)OC(=O)c1ccc(C)cc1"),
            ("[1,4-фениленбис(метилен)]бис(4-хлорбензоат)", "Clc1ccc(cc1)C(=O)OCc1ccc(cc1)COC(=O)c1ccc(Cl)cc1"),
            ("этиленбис(хлорацетат)", "ClCC(=O)OCCOC(=O)CCl"),
            ("(пропан-1,3-диил)бис(диэтилфосфат)", "CCOP(=O)(OCC)OCCCOP(=O)(OCC)OCC"),
            ("(2-цианоэтил)-N,N,N′,N′-тетра(пропан-2-ил)фосфородиамидит", "CC(C)N(C(C)C)P(OCCC#N)N(C(C)C)C(C)C"),
            ("тригидро (1-гидроксиэтан-1,1-диил)бис(фосфонат) натрия", "[Na+].CC(O)(P(O)(O)=O)P(O)([O-])=O"),
            ("3-сульфинатопропаноат натрия", "[Na+].[Na+].[O-]C(=O)CCS(=O)[O-]"),
            ("4,4′-(пропан-1,3-диил)бис(3-хлорбензоат) натрия", "[Na+].[Na+].[O-]C(=O)c1ccc(c(Cl)c1)CCCc1ccc(cc1Cl)C(=O)[O-]"),
            ("этил-N-фенилэтанимидат", "CCOC(C)=Nc1ccccc1"),
            ("S-этилфенилкарбамотиоат", "CCSC(=O)Nc1ccccc1"),
            ("метил-п-толуолсульфонат", "COS(=O)(=O)c1ccc(C)cc1"),
            ("диэтилоксалат", "CCOC(=O)C(=O)OCC"),
            ("бутилбензилфталат", "CCCCOC(=O)c1ccccc1C(=O)OCc1ccccc1"),
            ("метилэтилкарбонат", "CCOC(=O)OC"),
            ("диэтилфенилмалонат", "CCOC(=O)C(c1ccccc1)C(=O)OCC"),
            ("диэтилхлорфосфат", "CCOP(=O)(Cl)OCC"),
            ("диметилфосфонат", "COP(=O)OC"),
            ("диметилметилфосфонат", "COP(C)(=O)OC"),
            ("метил-(4-нитрофенил)фенилфосфонат", "COP(=O)(Oc1ccc([N+]([O-])=O)cc1)c1ccccc1"),
            ("фенилфосфонат натрия", "[Na+].[Na+].[O-]P([O-])(=O)c1ccccc1"),
            ("(4-нитрофенил)фосфонат натрия", "[Na+].[Na+].[O-]P([O-])(=O)c1ccc([N+]([O-])=O)cc1"),
            ("этилдифенилфосфинат", "CCOP(=O)(c1ccccc1)c1ccccc1"),
            ("диметилсульфит", "COS(=O)OC"),
            ("метилсульфит натрия", "[Na+].COS([O-])=O"),
            ("этилнитрат", "CCO[N+]([O-])=O"),
            ("амилнитрит", "CCCCCON=O"),
            ("триэтилборат", "CCOB(OCC)OCC"),
            // With a space before the acid, and with the hyphen that Formula wrote up to 0.0.204.
            ("этил 3-метилбутаноат", "CCOC(=O)CC(C)C"),
            ("этил-3-метилбутаноат", "CCOC(=O)CC(C)C"),
            ("этил ацетат", "CCOC(C)=O"),
            ("диметил N-цианокарбонимидодитиоат", "CSC(=NC#N)SC"),
            ("диметил-N-цианокарбонимидодитиоат", "CSC(=NC#N)SC"),
            ("этил (2Ξ)-2-(4-оксо-1,3-тиазолидин-2-илиден)ацетат", "CCOC(=O)C=C1NC(=O)CS1"),
            ("5-(2-гидроксифенил)-3-метилиденоксолан-2-он", "OC1=C(C=CC=C1)C1CC(C(=O)O1)=C"),
            ("4-метилиден-2-оксооксолан-3-карбоновая кислота", "C=C1COC(=O)C1C(=O)O"),
            ("2-этилиденоктановая кислота", "CC=C(C(=O)O)CCCCCC"),
            ("циклопентилиденуксусная кислота", "C1CCCC1=CC(=O)O"),
            // (The "e" of two joined rings goes before an ending: "[3,3′-biindolyliden]-2(1H)-one".)
            ("1-метил[3,3′-бииндолилиден]-2(1H)-он", "CN1C(=O)C(c2ccccc12)=C1C=Nc2ccccc12"),
            ("[1,1′-би(циклогексилиден)]-4-ол", "C1CCCCC1=C1CCC(O)CC1"),
            ("этил-(Ξ)-(4-оксо-1,3-тиазолидин-2-илиден)ацетат", "CCOC(=O)C=C1NC(=O)CS1"),
            ("метил-(2-фенилэтил) (4-хлорфенил)фосфонат", "COP(=O)(OCCc1ccccc1)c1ccc(Cl)cc1"),
            // (With the hyphen before "гидро" up to 0.0.210.)
            ("этилгидро (4-хлорфенил)фосфонат", "CCOP(O)(=O)c1ccc(Cl)cc1"),
            ("этил-гидро (4-хлорфенил)фосфонат", "CCOP(O)(=O)c1ccc(Cl)cc1"),
            ("этилгидро-фенилфосфонат", "CCOP(O)(=O)c1ccccc1"),
            ("(2-аминоэтил)гидро-фенилфосфонат", "NCCOP(O)(=O)c1ccccc1"),
            // The hyphens after the last space belong to the acid.
            ("[S-(2-фенилэтил)] 6′-метил-1′,2′-дигидро[1,1′-бифенил]-2-карботиоат", "CC1=CC=CCC1c1ccccc1C(=O)SCCc1ccccc1"),
            ("метил-(2-фенилэтил)-(4-хлорфенил)фосфонат", "COP(=O)(OCCc1ccccc1)c1ccc(Cl)cc1"),
            ("бензил-дифенилметил-бутандиоат", "O=C(OCc1ccccc1)CCC(=O)OC(c1ccccc1)c1ccccc1"),
            ("этил (4-хлорфенил)фосфонат", "CCOP([O-])(=O)c1ccc(Cl)cc1"),
            ("P,P-диметилфосфинамид", "CP(C)(N)=O"),
            ("(Z)-дифенилдиазеноксид", "[O-]/[N+](c1ccccc1)=N\\c1ccccc1"),
            // In words.
            ("этиловый эфир уксусной кислоты", "CCOC(C)=O"),
            ("уксусная кислота, этиловый эфир", "CCOC(C)=O"),
            ("уксусноэтиловый эфир", "CCOC(C)=O"),
            ("диэтиловый эфир щавелевой кислоты", "CCOC(=O)C(=O)OCC"),
            ("метиловый эфир п-толуолсульфокислоты", "COS(=O)(=O)c1ccc(C)cc1"),
            ("метилфениловый эфир", "COc1ccccc1"),
            ("дифениловый эфир", "c1ccc(Oc2ccccc2)cc1"),
            // Anions.
            ("3-метилбутаноат", "CC(C)CC([O-])=O"),
            ("2-фенилацетат", "[O-]C(=O)Cc1ccccc1"),
            ("фенилацетат-анион", "[O-]C(=O)Cc1ccccc1"),
            ("ацетилсалицилат", "CC(=O)Oc1ccccc1C([O-])=O"),
            ("(4-нитрофенил)ацетат натрия", "[Na+].[O-]C(=O)Cc1ccc([N+]([O-])=O)cc1"),
            ("метилэтилпропандиоат", "CCOC(=O)CC(=O)OC"),
            ("этил(метил)пропандиоат натрия", "[Na+].[Na+].CCC(C)(C([O-])=O)C([O-])=O"),
            // Other names read since then: acyl cyanides, and Russian letters typed for Latin ones.
            ("бензоилцианид", "N#CC(=O)c1ccccc1"),
            ("бензолгексаол", "Oc1c(O)c(O)c(O)c(O)c1O"),
            ("2-сульфидобензоат натрия", "[Na+].[Na+].[S-]c1ccccc1C([O-])=O"),
            ("этил-1Н-индол-3-карбоксилат", "CCOC(=O)c1c[nH]c2ccccc12"),
            ("бисфенол А", "CC(C)(c1ccc(O)cc1)c1ccc(O)cc1"),
        ] {
            let want = crate::formats::expand_labels(&crate::formats::parse_smiles(smiles).unwrap());
            // As in English, some usual words are read by the app's route only ("amyl").
            let typed = crate::names::typed_name(name).unwrap_or_else(|_| panic!("{name} not read"));
            for (route, d) in [("typed", Some(typed)), ("inner", crate::names::name_to_structure(name))] {
                let Some(d) = d else { continue };
                assert!(crate::names::same_structure(&crate::formats::expand_labels(&d), &want), "{name} ({route}): {}", crate::formats::write_smiles(&d));
            }
        }
    }

    #[test]
    fn docosa_is_written_dikoza() {
        let d = crate::formats::parse_smiles("CC/C=C\\C/C=C\\C/C=C\\C/C=C\\C/C=C\\C/C=C\\CCC(O)=O").unwrap();
        let ru = crate::localname::names(crate::localname::grammar("ru"), || crate::names::structure_names(&d)).0.unwrap();
        assert_eq!(ru, "(4Z,7Z,10Z,13Z,16Z,19Z)-дикоза-4,7,10,13,16,19-гексаеновая кислота");
    }

    #[test]
    fn old_spellings_are_read() {
        for (old, smiles) in [
            ("эйкозан", "CCCCCCCCCCCCCCCCCCCC"),
            ("генэйкозан", "CCCCCCCCCCCCCCCCCCCCC"),
            ("докозан", "CCCCCCCCCCCCCCCCCCCCCC"),
            ("дикозан", "CCCCCCCCCCCCCCCCCCCCCC"),
            ("докозагексаеновая кислота", "CC/C=C\\C/C=C\\C/C=C\\C/C=C\\C/C=C\\C/C=C\\CCC(O)=O"),
            ("эйкозановая кислота", "CCCCCCCCCCCCCCCCCCCC(O)=O"),
            ("тетрафенилфосфоний", "c1ccc([P+](c2ccccc2)(c2ccccc2)c2ccccc2)cc1"),
            ("трифенилфосфоний", "c1ccc([PH+](c2ccccc2)c2ccccc2)cc1"),
            ("дифенилиодоний", "c1ccc([I+]c2ccccc2)cc1"),
            ("дифенилиоданий", "c1ccc([I+]c2ccccc2)cc1"),
            // "Декил", as Formula wrote it up to 0.0.196.
            ("три(декил)фосфан", "CCCCCCCCCCP(CCCCCCCCCC)CCCCCCCCCC"),
            ("три(децил)фосфан", "CCCCCCCCCCP(CCCCCCCCCC)CCCCCCCCCC"),
            ("додецилсульфат натрия", "CCCCCCCCCCCCOS(=O)(=O)[O-].[Na+]"),
            ("октадец-9-еновая кислота", "CCCCCCCCC=CCCCCCCCC(O)=O"),
            ("дец-1-ен", "C=CCCCCCCCC"),
        ] {
            let d = crate::names::name_to_structure(old).unwrap_or_else(|| panic!("{old} not read"));
            let want = crate::formats::parse_smiles(smiles).unwrap();
            assert!(crate::names::same_structure(&d, &want), "{old}: {}", crate::formats::write_smiles(&d));
        }
    }

    #[test]
    fn russian_names_read_back() {
        back::check("ru", &english, &|en| find(super::super::ru_common::COMMON, en).is_some() || salt(&en.split(' ').collect::<Vec<_>>()).is_some() || complex(en).is_some());
    }
}
