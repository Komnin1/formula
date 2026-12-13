//! Compound names in Russian: "3-метил-4-этилгексан", "3-метилбутановая кислота",
//! "этил-3-метилбутаноат", "хлорид железа(III)".

use super::{Lexicon, enclose};
use std::sync::OnceLock;

/// Chains, endings and multipliers.
const CHAINS: &[(&str, &str)] = &[
    ("meth", "мет"), ("eth", "эт"), ("prop", "проп"), ("but", "бут"), ("pent", "пент"), ("hex", "гекс"), ("hept", "гепт"), ("oct", "окт"),
    ("non", "нон"), ("dec", "дек"), ("undec", "ундек"), ("dodec", "додек"), ("tridec", "тридек"), ("tetradec", "тетрадек"), ("pentadec", "пентадек"),
    ("hexadec", "гексадек"), ("heptadec", "гептадек"), ("octadec", "октадек"), ("nonadec", "нонадек"), ("icos", "икоз"),
    ("an(e)", "ан"), ("en(e)", "ен"), ("yn(e)", "ин"), ("a$", "а"),
    ("cyclo", "цикло"), ("bicyclo", "бицикло"), ("spiro", "спиро"), ("bi", "би"), ("ter", "тер"),
    ("di", "ди"), ("tri", "три"), ("tetra", "тетра"), ("penta", "пента"), ("hexa", "гекса"), ("hepta", "гепта"), ("octa", "окта"), ("nona", "нона"),
    ("deca", "дека"), ("undeca", "ундека"), ("dodeca", "додека"), ("icosa", "икоза"), ("tetr", "тетр"),
    ("bis", "бис"), ("tris", "трис"), ("tetrakis", "тетракис"), ("pentakis", "пентакис"), ("hexakis", "гексакис"), ("heptakis", "гептакис"), ("octakis", "октакис"),
    ("tert", "трет"), ("sec", "втор"), ("cis", "цис"), ("trans", "транс"),
];

/// Main groups as endings, and the words before "acid".
const ENDINGS: &[(&str, &str)] = &[
    ("ol", "ол"), ("thiol", "тиол"), ("selenol", "селенол"), ("tellurol", "теллурол"), ("one", "он"), ("thione", "тион"), ("al$", "аль"),
    ("amin(e)", "амин"), ("imin(e)", "имин"), ("amid(e)", "амид"), ("nitrile", "нитрил"), ("carbaldehyde", "карбальдегид"), ("carbonitrile", "карбонитрил"),
    ("carboxamid(e)", "карбоксамид"), ("sulfonamid(e)", "сульфонамид"), ("hydrazid(e)", "гидразид"), ("oat(e)", "оат"), ("carboxylat(e)", "карбоксилат"), ("sulfonat(e)", "сульфонат"),
    ("olat(e)", "олят"), ("thiolat(e)", "тиолат"), ("ium", "ий"),
    ("oic", "овая"), ("carboxylic", "карбоновая"), ("sulfonic", "сульфоновая"), ("sulfinic", "сульфиновая"), ("phosphonic", "фосфоновая"), ("boronic", "бороновая"),
    ("acetic", "уксусная"), ("formic", "муравьиная"), ("benzoic", "бензойная"),
    ("acetat(e)", "ацетат"), ("format(e)", "формиат"), ("benzoat(e)", "бензоат"), ("phenolat(e)", "фенолят"),
    ("acetamid(e)", "ацетамид"), ("formamid(e)", "формамид"), ("benzamid(e)", "бензамид"), ("acetonitrile", "ацетонитрил"), ("benzonitrile", "бензонитрил"),
    ("acetaldehyde", "ацетальдегид"), ("formaldehyde", "формальдегид"), ("benzaldehyde", "бензальдегид"),
];

/// Groups named as prefixes.
const GROUPS: &[(&str, &str)] = &[
    ("yl", "ил"), ("ylidene", "илиден"), ("ylidyne", "илидин"), ("oyl", "оил"), ("oxy", "окси"),
    ("fluoro", "фтор"), ("chloro", "хлор"), ("bromo", "бром"), ("iodo", "иод"),
    ("hydroxy", "гидрокси"), ("methoxy", "метокси"), ("ethoxy", "этокси"), ("propoxy", "пропокси"), ("butoxy", "бутокси"), ("phenoxy", "фенокси"),
    ("oxo", "оксо"), ("thioxo", "тиоксо"), ("amino", "амино"), ("imino", "имино"), ("nitro", "нитро"), ("nitroso", "нитрозо"), ("cyano", "циано"), ("azido", "азидо"),
    ("isocyano", "изоциано"), ("cyanato", "цианато"), ("isocyanato", "изоцианато"), ("thiocyanato", "тиоцианато"), ("isothiocyanato", "изотиоцианато"),
    ("phenyl", "фенил"), ("benzyl", "бензил"), ("benzoyl", "бензоил"), ("allyl", "аллил"), ("anilino", "анилино"), ("phen", "фен"),
    ("formyl", "формил"), ("acetyl", "ацетил"), ("acetamido", "ацетамидо"), ("formamido", "формамидо"), ("benzamido", "бензамидо"), ("amido", "амидо"),
    ("carboxy", "карбокси"), ("carbonyl", "карбонил"), ("carbamoyl", "карбамоил"), ("sulfo", "сульфо"), ("sulfanyl", "сульфанил"), ("selanyl", "селанил"), ("tellanyl", "телланил"),
    ("sulfinyl", "сульфинил"), ("sulfonyl", "сульфонил"), ("sulfamoyl", "сульфамоил"), ("seleninyl", "селенинил"), ("selenonyl", "селенонил"), ("tellurinyl", "теллуринил"), ("telluronyl", "теллуронил"),
    ("hydrazinyl", "гидразинил"), ("diazenyl", "диазенил"), ("azanyl", "азанил"), ("hydro", "гидро"),
    ("phosphoryl", "фосфорил"), ("phosphanyl", "фосфанил"), ("phosphono", "фосфоно"), ("borono", "бороно"), ("arsanyl", "арсанил"), ("stibanyl", "стибанил"), ("bismuthanyl", "висмутанил"),
];

/// Rings with names of their own, and the parts ring names are built from.
const RINGS: &[(&str, &str)] = &[
    ("benzen(e)", "бензол"), ("phenol", "фенол"), ("anilin(e)", "анилин"), ("toluen(e)", "толуол"), ("naphthalen(e)", "нафталин"), ("anthracen(e)", "антрацен"),
    ("phenanthren(e)", "фенантрен"), ("azulen(e)", "азулен"), ("pentalen(e)", "пентален"), ("inden(e)", "инден"), ("fluoren(e)", "флуорен"), ("pyren(e)", "пирен"),
    ("chrysen(e)", "хризен"), ("tetracen(e)", "тетрацен"), ("annulen(e)", "аннулен"), ("acenaphthylen(e)", "аценафтилен"),
    ("furan", "фуран"), ("pyran", "пиран"), ("thiophen(e)", "тиофен"), ("selenophen(e)", "селенофен"), ("tellurophen(e)", "теллурофен"), ("thiopyran", "тиопиран"), ("selenopyran", "селенопиран"), ("telluropyran", "теллуропиран"),
    ("pyrrol(e)", "пиррол"), ("pyrrolidin(e)", "пирролидин"), ("imidazol(e)", "имидазол"), ("imidazolidin(e)", "имидазолидин"), ("pyrazol(e)", "пиразол"), ("pyrazolidin(e)", "пиразолидин"),
    ("pyridin(e)", "пиридин"), ("pyridazin(e)", "пиридазин"), ("pyrimidin(e)", "пиримидин"), ("pyrazin(e)", "пиразин"), ("piperidin(e)", "пиперидин"), ("piperazin(e)", "пиперазин"),
    ("morpholin(e)", "морфолин"), ("thiomorpholin(e)", "тиоморфолин"), ("indol(e)", "индол"), ("isoindol(e)", "изоиндол"), ("indolizin(e)", "индолизин"), ("indazol(e)", "индазол"),
    ("benzimidazol(e)", "бензимидазол"), ("purin(e)", "пурин"), ("quinolin(e)", "хинолин"), ("isoquinolin(e)", "изохинолин"), ("quinazolin(e)", "хиназолин"), ("quinoxalin(e)", "хиноксалин"),
    ("quinolizin(e)", "хинолизин"), ("cinnolin(e)", "циннолин"), ("phthalazin(e)", "фталазин"), ("naphthyridin(e)", "нафтиридин"), ("pteridin(e)", "птеридин"), ("pyrrolizin(e)", "пирролизин"),
    ("acridin(e)", "акридин"), ("carbazol(e)", "карбазол"), ("xanthen(e)", "ксантен"), ("thioxanthen(e)", "тиоксантен"), ("phenothiazin(e)", "фенотиазин"), ("phenoxazin(e)", "феноксазин"),
    ("phenazin(e)", "феназин"), ("oxanthren(e)", "оксантрен"), ("thianthren(e)", "тиантрен"), ("phenanthridin(e)", "фенантридин"), ("phenanthrolin(e)", "фенантролин"),
    ("benzo", "бензо"), ("benz", "бенз"), ("furo", "фуро"), ("thieno", "тиено"), ("pyrrolo", "пирроло"), ("imidazo", "имидазо"), ("pyrazolo", "пиразоло"), ("pyrido", "пиридо"),
    ("pyrimido", "пиримидо"), ("pyrazino", "пиразино"), ("pyridazino", "пиридазино"), ("naphtho", "нафто"), ("indeno", "индено"), ("indolo", "индоло"), ("quinolino", "хинолино"),
    ("thiazolo", "тиазоло"), ("oxazolo", "оксазоло"), ("triazolo", "триазоло"),
    // Hantzsch–Widman and replacement names: "оксокан", "1,3-тиазол", "8-азабицикло…".
    ("oxa", "окса"), ("ox", "окс"), ("thia", "тиа"), ("thi", "ти"), ("selena", "селена"), ("selen", "селен"), ("tellura", "теллура"), ("tellur", "теллур"), ("aza", "аза"), ("az", "аз"),
    ("phospha", "фосфа"), ("phosph", "фосф"), ("arsa", "арса"), ("ars", "арс"), ("stiba", "стиба"), ("stib", "стиб"), ("bisma", "висма"), ("bism", "висм"), ("sila", "сила"), ("sil", "сил"),
    ("germa", "герма"), ("germ", "герм"), ("stanna", "станна"), ("stann", "станн"), ("plumba", "плюмба"), ("plumb", "плюмб"), ("bora", "бора"), ("bor", "бор"),
    ("iridin(e)", "иридин"), ("iran(e)", "иран"), ("etidin(e)", "етидин"), ("etan(e)", "етан"), ("olidin(e)", "олидин"), ("olan(e)", "олан"), ("inan(e)", "инан"), ("epan(e)", "епан"), ("ocan(e)", "окан"),
    ("onan(e)", "онан"), ("ecan(e)", "екан"), ("irin(e)", "ирин"), ("iren(e)", "ирен"), ("ete", "ет"), ("ol(e)", "ол"), ("in(e)", "ин"), ("inin(e)", "инин"), ("epin(e)", "епин"), ("ocin(e)", "оцин"),
    ("onin(e)", "онин"), ("ecin(e)", "ецин"),
];

/// Hydrides of other elements as parent compounds.
const HYDRIDES: &[(&str, &str)] = &[
    ("hydrazin(e)", "гидразин"), ("ammonia", "аммиак"), ("ammonium", "аммоний"), ("phosphin(e)", "фосфин"), ("phosphan(e)", "фосфан"), ("phosphonium", "фосфоний"), ("arsin(e)", "арсин"),
    ("stibin(e)", "стибин"), ("bismin(e)", "висмутин"), ("bismuthan(e)", "висмутан"), ("boran(e)", "боран"), ("urea", "мочевина"), ("water", "вода"),
];

/// Ligands of complexes.
const LIGANDS: &[(&str, &str)] = &[
    ("hydrido", "гидридо"), ("fluorido", "фторидо"), ("chlorido", "хлоридо"), ("bromido", "бромидо"), ("iodido", "иодидо"), ("oxido", "оксидо"), ("hydroxido", "гидроксидо"), ("aqua", "аква"),
    ("sulfido", "сульфидо"), ("sulfanido", "сульфанидо"), ("ammine", "аммин"), ("azanido", "азанидо"), ("nitrosyl", "нитрозил"), ("cyanido", "цианидо"),
    ("acetato", "ацетато"), ("formato", "формиато"), ("benzoato", "бензоато"), ("oato", "оато"), ("carboxylato", "карбоксилато"), ("olato", "олято"), ("thiolato", "тиолато"), ("phenolato", "фенолято"),
];

/// Elements: the name, the genitive, and the stem of complex anions ("феррат").
const ELEMENTS: &[(&str, &str, &str, &str)] = &[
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
const ANIONS: &[(&str, &str)] = &[
    ("oxide", "оксид"), ("peroxide", "пероксид"), ("hydroxide", "гидроксид"), ("hydride", "гидрид"), ("fluoride", "фторид"), ("chloride", "хлорид"), ("bromide", "бромид"), ("iodide", "иодид"),
    ("sulfide", "сульфид"), ("selenide", "селенид"), ("telluride", "теллурид"), ("nitride", "нитрид"), ("phosphide", "фосфид"), ("azide", "азид"), ("cyanide", "цианид"), ("cyanate", "цианат"),
    ("thiocyanate", "тиоцианат"), ("nitrate", "нитрат"), ("nitrite", "нитрит"), ("sulfate", "сульфат"), ("sulfite", "сульфит"), ("thiosulfate", "тиосульфат"), ("disulfite", "дисульфит"),
    ("peroxydisulfate", "пероксодисульфат"), ("phosphate", "фосфат"), ("diphosphate", "дифосфат"), ("phosphonate", "фосфонат"), ("carbonate", "карбонат"), ("oxalate", "оксалат"), ("borate", "борат"),
    ("tetrafluoroborate", "тетрафтороборат"), ("aluminate", "алюминат"), ("silicate", "силикат"), ("hexafluorosilicate", "гексафторосиликат"), ("hexafluorophosphate", "гексафторофосфат"),
    ("perchlorate", "перхлорат"), ("chlorate", "хлорат"), ("chlorite", "хлорит"), ("hypochlorite", "гипохлорит"), ("perbromate", "пербромат"), ("bromate", "бромат"), ("hypobromite", "гипобромит"),
    ("periodate", "периодат"), ("iodate", "иодат"), ("permanganate", "перманганат"), ("manganate", "манганат"), ("chromate", "хромат"), ("dichromate", "дихромат"), ("molybdate", "молибдат"),
    ("tungstate", "вольфрамат"), ("vanadate", "ванадат"), ("arsenate", "арсенат"), ("arsenite", "арсенит"), ("selenate", "селенат"), ("selenite", "селенит"), ("carbide", "карбид"), ("boride", "борид"),
    ("silicide", "силицид"), ("arsenide", "арсенид"), ("xenide", "ксенид"), ("tartrate", "тартрат"), ("citrate", "цитрат"), ("lactate", "лактат"), ("phthalate", "фталат"), ("benzene-1,2-dicarboxylate", "фталат"), ("stearate", "стеарат"),
    ("palmitate", "пальмитат"), ("oleate", "олеат"), ("salicylate", "салицилат"), ("succinate", "сукцинат"), ("malonate", "малонат"), ("maleate", "малеат"), ("fumarate", "фумарат"), ("ascorbate", "аскорбат"),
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
    L.get_or_init(|| Lexicon::new([CHAINS, ENDINGS, GROUPS, RINGS, HYDRIDES, LIGANDS].into_iter().flatten().copied(), str::to_string, |out, part| out.push_str(part)))
}

fn find(table: &[(&'static str, &'static str)], w: &str) -> Option<&'static str> {
    table.iter().find(|x| x.0 == w).map(|x| x.1)
}

pub fn piece(s: &str) -> Option<String> {
    lexicon().piece(s)
}

/// "iron(III)" → "железа(III)".
fn cation(w: &str) -> Option<String> {
    let (name, state) = w.find('(').map_or((w, ""), |k| w.split_at(k));
    if !state.chars().all(|c| "()0IVX".contains(c)) {
        return None;
    }
    ELEMENTS.iter().find(|e| e.0 == name).map(|e| format!("{}{}", e.2, state))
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
    let systematic = || if acid.is_empty() && word.ends_with("ate") { piece(word) } else { None };
    let name = find(ANIONS, word).map(str::to_string).or_else(systematic)?;
    Some(format!("{acid}{name}"))
}

/// Salts, oxides and other compounds named by two classes: "сульфат натрия", "оксид
/// ванадия(V)", "пентаоксид диазота", "пентагидрат сульфата меди(II)".
fn salt(words: &[&str]) -> Option<String> {
    if let [rest @ .., last] = words {
        if let (Some(h), true) = (find(HYDRATES, last), rest.len() > 1) {
            let s = salt(rest)?;
            // "сульфат натрия" → "сульфата натрия": these words are all masculine.
            let (head, tail) = s.split_once(' ')?;
            return Some(format!("{h} {head}а {tail}"));
        }
    }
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

/// Complexes: the metal comes last, "тетраамминмедь(II)", "гексацианидоферрат(II)".
fn complex(name: &str) -> Option<String> {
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
            let metal = if anionic { ru.3 } else { ru.1 };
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
    match words[..] {
        [w] => {
            if let Some(n) = complex(w) {
                return Some(n);
            }
            let n = piece(w)?;
            // An ending that belongs before "acid" doesn't stand alone.
            (!n.ends_with("ая")).then_some(n)
        }
        [w, "acid"] => piece(w).filter(|n| n.ends_with("ая")).map(|n| format!("{n} кислота")),
        _ => salt(&words).or_else(|| class(&words)),
    }
}

/// Esters and other names of two organic parts: "этил-3-метилбутаноат", "(пропан-2-ил)ацетат",
/// "ацетилхлорид", "трифенилфосфиноксид".
fn class(words: &[&str]) -> Option<String> {
    let [a, b] = *words else { return None };
    let first = piece(a)?;
    if b.ends_with("ate") {
        if !["ил", "окси", "циано", ")", "]", "}"].iter().any(|e| first.ends_with(e)) {
            return None;
        }
        let acid = piece(b)?;
        if !acid.ends_with("ат") {
            return None;
        }
        let group = if first.chars().any(|c| c.is_ascii_digit() || "([{".contains(c)) { enclose(&first) } else { first };
        let glued = acid.starts_with(|c: char| c.is_lowercase());
        return Some(format!("{group}{}{acid}", if glued { "" } else { "-" }));
    }
    if matches!(b, "fluoride" | "chloride" | "bromide" | "iodide" | "cyanide" | "azide" | "oxide") && first.chars().all(|c| c.is_lowercase() || c == '-') {
        return Some(format!("{first}{}", find(ANIONS, b)?));
    }
    None
}

#[cfg(test)]
#[test]
fn names_in_russian() {
    let g = super::grammar("ru");
    for (smiles, name) in [
        ("CCC(CC)C(C)CC", "3-метил-4-этилгексан"),
        ("CC(C)CC(O)=O", "3-метилбутановая кислота"),
        ("CCOC(=O)CC(C)C", "этил-3-метилбутаноат"),
        ("CC(=O)OC(C)C", "(пропан-2-ил)ацетат"),
        ("C=CCC=O", "бут-3-еналь"),
        ("Clc1ccc(I)cc1", "1-иод-4-хлорбензол"),
        ("CC(C)(C)c1c[nH]c2ccccc12", "3-трет-бутил-1H-индол"),
        ("[Fe+3].[Cl-].[Cl-].[Cl-]", "хлорид железа(III)"),
        ("[Cu+2].[O-]S(=O)(=O)[O-].O.O.O.O.O", "пентагидрат сульфата меди(II)"),
        ("[Na+].OC(=O)[O-]", "гидрокарбонат натрия"),
        ("[Na+].OC(=O)c1ccccc1C(=O)[O-]", "гидрофталат натрия"),
        ("[N-]=[N+]=O", "оксид азота(I)"),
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

#[cfg(test)]
mod back {
    use super::super::back;
    use super::*;

    /// English readings of a whole Russian name.
    fn english(name: &str) -> Vec<String> {
        static P: OnceLock<back::Parts> = OnceLock::new();
        let parts = P.get_or_init(|| [CHAINS, ENDINGS, GROUPS, RINGS, HYDRIDES].concat().into_iter().map(|(en, ru)| (ru.to_string(), en.to_string())).collect());
        if let Some(a) = name.strip_suffix(" кислота") {
            return back::pieces(a, parts).into_iter().map(|p| format!("{p} acid")).collect();
        }
        let mut out = back::pieces(name, parts);
        if name.ends_with("ат") {
            out.extend(back::glued_ester(name, "ил", parts));
        }
        out
    }

    #[test]
    fn russian_names_read_back() {
        back::check("ru", &english, &|en| find(super::super::ru_common::COMMON, en).is_some() || salt(&en.split(' ').collect::<Vec<_>>()).is_some() || complex(en).is_some());
    }
}
