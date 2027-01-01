# Changelog

Formula's version number is set in one place, `version` in `Cargo.toml`. The About box, the
Windows installer (`Formula-Setup-<version>.exe`) and the Mac disk image
(`Formula-<version>.dmg`) all take it from there.

To release a new version:
1. Raise the number in `Cargo.toml`. The numbers are MAJOR.MINOR.PATCH; while Formula is in
   early development each release raises the last number (0.0.2 → 0.0.3). Raise MINOR
   (→ 0.1.0) or MAJOR (→ 1.0.0) only when you decide the program has reached that stage.
2. Add a section below saying what changed.
3. Build the installers:
   - Mac: `sh installer/macos/build-dmg.sh`
   - Windows: `installer/windows/build-installer.bat`

## 0.0.218

Corrects the names of metal complexes and a few ferrocenes, in which 0.0.217 had made new faults, and removes ways in which a typed label, a caption or a damaged file could close Formula or fill the memory of the computer.

- The name of a metal complex again says by which atom the ligand is bound: "chlorido(1-methyl-1H-imidazole-κN³)gold(I)". In 0.0.217 it was "…-κN¹…", another complex, and so for most ligands with several atoms of one kind, such as purines, tetrazoles and the esters and ions of oxygen acids. Of like atoms the lowest place is given, as 0.0.217 had brought in: "(2,2′-bipyridine-κN¹)chloridogold(I)", which was "…-κN¹′…" in 0.0.216.
- A double bond in a ligand of a metal complex whose configuration the drawing leaves open is named so, with Ξ: "chlorido{4-[(1Ξ)-2-phenylethen-1-yl]pyridine}silver(I)". It was named E or Z, as the drawing happened to lie.
- Amides and amines of ferrocene with a group on a numbered nitrogen atom are read: "N¹-methylferrocene-1,1′-dicarboxamide", "N,N′-dimethylferrocene-1,1′-dicarboxamide".
- Names that Formula gave up to 0.0.216 to ferrocenes with a group of several parts are read again: "1′-hydrazinecarbonylferrocene-1-carboxylic acid", "1′-methoxycarbonothioylferrocene-1-carboxamide".
- "N-methyl1′-hydroxymethylferrocene-1-carboxamide", a name of 0.0.216 without its hyphen, was read as another compound in 0.0.217. Each group on a ferrocene needs its own number now.
- Where only one atom of a chain has room for a group, its number may be missing: "oxopropanedial" and "hydroxypropanedial", for which 0.0.217 asked for a number, and "dioxobutanedioic acid", which was not read.
- A radical or an anion whose name leaves open which atom is meant is no longer guessed: "hydroxyethanyl", "pyridinyl", "naphthalenide". 0.0.217 read the first one with the free electron on oxygen. Formula gives the number itself now: "benzoat-2-yl", which was "benzoatyl".
- Structure codes of aryl anions such as `[c-]1ccccc1` are opened.
- Atoms and groups are counted in whole numbers from 1 on, wherever Formula takes their number from a text. Zero, fractions and impossible numbers are refused:
  - A label that ends with a zero typed for the letter O, "CO0" or "NO0", filled the whole memory of the computer. Such a label is now reported as not understood, and so is "CO0H", which was drawn as "COH" and counted without its oxygen atoms.
  - A caption with a zero behind the symbol of a metal, "Na0Cl", closed Formula when the panel Name ↔ Structure was open.
  - A name with an absurd proportion, "zinc chloride—ethanol (1/4294967296)", filled the memory as well; "(1/0)" was read as zinc chloride alone.
  - "toluene-d0" and "(²H0)methane" were read with one deuterium atom.
  - A place, a mass number or a bonding number that the compound cannot have was left out without a word: "sodium 5-methoxyethoxide" was drawn as the 2-methoxy compound, "N99-methyladenine" as N⁶-methyladenine, "(⁵C)methane" with a nucleus lighter than its six protons. Such names, "quinolin-8-ol 99-oxide" and "λ⁰-sulfane" among them, are not read.
  - A structure code with a charge or a mass number out of range is not opened. `[Ba+1000]` was drawn with the charge −24, and `C[99999CH3]` as plain ethane.
  - Labels with very large numbers, "C65536" or "BF41000", no longer keep the window waiting.
- A damaged file with an atom, an arrow or a caption far beyond the page opens with that point brought back within reach, at most 70 m from the corner of the page. A hashed bond to such an atom, drawn line by line, filled the whole memory of the computer.

## 0.0.217

Compounds with several acid groups, like or unlike, have the names that the rules give them: biurets and Boc₂N compounds, esters of a diol with two acids, mixed anhydrides, peroxy and thioperoxy acids, dithiocarbamates, and the salts of complex ions. A name that leaves out a number is no longer guessed: where "dibromobutane" can be several compounds, Formula asks for the numbers. The numbers in brackets are the sections of the IUPAC recommendations of 2013.

- Two or more units of carbonic acid in a row, joined through oxygen, nitrogen or sulfur, are one acid: biuret is "2-imidodicarbonic diamide", which was "N-carbamoylurea", and biguanide "imidodicarbonimidic diamide". A Boc₂N compound is an ester of this acid: "di-tert-butyl 2-benzyl-2-imidodicarbonate", which was "tert-butyl benzyl(tert-butoxycarbonyl)carbamate". "Dicarbonic dichloride" was "carbonochloridic anhydride" (P-65.2.3). The former names are read.
- Of unlike acid groups in one compound the senior one ends the name, in the order carboxylic, peroxy, thio, imidic, hydrazonic, sulfonic, sulfinic acid. The same order holds for esters, amides, hydrazides, ions, halides and azides: "4-(chlorosulfonyl)benzoyl chloride", which was "1-carbonochloridoyl-4-(chlorosulfonyl)benzene", "4-carbamimidoylbenzene-1-carbothioamide", which was "4-carbamothioylbenzene-1-carboximidamide", "4-(sulfanylcarbonyl)benzene-1-carboperoxoic acid", "disodium 2-sulfinatoethane-1-sulfonate" (P-41, P-43.1).
- Of unlike esters the one of the senior acid ends the name, with the esters of carbamic and carbonic acid after those of carbon and sulfur: "2-[(tert-butoxycarbonyl)amino]ethyl methanesulfonate", which was "tert-butyl {2-[(methanesulfonyl)oxy]ethyl}carbamate" (P-41, P-65.2.1.4).
- Esters of one diol with two unlike acids name the diol first, also where the diol is made of several parts: "oxydi(ethane-2,1-diyl) acetate propanoate", which was "2-[2-(acetyloxy)ethoxy]ethyl propanoate", "[1,1′-biphenyl]-4,4′-diyl acetate propanoate", "ethane-1,2-diyl acetate methanesulfonate" (P-65.6.3.3.3). So do the esters of thio acids: "S,S′-(ethane-1,2-diyl) bis(ethanethioate)", which was "S-[2-(acetylsulfanyl)ethyl] ethanethioate".
- A diol between two half esters: "dimethyl ethane-1,2-diyl dibutanedioate", which was "2-[(4-methoxy-4-oxobutanoyl)oxy]ethyl methyl butanedioate", "dimethyl butane-1,4-diyl bis(carbonate)", which was "3,10-dioxo-2,4,9,11-tetraoxadodecane". Nitrates of polyols: "butane-1,2,3,4-tetrayl tetranitrate".
- Several like halides, azides or esters of thio, peroxy, imidic and sulfonic acids in one compound. Where the parts are alike their acid is multiplied: "3,3′-oxydipropanoyl dichloride", which was "1-chloro-3-(3-chloro-3-oxopropoxy)-1-oxopropane", "4,4′-oxydi(benzene-1-sulfonyl) dichloride", "S,S′-dimethyl 4,4′-oxydi(benzene-1-carbothioate)", "3,3′-oxydi(propanethioic S-acid)". Where they are not, one ends the name and the other is a group: "4-(2-chloro-2-oxoethyl)benzoyl chloride", which was "1-carbonochloridoyl-4-(2-chloro-2-oxoethyl)benzene" (P-15.3, P-44.1.1).
- Halides of two kinds: the senior one ends the name unless either could be at either end, "4-chloro-3-methyl-4-oxobutanoyl fluoride", which was "1-chloro-4-fluoro-2-methyl-1,4-dioxobutane". "Methylbutanedioyl chloride fluoride" stood for two compounds (P-65.5.1, P-65.5.4).
- The configurations of two C=N bonds in the endings of a ring have the numbers of the ring: "(1Z,4Z)-N′¹,N′⁴-dihydroxybenzene-1,4-dicarboximidamide". They were left out of the name, also where they were drawn. So "(1Ξ,4Ξ)-N¹,N⁴-dimethylbenzene-1,4-dicarboximidoyl dichloride" has the name of its acid, which was "1,4-di[(Ξ)-N-methylcarbonochloridimidoyl]benzene", and "4,4′-oxydi[(Ξ)-benzene-1-carbohydrazonic acid]" is multiplied (P-93.5.1.4.2.1).
- Two halides of carbamic acid: "N,N′-(ethane-1,2-diyl)bis(N-methylcarbonochloridic amide)", which was "N,N′-(ethane-1,2-diyl)bis(1-chloro-N-methylformamide)" (P-66.1.1.1.2.2).
- Nitrates and nitrites of two unlike alcohols: "4-[(nitrooxy)methyl]phenyl nitrate", which was "1-(nitrooxy)-4-[(nitrooxy)methyl]benzene" (P-67.1.3.2).
- Unlike ester groups on EDTA and its kin say where they are: "1,1″-diethyl 1′,1‴-dimethyl 2,2′,2″,2‴-(ethane-1,2-diyldinitrilo)tetraacetate". The name without these numbers stood for two compounds.
- Anhydrides of carbonic, nitric, boric and phosphorus acids with carbon acids: "acetic (ethyl carbonic) anhydride", "acetic nitric anhydride", which was "acetyl nitrate", "tetraacetic (ethane-1,2-diyl)bis(phosphonic) tetraanhydride", "acetic (ethyl carbonic) peroxyanhydride", which had no name (P-65.7).
- Peroxy and thioperoxy acids and their esters say with letters which atom is where: "methyl ethane(dithioperoxoate)", which was "1-(methyldisulfanyl)ethan-1-one", "SO-methyl ethane(thioperoxoate)", "tert-butyl ethaneperoxothioate". "Tert-butyl methanesulfonoperoxoate" and "dipotassium sulfuroperoxoate" had no name (P-65.1.5.3, P-65.3.1.2).
- Half esters of carbonic acid: "2-(carboxyoxy)ethyl acetate", which was "[2-(acetyloxy)ethoxy]formic acid", "sodium 2-(acetyloxy)ethyl carbonate" (P-65.2.1.6). Xanthates beside another ester, such as "potassium O-(3-methoxy-3-oxopropyl) carbonodithioate", had no name. The ions have the name that their salts have: "O-ethyl carbonodithioate", which was "ethoxy(sulfanylidene)methanethiolate".
- Two thio acid groups, both on ring nitrogen or one of them, are both in the ending: "piperazine-1,4-dicarbodithioic acid", which was "4-(dithiocarboxy)piperazine-1-carbodithioic acid". The dithiocarbamate of an amino acid shows both charges: "disodium 1-(carbodithioato)pyrrolidine-2-carboxylate", which was "disodium 1-(dithiocarboxy)pyrrolidine-2-carboxylate". Ions such as "4-(carbodithioato)benzoate" and "{2-[(carbodithioato)(ethyl)amino]ethyl}(methyl)carbamodithioate" had no name.
- Acid groups on nitrogen, phosphorus, silicon and their kin take the endings of carbon acids: "phosphanecarboxylic acid", which was "phosphanylformic acid", "hydroxylamine-O-carboxamide", "(Ξ)-diazenedicarbaldehyde", "disilane-1,2-dicarboxylic acid", "methyl hydrazinecarboximidothioate" (P-65.1.2.2.2).
- Imines, amidines, amides and esters with a group of silicon or boron: "N-(trimethylsilyl)propan-2-imine", which was "1,1,1-trimethyl-N-(propan-2-ylidene)silanamine", "N′-(trimethylsilyl)ethanimidamide", "N-(dimethylboranyl)acetamide", "S-(trimethylsilyl) ethanethioate". "1,1,1-Trimethylsilanaminium" had no name. "Bis(methylsilyl) carbonate" was "dimethylsilyl carbonate", which is another compound.
- Two chlorine or oxygen atoms on the nitrogen of an amide or amine: "N,N-dichloroacetamide", which was "1-(dichloroamino)-1-oxoethane", "N,N-dimethoxymethanamine", "N,N-dichlorobenzenesulfonamide" (P-62.4). Amides of carbonochloridic acid: "N-carbonochloridoylacetamide", which was "1-(carbonochloridoylamino)-1-oxoethane" (P-65.2.1.5).
- An acyl group on the sulfur atom of a sulfone is a ketone: "1-(methanesulfonyl)ethan-1-one", which was "1-(methanesulfonyl)-1-oxoethane" (P-64.3.2).
- A nitramine beside a senior group: "3-nitramidopropanoic acid", which was "3-(nitroamino)propanoic acid" (P-67.1.4.3.2).
- Where two amino groups are on one atom, the letter says which atom it is: "N²-methylbutane-2,2-diamine", "N¹,N′¹-dimethylcyclohexane-1,1-diamine" (P-62.2.4.1.2).
- Ferrocene, ruthenocene, nickelocene and four more metallocenes are parents with groups on both rings: "1,1′-dimethylferrocene", "ferrocene-1,1′-dicarboxylic acid" and "1,1″-biferrocene" had no name, "(ferrocene-1,1′-diyl)bis(diphenylphosphane)" was "(1′-diphenylphosphanylferrocen-1-yl)di(phenyl)phosphane" (P-69.2.7). A chain from ring to ring gives "1(1,1′)-ferrocenacyclotetraphane", a silicon atom between them "(ferrocene-1,1′-diyl)di(methyl)silane".
- Salts of complex ions are named as salts: "hexaamminecobalt(III) chloride", which was "chloride—hexaamminecobalt(III) (3/1)", "tetraamminecopper(II) sulfate", "ammonium tetrachloridoplatinate(II)", "bis(η⁵-cyclopentadienyl)iron(1+) hexafluorophosphate". "Potassium tetrachloridoplatinate(II)" and "sodium tetrachloridoaluminate" had no name.
- The alkoxide, phenoxide and thiolate ions of a metal salt are counted: "magnesium dimethoxide", "titanium tetra(propan-2-olate)", which was "titanium(IV) propan-2-olate".
- An acid salt drawn with a bare H⁺ has its name: "sodium hydrogen butanedioate".
- Two charged sulfur or oxygen atoms on one atom are "bis" too: "disodium methanebis(thiolate)", which was "disodium methanedithiolate" (P-72.2.2.2.2).
- Like units on the arms of a dialkyne are counted: "4,4′-[1,4-phenylenedi(ethyne-2,1-diyl)]dibenzoic acid", which was "4-({4-[(4-carboxyphenyl)ethynyl]phenyl}ethynyl)benzoic acid" (P-15.3).
- Astatine compounds such as "benzoyl astatide" and "1-astato-4-methylbenzene", radicals such as "2-acetylhydrazin-1-yl", and "trimethyl(nitro)silane" have names.
- The names of a few compounds depended on which atom the drawing began with or how the double bonds of a ring were drawn. "2-[Di(pyridin-2-yl)methylidene]hydrazine-1-carbothioamide" got a "(2Ξ)-" from one drawing and none from another, and "pyridine-2,5-diyl diacetate" was "5-(acetyloxy)pyridin-2-yl acetate" in one of them.

Name to Structure:

- Where a name leaves out a number and more than one compound is possible, Formula asks for it: "dibromobutane", "hexanediol", "phenylethanol", "bromohexanoic acid", "hexenal", "cyclohexanedione", "ethyl methyl 2-methylbutanedioate". It took the first free place before, so "dibromobutane" was 1,1-dibromobutane. Names that everybody uses for one compound are read as that compound: "bromobutane", "trichloroethane", "butanetriol", "chloropropan-2-ol", "dimercaptosuccinic acid", "aminoundecanoic acid", "butadiene". A ring with groups and no numbers, as in "dibromobenzene", is drawn with the groups at any place, as before.
- Halides of two kinds with the numbers of their places: "2-methylbutanedioyl 1-bromide 4-chloride". Without the numbers Formula asks for them.
- "Thio" before the usual name of an acid belongs to the acid: "N-methylthioacetamide", "4-chlorothiobenzoic acid", "2-ethylthioisonicotinamide", "trifluorothioacetic acid". They were read as compounds with the group on sulfur. "Methylthioacetic acid" and "2-methylthiobenzoic acid" stay the sulfanyl compounds that are sold under these names.
- A protecting group in front of an amine is on its nitrogen atom: "Boc-4-piperidone", "Boc-indole", "Cbz-4-piperidone", "Boc-allylglycine". It was put on carbon. "Boc-tyramine" and "Boc-nipecotic acid" were not read.
- Every ion of an acid with several charges: "benzene-1,4-dicarbodithioate" had one charge only, and "4-(sulfanylcarbonyl)benzene-1-carbodithioate" had its charge on the other group. "Benzyl(ethyl)carbamodithioate", with two groups in one word, is the ion; it was read as an ester. "(Ethane-1,2-diyl)bis(methylcarbamodithioate)" was read as a compound of butane. "Disodium 4-carboxylatopiperidine-1-carbodithioate" was not read.
- An ion with a ring as a group on its chain: "3-phenyl-2-sulfanylpropanoate" was read as the phenyl ester of another acid, and so was "4-phenyl-3-nitrobenzoate".
- "Methyl 2-hydroxypyridine-4-carbodithioate" and "O-ethyl carbonodithioate" were not read.
- A letter without a number no longer goes to a double bond that the name calls open: in "methyl (E)-N-methoxy-4-[(1Ξ)-prop-1-en-1-yl]benzene-1-carboximidate" the E was drawn on the propenyl group.
- Salts of complex ions with any counter-ion, and with two kinds of them, and older names of complexes: "potassium argentocyanide", "potassium chloroplatinite", "silver diamine fluoride".
- Compounds of cyclopentadienyl rings by their everyday names: "zirconocene dimethyl", "bis(cyclopentadienyl)titanium(IV) dichloride", "cyclopentadienyltitanium trichloride", "1,1-dimethyl[1]silaferrocenophane", "bis(ethylcyclopentadienyl)iron". "Bis(η⁵-cyclopentadienyl)iron(II)" and its kin, with an oxidation number beside the rings, were read as ions.
- Alkoxides and phenoxides: "titanium isopropoxide", "tetrabutyl titanate", "aluminium tri-sec-butoxide", "vanadium(V) oxytriisopropoxide", "sodium 4-nitrophenoxide", "potassium trimethylsiloxide".
- Salts of thiols with the sulfur atom on silicon: "sodium trimethylsilanethiolate".
- Sulfenyl and selenenyl compounds: "2-nitrobenzenesulfenyl chloride", "N-cyclohexyl-2-benzothiazolesulfenamide", "methyl benzenesulfenate", "phenylselenyl chloride", "N-phenylselenophthalimide".
- Esters of a diol and of glycerol by their older names: "ethylene bis(methyl fumarate)", "ethylene glycol monomethyl ether acrylate", "1,2-dipalmitoyl-sn-glycerol", "glycerol 1,3-dipalmitate 2-oleate", and index names such as "Acetic acid, 1,2-ethanediyl ester".
- "Ethylmethyl carbonate", "ethylmethylcarbamic chloride", "ethylmethylnitramine" and "zinc ethylphenyldithiocarbamate" have two groups. They were read with a propyl or phenylethyl group. "Methylethylketone" and "methylisobutylketone" were not read.
- Silazanes and siloxanes without all their numbers: "heptamethyldisilazane", "octamethylcyclotetrasilazane", "1,1,3,3-tetramethyl-1,3-disiloxanediol". The ring compounds were read with one methyl group at an open place.
- "Thiodicarbonic dichloride" has its sulfur atom between the two halves. "Diferrocenyl" and "biferrocenyl" are the joined compound.
- A name with a number far too large, such as "spiro[3.4294967296]heptane", filled the whole memory of the computer. Formula refuses such numbers at once. "2-Imido-31-thiodicarbonic diamide" and a structure code with an endless hydrogen count caused an internal error.
- A bare "succinoyl", "glutaroyl" or "sebacoyl" is not read any more. It was read with one of its two bonds lost.
- Other everyday names: "ammonium hexafluorophosphate(1-)", "allophanoyl chloride", "isothiosemicarbazide", "N-methylthioglycolamide", "potassium citrate monobasic", "acetic acid, sodium salt (2:1)", "trolnitrate", "adefovir dipivoxil", "TTC formazan", "dtbpf", "m-xylylenediamine".

In the other languages the salts of complex ions, the aluminates and esters with two unlike acids have names. An ester name that leaves open which group is where, or a salt with a charge missing, is no longer given; the English name stands there instead. In Russian, esters of a diol with two like acids have the form "(этан-1,2-диил)бис(хлорацетат)", and the ion of two carbamic acids has letters, "N,N′-(этан-1,2-диил)бис(карбамодитиоат)", because without them the name is that of the ester. Complex salts are "хлорид гексаамминкобальта(III)", "тетрахлоридоплатинат(II) калия".

Esters of nitrous acid have names in all languages, and those of nitric acid in Japanese, Korean and Chinese too: "Ethylnitrit", "nitrite d’éthyle", "硝酸エチル". New in Russian are "бензолкарботиовая O-кислота", "этанимидотиовая кислота", "этанселеноамид", "2-сульфинатоэтан-1-сульфонат" and "4-[(Ξ)-карбамогидразоноил]бензойная кислота"; these compounds had English names there.

Of 71,560 compounds in the test collection, 291 have another English name than in 0.0.216.

## 0.0.216

One more correction of spelling in Russian names. English names and drawings are as in 0.0.214.

- In an ester of two like acids, a group without brackets has a hyphen before the group between the acids: "дибутил-октан-1,8-диилбис(этенилфосфонат)". Without it the name looked like that of an octane with two butyl groups. A bracket parts the two by itself, so "бис(2-метилпропил)этан-1,2-диилбис(этенилфосфонат)" stays one word. Name to Structure takes the name with the hyphen and without it.
- Of 71,560 compounds in the test collection, 23 have another Russian name than in 0.0.215.

## 0.0.215

Two corrections of spelling in Russian names. English names and drawings are as in 0.0.214.

- "Гидро" in the name of an acid ester or an acid salt has no space before the bracket that follows: "гидро(2-карбоксиэтил)фосфонат натрия", "этилгидро(4-хлорфенил)фосфонат". Before a word without a bracket it keeps its hyphen, as in "этилгидро-фенилфосфонат".
- An ester of two like acids with one group between them is written as one word: "бис(2-метилпропил)этан-1,2-диилбис(этенилфосфонат)" instead of "бис(2-метилпропил)-(этан-1,2-диил)-бис(этенилфосфонат)".
- Name to Structure takes the new spelling and the old one. "Тетраэтилэтан-1,2-диилбис(фосфат)" is read as the ester that it names, no longer as an ion.
- Of 71,560 compounds in the test collection, 110 have another Russian name than before, all of these two kinds, and all are read back as the same compound.

## 0.0.214

The letters of di- and triphosphates and of bisphosphonates no longer lie on each other, "monoethyl phosphate" is read as the acid that it is, and "butoxyethanol" and "thiophosphoryl chloride" as the compounds that are sold under these names. The numbers in brackets are the rules in the IUPAC recommendations of 2008 on structure diagrams.

- A row of acid centres is drawn as one straight line, with the double bonds above it and the other groups below: diphosphoric acid, ATP, NAD⁺, the diphosphates of terpenes. In the zigzag chain drawn before, the OH groups of neighbouring phosphorus atoms lay on each other (GR-3.2, GR-4.3). So are rows with arsenic, mixed rows with sulfur, and disilicic acid. Siloxanes and the anhydrides of sulfonic acids keep their zigzag, and so does a row whose large groups have more room on it.
- Where letters would still meet, as in bisphosphonates or where a trifluoromethyl group stands beside an OH group, the groups at the end take other places about their atom. Two phosphonic acid groups on one atom are drawn as mirror images of each other. Of 10,000 acids made up for a test, 796 had letters on each other before and 41 have now.
- Clean Up keeps such a row straight. A chain that you drew as a zigzag keeps its angles.
- Clean Up no longer changes the compound. It made a large ring round, and with that turned every E double bond in it into Z, as in "(7E)-1-oxacyclododec-7-en-2-one"; in a crowded place it could turn over a double bond of a chain. The groups on a double bond now keep their sides, and a ring with an E double bond gets even bonds and angles all the same.
- Clean Up makes a zigzag of a chain that was drawn in one line. It left such a chain straight. A double bond drawn in one line with its groups says neither E nor Z, and it says so afterwards with a wavy bond.

Name to Structure:

- "Mono" before the group of an ester says that the acid keeps its other hydrogen atoms. "Monoethyl phosphate", "monobutyl methylphosphonate" and "monobutyl phosphite" were read as ions, and "monododecyl sulfate", "monoethyl carbonate" and "mono-tert-butyl succinate" were not read. "Phosphoric acid dibutyl ester" was read as an ion too; "sulfuric acid monomethyl ester" and "malonic acid monoethyl ester" were not read.
- "Mono" is left out where it says nothing that the name does not say without it: "monochloroacetic acid", "monoethanolamine", "monomethylhydrazine", "monomethylaniline", "monoethylene glycol", "sodium monofluorophosphate".
- "Ethylsulfuric acid" and "laurylsulfuric acid" are half esters of sulfuric acid. "Monomethyl arsonate" is methylarsonate, with the group on arsenic.
- A butoxy, carboxy, sulfo, isocyanato or like group that has no number is at the end of its chain, as everyday names mean it: "butoxyethanol", "tris(butoxyethyl) phosphate", "isocyanatoethyl methacrylate", "sulfopropyl methacrylate", "tris(carboxyethyl)phosphine", "morpholinoethanesulfonic acid". It was put on the first carbon atom, which is another compound. The same goes for each unit of a row: "butoxyethoxyethanol", "aminoethoxyethanol". "Methoxypropanol" and "methoxypropyl acetate" are the solvents of these names, 1-methoxypropan-2-ol and its acetate.
- More everyday names: "butyl cellosolve", "butyl carbitol", "PGMEA", "MEM chloride", "isopropanolamine", "thioglycerol", "monolaurin", "monoolein", "monobenzone", "perphthalic acid"; and phosphates of sugars, "glucose 1-phosphate", "fructose 2,6-bisphosphate", "trehalose 6-phosphate", "glycerol-3-phosphate", "inositol trisphosphate".
- The number of a chain may stand before its whole name where the group fills its word or its brackets: "2-butyl acetate", "1-methoxy-2-propyl acetate", "tris(1-chloro-2-propyl) phosphate", "4-(2-propyl)phenol". So may the number of a ring: "tris(1-aziridinyl)phosphine oxide", "N-(3-oxetanyl)acetamide", "4-(5-tetrazolyl)phenol".
- Compounds with one phosphorus atom under the names that drawing programs give them: "1,1-diphenylphosphanamine", "1,1,1-triphenyl-N-tosyl-λ⁵-phosphanimine", "diphenylphosphanol"; and amides in one word, "P,P-diphenylphosphinamide", "hexaethylphosphoramide".
- Reagents: "thiophosphoryl chloride" is PSCl₃, and was read as an acid with one chlorine atom. "Chlorodiethylphosphite" had its chlorine atom on oxygen, "diethylphosphoryl cyanide" its ethyl groups on phosphorus. "Triphenylphosphine dibromide", "phenylphosphonyl dichloride", "diphenyl phosphoryl azide", "thionyl bromide", "sulfuryl fluoride", "potassium bifluoride" and others were not read.
- The hydrogen of an acid salt or half ester written together with the ion's name: "potassium hydrogenphthalate", "methyl hydrogensulfate". Imines named after their aldehydes: "N-phenylbenzaldimine", "N-benzylsalicylaldimine".
- "N-butyl-P-methylphosphonamidate" and "N-butyl-N-ethylcarbamate" have the butyl group on nitrogen. They were read as butyl esters, the letter taken for the "n" of a straight chain.
- A metal that has one charge only keeps it. "Aluminium tris(ethyl phosphate)" was read with a charge of 6 on aluminium, and is the salt of the half ester now. "Calcium tris(chloroacetate)" is no longer read.
- "Ribose 5'-phosphate" is read. A sugar's name with a prime or a Greek letter before "-phosphate" or "-sulfate" stopped the program in versions 0.0.184 to 0.0.209, and was not understood after that. A few names with a sign such as "β" in an unusual place stopped it as well.

In Russian the same names are read: "этилсерная кислота", "монометиланилин", "моно(2-этилгексил)фталат", "метоксипропанол", "целлозольвацетат", "1-метокси-2-пропилацетат", "глюкозо-6-фосфат", "изопропаноламин", "тиоглицерин", "монолаурин", "надфталевая кислота", "тиофосфорилхлорид".

## 0.0.213

Acids with two or more atoms of phosphorus, sulfur, arsenic, boron or silicon, compounds with several like acid groups, phosphine oxides, phosphine imides and ylides have the names that the rules give them. The numbers in brackets are the sections of the IUPAC recommendations of 2013.

- Acids with two or more such atoms in a row are parents of their own, and so are their esters, ions, halides and amides: "ethyl trihydrogen diphosphate", which was "{[hydroxy(phosphonooxy)phosphoryl]oxy}ethane", "O¹,O⁵-diethyl trihydrogen triphosphate", "N-methylamidodiphosphoric acid", "tetraethyl hypodiphosphate", "diethyl 2-thiodisulfate", "hexamethyl disilicate" (P-67.2.1). Some of them had no name: "2-imidodiphosphoric acid", "diphosphoric tetrachloride".
- A labelled atom or a stereocentre in such a row has its number: "ethyl trihydrogen (3-³²P)diphosphate", "O¹-ethyl tetrahydrogen (1R)-1-thiotriphosphate" (P-82.2, P-93.2.4). A ring bound by its nitrogen atom is a group on the acid: "di(morpholin-4-yl)diphosphonic acid" (P-67.1.2.4.2).
- Beside a group that comes first, such an acid is a prefix that says all its places: "3-[(1,3,3-trihydroxy-1,3-dioxo-1λ⁵,3λ⁵-diphosphoxan-1-yl)oxy]propanoic acid" (P-67.2.6).
- Unlike acids joined to each other, and their anhydrides with carbon acids: "ethyl hydrogen {[hydroxy(methoxy)boranyl]oxy}phosphonate", "boric propanoic trianhydride" (P-65.7, P-67.3).
- The acyl groups of these acids say what they hold: "3-[methoxy(methylphosphonoyl)]propanoic acid", "3-[methoxy(N,N-dimethylphosphoramidoyl)]propanoic acid" (P-67.1.4).
- Phosphine oxides and sulfides stand in the class of the ketones, before alcohols, thiols, amines and imines: "(aminomethyl)di(methyl)-λ⁵-phosphanone", which was "1-(dimethylphosphinoyl)methanamine", "(4-hydroxyphenyl)di(methyl)-λ⁵-phosphanone" (P-41, P-64.4).
- Several like acid groups on one middle group are counted: "tetraethyl (1-hydroxyethane-1,1-diyl)bis(phosphonate)", "propane-1,2,3-triyl tris(dihydrogen phosphate)", "(1,4-phenylene)bis(dimethyl-λ⁵-phosphanone)", "tetramethyl N,N′-(ethane-1,2-diyl)bis(N-methylphosphoramidate)" (P-15.3, P-51.3). The middle group may be an acyl group or hold a keto, nitro, azido or diazo group: "tetramethyl butanedioylbis(phosphonate)", "1,1′-(diazomethylene)bis(4-methylbenzene)". Esters of two like ring acids follow their acids: "diethyl 1,1′-(ethane-1,2-diyl)bis(1H-pyrazole-4-carboxylate)".
- What is counted in such a name must be the senior parent. "Bis(4-hydroxyphenyl)methanone" was "4,4′-carbonyldiphenol", "N¹-(2-aminoethyl)ethane-1,2-diamine" was "2,2′-azanediyldi(ethan-1-amine)", and "N¹-(4-aminophenyl)benzene-1,4-diamine" was "4,4′-azanediyldianiline" (P-45.1.1, P-62.2.4.1.3). The former names are read.
- Phosphine imides are named as imines, also in pairs: "N,N′-(propane-1,3-diyl)bis(P,P,P-trimethyl-λ⁵-phosphanimine)", "P,P′-methylenebis(P,P-diethyl-N-methyl-λ⁵-phosphanimine)", and so are those of arsenic and antimony: "As,As,As,N-tetramethyl-λ⁵-arsanimine" (P-74.2.1.2). On a urea they are a group: "N-(triethyl-λ⁵-phosphanylidene)urea".
- An ylide of phosphorus, arsenic or antimony has the name of the form with charges, whichever way it is drawn: "2-(triethylphosphaniumyl)propan-2-ide" (P-74.2.1.1). An ylide of sulfur is named as it is drawn, "ethylidenedi(methyl)-λ⁴-sulfane" or "1-(dimethylsulfaniumyl)ethan-1-ide" (P-68.4.3.1). The two drawings of an ylide count as one compound. Ylides with the atom in a ring have names: "(1-methylphospholan-1-ium-1-yl)methanide". So have those with oxygen on sulfur, and their cations: "dimethyl(methylidene)-λ⁶-sulfanone", "trimethyl(oxo)-λ⁴-sulfanium iodide" (P-73.8.2).
- Cations with oxygen, sulfur or nitrogen on the charged atom, which had no name: "[(1H-benzotriazol-1-yl)oxy]tris(dimethylamino)phosphanium hexafluorophosphate", "tris(dimethylamino)sulfanium" (P-73.1).
- Compounds with an SF₅ group and no senior one are named as sulfanes: "pentafluoro(4-methylphenyl)-λ⁶-sulfane", "(1,3-phenylene)bis(pentafluoro-λ⁶-sulfane)" (P-41). Beside a senior group it is a prefix as before: "4-(pentafluoro-λ⁶-sulfanyl)aniline".
- Silyl groups end an ester's name as carbon groups do: "trimethylsilyl trifluoromethanesulfonate", which was "trimethyl[(trifluoromethanesulfonyl)oxy]silane", "tetraethyl dimethylsilanediyl bis(phosphate)", "tris(trimethylsilyl) borate", which had no name (P-65.6.3).
- The acids of arsenic and antimony have the words of the rules: "arsoric acid", "arsorous acid", "trisodium arsorate", "triethyl arsorite", which was "triethoxyarsane", "trimethyl stiborite" (P-67.1.1). The older words, "arsenic acid" and "triethyl arsenite", are read.
- Salts of the esters of phosphorous acid: "sodium diethyl phosphite", which was "sodium {[ethoxy(oxido)phosphanyl]oxy}ethane".
- Esters of phosphinic, cyanatophosphoric and like acids: "propan-2-yl phosphinate", "diethyl phosphorocyanatidate", which was "cyano diethyl phosphate" (P-67.1.2.4). Amides with a hydroxy or silyl group on nitrogen: "P,P-diethyl-N-hydroxyphosphinic amide".
- A hydroxylamine or an oxime on phosphorus is a prefix, not an alcohol's group: "(aminooxy)di(ethyl)-λ⁵-phosphanone", "diethyl [(cyclopentylideneamino)oxy]phosphonate" (P-68.3.1.1.1.2).
- "(Trimethylsilyl)methanide" was named "tetramethylsilanide", with the charge on the wrong atom.
- Two amides of a phosphorus acid that a middle group joins have their brackets: "N,N′-(propane-1,3-diyl)bis(P,P-dimethylphosphinous amide)". The name was misspelt before.
- An ion with its charge on an acid of phosphorus, arsenic, antimony, boron or sulfur is named on that acid, whatever stands beside it: "sodium (2-carboxyethyl)(methyl)phosphinate", which was "sodium 3-[methyl(oxido)phosphoryl]propanoic acid". In an inner salt the cation is a group: "methyl 2-(pyridin-1-ium-1-yl)ethyl phosphate", which was "1-(2-{[methoxy(oxido)phosphoryl]oxy}ethyl)pyridin-1-ium" (P-41, P-74.1.3). The ion alone has a name as well: "hydrogen ethylboronate", "N-ethylphosphoramidate".
- Of several acids in a salt the one with the charge names it, and "hydrogen" counts the hydrogen atoms of that one alone: "sodium 2-boronoethyl hydrogen phosphate", which was "sodium trihydrogen [2-(phosphonooxy)ethyl]boronate", "disodium 2-(phosphonooxy)ethyl phosphate", "sodium ethyl (2-arsonoethyl)phosphonate", "potassium methyl[2-(sulfooxy)ethyl]phosphinate" (P-41, P-65.6.2.3).
- Two unlike places on a compound with two phosphate or sulfate groups: one of them ends the name, "tetrasodium 4-[(phosphonatooxy)methyl]phenyl phosphate", which was "tetrasodium 1-(phosphonatooxy)-4-[(phosphonatooxy)methyl]benzene", "4-[(sulfooxy)methyl]phenyl hydrogen sulfate" (P-41).
- The ions of phosphorous acid are phosphites, "sodium dihydrogen phosphite", "trisodium phosphite", and that of thiosulfuric acid is a thiosulfate, "ammonium hydrogen thiosulfate".
- Acid salts and half esters of thio acids say which atom has the hydrogen: "sodium S-hydrogen propylphosphonothioate", "O-ethyl O-(4-nitrophenyl) hydrogen phosphorothioate" (P-67.1.3). The ion of phenylphosphonothious acid is "phenylphosphonothioite"; the ending was misspelt before.
- Organic esters of thiosulfuric acid are sulfurothioates: "sodium S-benzyl sulfurothioate", which was "sodium 2-benzyl-1-oxido-1,1-dioxo-1λ⁶-disulfane" (P-67.1.2.4.1.1).
- A wedge at a phosphorus atom that has both =O and OH, as databases draw nucleotides, no longer spoils the name of a di- or triphosphate.
- Two like radicals or ions on one middle group say where they are joined to it: "2,2′-(1,4-phenylene)diethyl", "4,4′-oxydiphenyl", "[1¹,2¹:2⁴,3¹-terphenyl]-1⁴,3⁴-diyl", as in "2,2′-(1,3-phenylene)di(propan-2-ylium)" (P-71.4, P-73.5.1). "(1,4-Phenylene)diphenyl" had stood for two different compounds. The radicals of silane and hydrazine are "silyl" and "hydrazinyl" (P-71.2.1).
- A double bond of unstated configuration lost its "Ξ" where a crowded drawing put a group in one line with it. The name depended on how the compound was drawn.
- A carboxyphenyl group on mercury or another metal has its right name: "(2-carboxyphenyl)chloridomercury(II)", which was "[2-(4-carboxyphenyl)]chloridomercury(II)".

Name to Structure:

- All these names are read, and the older ones: "tetraethyl pyrophosphate", "O,O,O′,O′-tetraethyl dithiopyrophosphate", "tetraethyl methylenediphosphonate", "1-hydroxyethylidene-1,1-diphosphonic acid", "ethylenediaminetetrakis(methylenephosphonic acid)", "resorcinol bis(diphenyl phosphate)", "diphenylphosphinic anhydride", "benzene-1,4-diboronic acid", "imidodiphosphoric acid".
- The usual names of about 230 more compounds, most of them with phosphorus or arsenic, in English and most of them in Russian too. Compounds of the living cell: "phosphoenolpyruvate", "dihydroxyacetone phosphate", "3-phosphoglyceric acid", "phosphocreatine", "phytic acid", "pyridoxal phosphate", "thiamine pyrophosphate", "cyclic AMP", "ADP", "NADH", "FAD", "coenzyme A", "acetyl-CoA", "arsenobetaine". Medicines: "alendronic acid", "zoledronic acid", "fosfomycin", "ifosfamide", "tenofovir", "sofosbuvir", "miltefosine". Pesticides: "chlorpyrifos", "diazinon", "dimethoate", "glufosinate". Ligands: "XPhos", "SPhos", "RuPhos", "Xantphos", "BrettPhos".
- Esters, oxides and salts whose words are written as one: "triethylphosphonoacetate", "tetraethylorthosilicate", "sodium dodecylsulfate", "triphenylphosphineoxide". "Dimethylmethylphosphonate" and "diethylvinylphosphonate" were read as other compounds.
- The older words for the groups of cations: "3-dimethylsulfoniopropanoate", "(trimethylarsonio)acetate", "2-(phenyliodonio)benzoate". Older names of cations and imides: "trimethylsulfoxonium iodide", "triphenylphosphine imide", "N-phenyltriphenylphosphinimine".
- Older names of ylides: "benzylidenetriphenylphosphorane", "(ethoxycarbonylmethylene)triphenylphosphorane", "triphenylphosphonium methylide", "dimethylsulfoxonium methylide", "hexaphenylcarbodiphosphorane".
- Two like units joined by "ethylene", "methylene", "hexamethylene", "p-phenylene" and other older words: "N,N'-ethylenebis(stearamide)", "p-phenylenediisocyanate". Without a number, "methylenebisacrylamide" and "ethylenedianiline" are joined at nitrogen, and "ethylenediacetate" is the ester of the diol. Where a ring has several possible places, as in "ethylenebispiperidine", the name is not read any more; the place was guessed before.
- Index names of salts, esters and partial esters: "Phosphonic acid, P-methyl-, sodium salt (1:2)", "Phosphoric acid, 4-nitrophenyl ester", "Glycine, ethyl ester, hydrochloride", "Phosphoric acid, sodium salt, hydrate (1:2:7)", "Acetic acid, calcium salt (2:1)", "Phosphoric acid, diethyl ester, calcium salt (2:1)", "1,2,4,5-Benzenetetracarboxylic acid, 1,4-dimethyl ester", "Benzoic acid, 2,2'-dithiobis-, dimethyl ester", "2-Butenedioic acid (2Z)-, 1,4-dibutyl ester". "Phosphoric acid, 2,2-dichloroethenyl dimethyl ester" was read with the chlorine atoms in other places. Those of inorganic acids and of metals with two or three charges are read as well: "Nitric acid, calcium salt (2:1)", "Phosphoric acid, monophenyl ester, disodium salt", "Acetic acid, zinc salt, dihydrate", "L-Arginine, monohydrochloride".
- Esters of a diol with one acid group, which close a ring, by the diol's older word: "ethylene sulfite", "propylene sulfate", "methyl ethylene phosphate", "o-phenylene phosphorochloridate".
- Salts by the number of their metal ions: "disodium phosphate", "sodium phosphate, dibasic", "potassium phosphate monobasic", "dicalcium phosphate", "monocalcium phosphate monohydrate". Acid salts under their older name: "potassium acid phthalate", "sodium acid sulfate". "Disodium ethane-1,2-diyl bis(sulfate)" was not read.
- "p-" and "p,p'-" before a group are places on its ring: "p-chlorophenylphosphinic acid" was read with the chlorine atom on phosphorus, and "p,p'-methylenedianiline" was not read. The capital letter, as in "P,P'-methylenebis(phosphonic acid)", is the atom.
- Nucleotides by their abbreviations, with their analogues and labels: "ATP", "dCTP", "ATPγS", "AMP-PNP", "[γ-32P]ATP", "(Rp)-adenosine 5'-O-(1-thiotriphosphate)".
- Long unsaturated chains with the number in front: "9-octadecenoic acid", "(Z,Z)-9,12-octadecadienoic acid", "5,8,11,14,17-eicosapentaenoic acid", "9-octadecenamide".
- Double bonds whose letters or words have no numbers of their own: "ethyl (E,Z)-2,4-decadienoate", "trans,cis-2,6-nonadienal", "cis-9,trans-11-octadecadienoic acid", "all-cis-5,8,11,14-eicosatetraenoic acid". They were drawn without a configuration, or not read.
- "Quinolizin-5-ium-3-carboxylate" and other names with a cation at the joint of two rings were read with the double bonds in wrong places.
- "Methyl(phenyl)phosphinate" and "methyl(phenyl)phosphinothioate", with two groups in one word, are the ions; they were read as esters.
- An index name that begins with a letter such as "ß" by mistake and leaves its brackets open stopped the program in versions 0.0.199 to 0.0.209.
- Names that leave the numbers out because every free place has the same group: "tetramethyl[2,2′-bipyrimidine]-5,5′-dicarboxylic acid", "hexafluoro-2,2'-bipyrimidine". Formula asked for the missing places.
- Reagents: "BOP reagent", "PyBOP", "PyAOP", "PyBrOP", "Bestmann ylide", "Corey-Chaykovsky reagent", "BOP-Cl".
- Acids with their groups on nitrogen: "o-phenylenediaminetetraacetic acid", "N-benzyliminodiacetic acid", and "tetraacetylethylenediamine", which was read with the acetyl groups on carbon. Their anhydrides: "N-methyliminodiacetic anhydride", "EDTA dianhydride".
- "2-Propenethiol", "2-propenesulfonic acid" and their kin are the allyl compounds, with the 2 for the double bond. They were read with the sulfur atom on carbon 2.
- Older names of acids of sulfur, arsenic and boron and of borates: "methyl methanethiosulfonate", "sodium diethyl sulfosuccinate", "4-aminobenzenearsonic acid", "disodium methanearsonate", "1-butaneboronic acid", "potassium phenyltrifluoroborate", "sodium tetrakis(4-fluorophenyl)borate".
- Fungicides and other everyday names: "maneb", "zineb", "ziram", "nabam", "fosetyl-aluminium", "sodium trimetaphosphate", "1,3-butylene glycol", "trimethylene carbonate", "dibenzoyl-L-tartaric acid".

In Russian several like acids and the esters of di- and triphosphoric acid are written and read: "метиленбис(фосфоновая кислота)", "этилтригидродифосфат", "тетраэтил метиленбис(фосфонат)". "Диэтилгидрофосфит" and "метил(фенил)фосфинат", which is the ion, are read, and so are "гидрофосфат динатрия", "фосфат тринатрия" and half esters such as "метил гидросукцинат".

## 0.0.212

The compound names are those of 0.0.211. More of their letters are in italics, as the IUPAC recommendations print them, in the side panel and in names put into a drawing.

- All stereodescriptors: "(3R,3″R)-", "(3aR,3′aR,8aS,8′aS)-", "[3(3′)E]-", "(1³ᵃR,1⁴S)-". Only those with simple numbers, "(2R,3S)-", were in italics before.
- The "H" of indicated hydrogen behind such numbers: "8′aH", "2¹H".
- "C", "As", "Sb", "Si" and "Ge" where they say which atom holds a group: "4-(C-hydroxycarbonimidoyl)benzoic acid". "N", "O", "S" and "P" were in italics already.

## 0.0.211

Two or more like rings joined to each other are now named together when one of them holds more hydrogen than the other. The numbers in brackets are the sections of the IUPAC recommendations of 2013.

- The parent is the fully unsaturated pair, and "hydro" prefixes say the rest: "1,2,3,4,5,6-hexahydro-2,2′-bipyridine", which was "2-(piperidin-2-yl)pyridine", "2,3,4,5-tetrahydro-1,1′-biphenyl", "5,6-dihydro[1,1′-biphenyl]-3(4H)-one", "3′-hydroxy-1′,3′-dihydro-1H,2′H-[3,3′-biindol]-2′-one" (P-31.2.3.3.5, P-54.3, P-54.4.3).
- Carbon rings without a benzene ring among them take their double bonds as endings: "[1,1′-bi(cyclohexane)]-1,1′-diene", "[1,1′-bi(cyclopentan)]-1′-en-2-ol" (P-31.1.7). A benzene ring with one cyclohexane ring is still "cyclohexylbenzene" (P-31.2.3.3.5.1).
- Rows of three rings and more: "1⁴-fluoro-2¹,2²,2³,2⁴,2⁵,2⁶-hexahydro-1¹,2¹:2⁴,3¹-terphenyl", "[1¹,2¹:2³,3¹-terphenyl]-2²,2⁵-dione", and rings that a double bond joins: "[3(3′)E]-5-methyl[3,3′-biindolylidene]-2,2′(1H,1′H)-dione" (P-28.2.2, P-28.3).
- An oxide of one ring nitrogen in such a pair is named by its class: "3-methyl-2,2′-bipyridine 1-oxide" (P-62.5).
- The λ marks of a sulfoxide or a sulfone stand in front of the pair: "[1λ⁶,1′λ⁶-2,2′-bi-1,3-dithiole]-1,1,1′,1′(2H,2′H)-tetrone". One of them stood within the name before.
- Where a middle group joins two such pairs, the numbers of the second pair have two primes more: "4,4″-oxybis(1,1′-biphenyl)", "(3R,3″R)-1,1″-(ethane-1,2-diyl)bis(1,2,3,4,5,6-hexahydro-3,3′-bipyridine)" (P-16.9.4). The older form, "4,4′-oxybis(1,1′-biphenyl)", is still read.
- The name no longer depends on which of the two ways an aromatic ring is drawn in. Some spiro compounds had higher numbers in one of them.
- Long rows of unlike rings that hold a sulfone, a phosphane oxide or a sulfonium atom have the phane name that other such rows have (P-52.2.5.1).
- Esters with two different alcohols on a pair of rings or on a spiro compound have both in front: "1′-tert-butyl 5-ethyl 3′,4′,5′,6′-tetrahydro[2,4′-bipyridine]-1′,5(2′H)-dicarboxylate" (P-65.6.3.2.1). The second one was a prefix before.

Name to Structure:

- All these names are read, and the older ways to write such pairs: "5-chloro-[2,3′]bipyridinyl", "4-[1,4′]bipiperidinyl-1′-yl-6-chloroquinazoline", "4,4′-bipyridyl 1,1′-dioxide", "bicyclohexylidene", "2,2′-bi(indane-1,3-dione)", "3,3′-bi(pyridin-2-one)", "7,7′-dihydroxy-3,3′-bicoumarin", "Δ2,2′-bi-1,3-dithiole".
- Pairs whose numbers or brackets were left out: "N-methylbiphenyl-4-amine", "4-biphenylyl acetate", "[2,2′-bithiophen]-5-ylboronic acid", "2′-dicyclohexylphosphino-2,6-dimethoxybiphenyl", "(2-biphenyl)di-tert-butylphosphine", "decafluorobiphenyl", "2,2′-dipyridylamine".
- The parent first, as in an index: "[1,1′-Biphenyl]-4-carboxylic acid, 4′-chloro-, methyl ester".
- Two pairs on a middle group, joined at the second ring of each: "6′,6‴-(ethane-1,2-diyl)bis(6-methyl-2,2′-bipyridine)" was read as another compound, and "4′,4⁗-(1,4-phenylene)bis(2,2′:6′,2″-terpyridine)" was not read.
- A straight double quote stands for a double prime: "2,2':6',2"-terpyridine".
- Ligands such as "(3aR,3′aR,8aS,8′aS)-2,2′-methylenebis(8,8a-dihydro-3aH-indeno[1,2-d]oxazole)" keep their configuration. More names of bisphenols are read: "4,4′-(1-methylpropylidene)bisphenol", "4,4′-(9H-fluoren-9-ylidene)bisphenol".
- Usual names of such compounds: "isoindigo", "indirubin", "anatabine", "diphenic acid", "ellagic acid", "honokiol", "dicoumarol", "bathocuproine", "bicinchoninic acid", "diphenoquinone", "ethyl viologen", in English and in Russian.
- Rings whose own name says that they hold hydrogen keep it. "3,3′-Biindoline", "2,2′-bichromane", "1,1′-biindane", "4,4′-bi-4H-pyran" and "2,2′-bi-2-oxazoline" were read as other compounds, with double bonds they don't have.
- "Phenylethanone", "(4-chlorophenyl)ethanone" and "(4-fluorophenyl)propan-1-one" are read as the ketones; they gave aldehydes. "s-Triazine", "as-triazine" and "s-tetrazine" are read.
- The λ mark of a ring stays with it when a like ring stands in front: "3-(2,5-dihydrothiophen-3-yl)-1λ⁶-thiolane-1,1-dione".
- A charged nitrogen atom with four single bonds may stand where two rings meet: "1-methyl-1′H-[1,4′-biindol]-1-ium", "4H-quinolizin-5-ium".
- An isotope is read in front of rings such as 1,3-oxazinane and 1,4-dithiane: "(2-¹³C)-1,3-oxazinane". These compounds have names now, which they had not.
- A mistyped name of such a pair is given up in a second or two. Some held the window for 20 seconds.

SMILES with an aromatic tellurium atom, "c1cc[te]c1", can be opened.

The other languages write these names too: "1,2,3,4,5,6-гексагидро-2,2′-бипиридин", "[1,1′-Bi(cyclohexan)]-1,1′-dien". In Russian the hydrogen of an acid ester is written in one word with its alcohol, "этилгидро (4-хлорфенил)фосфонат"; the form with a hyphen is read as before.

## 0.0.210

A batch of small corrections to names, found by going through the IUPAC recommendations of 2013 chapter by chapter. The numbers in brackets are their sections.

- Small acids and hydrocarbons have the names the recommendations keep for them, and so have their derivatives: "acetylene", "propyne", "oxalic acid", "oxamide", "ethyl oxamate", "oxalohydrazide", "formic anhydride" (P-65.1.1.1), "sulfamic acid", "benzyl sulfamate" (P-67.1.2.4.1.1). Chalcone keeps its name with groups on it, "4′-chlorochalcone" (P-64.2.1.1).
- Esters of thiocyanic acid and its relatives are named as esters whatever group they carry: "1H-indol-3-yl thiocyanate", "ethane-1,2-diyl bis(thiocyanate)" (P-65.6.3.3.7.2). So are peroxy esters, "tert-butyl benzenecarboperoxoate", "OO-tert-butyl O-ethyl carbonoperoxoate", "diethyl 2-peroxydicarbonate", and compounds of silicon and tin such as "tetraethyl silicate" and "diethylstannanediyl diacetate".
- Hydrazides of sulfonic, thio and phosphorus acids have names of their own: "4-methylbenzene-1-sulfonohydrazide", "3-methylbutanethiohydrazide", "diethyl phosphorohydrazidate" (P-66.3, P-67.1.2.6.1). Two amidines or hydrazides in one compound are named together, with numbers on their nitrogen atoms: "N′¹,N′⁴-dihydroxybenzene-1,4-dicarboximidamide" (P-66.4.1.4.1).
- Iodine with three or five bonds is the parent of its compounds: "bis(acetyloxy)(phenyl)-λ³-iodane" (P-68.5.1). Groups of a halogen with oxygen have names, "iodosylbenzene", "chlorylbenzene", and so have the amides of halogen acids, "butylhypochlorous amide" (P-68.5.3).
- Ions of alcohols, hydroxylamines, ureas, guanidines and imines: "methoxide", "diethylaminoxide", "S-ethylthiouronium bromide", "O-ethyl-N,N,N′,N′-tetramethyluronium", "N-ethyl-N,4-dimethylcyclohexan-1-iminium" (P-72.2.2.2.2, P-73.1.2.1).
- Bridges over a benzene ring joined to a larger ring with a heteroatom: "1,2,3,4,5,6-hexahydro-3,6-methano-1-benzazocine" (P-25.4). A bridge may have several parts, "1,2,3,4-tetrahydro-1,4-(epoxymethano)naphthalene", and so the skeleton of morphine has such a name too.
- The prefixes of a fused ring stand in alphabetical order (P-25.3.4.1.1), and the hydrogen a ring needs is named at the lowest place where the ring can have it, "octahydro-2H-quinolizine" (P-31.1.4.2). A triple bond in a bicycle gets the lowest number too, "bicyclo[2.2.2]oct-2-yne".
- Numbers that say nothing are left out: "bis(4-methylphenyl)ethanedione", "bromobutanedioic acid" (P-14.3.4).
- An acyl group on the nitrogen atom of a pyrazole or a similar ring makes a ketone, "1-(1H-pyrazol-1-yl)ethan-1-one" (P-64.3).
- Like rings with nitrogen on one phosphorus, silicon or boron atom are named together, "3,3′,3″-phosphanetriyltripyridine", "2,2′-(methylphosphanediyl)dipyridine" (P-41, P-51.3.1).
- Morpholine with selenium or tellurium in place of oxygen keeps its name, "4-methylselenomorpholine" (P-22.2.1), and hydrazine with a cyano group is "cyanohydrazide", "N′-methylcyanohydrazide" (P-66.3.1.2.1).

Name to Structure:

- All these names are read, and more than 200 older ones: "hexamethylphosphoric acid triamide", "N,N′-dibenzyldithiooxamide", "N-succinimidyl 4-iodobenzoate", "O-(benzotriazol-1-yl)-N,N,N′,N′-tetramethyluronium hexafluorophosphate", "adipic dihydrazide", "cumyl hydroperoxide", "phenyliodine diacetate", "N-fluorobenzenesulfonimide", "tert-butanesulfinamide", "triptycene", "7-oxanorbornadiene", "17-methylmorphinan-3-ol", "7,8-didehydro-4,5-epoxy-3-methoxy-17-methylmorphinan-6-ol".
- Names copied from a PDF are read when one sign stands there for "fi" or "fl".
- The name of a group on its own is read whatever brackets it has: "{[tert-butyldi(methyl)silyl]oxy}methyl", "2-(benzo[1,2-b:4,5-b′]difuran-4-yl)ethyl".
- Names that were read as another compound: "(chloromethylene)dimethylammonium chloride", "N-butylthiophosphoric triamide", "3,4-didehydropiperidine", which has a double bond and not a triple one, "sodium 2-phosphonoacetate", which has one sodium ion and not three, and "(dioxo-λ⁵-iodanyl)benzene", which has no hydrogen on its iodine atom.
- More of these: "4-(diethylamino)pyridine N-oxide", whose oxygen is on the ring, "dibutylthiophosphinic acid", which has no butylthio groups, "3-bromopropylene oxide", "adipohydroxamic acid" with both its acid groups, "3-(2-pyridyldithio)propionic acid", a disulfide, and "N-(dichlorobenzenesulfonyl)acetamide", which has one such group. The places of its chlorine atoms stay open, and so do those of the groups in "(dibromothiazolyl)methanol".
- An error in the reading or the naming of a compound no longer closes Formula: it says that the name can't be read and goes on. A name that takes longer than 20 seconds is given up, and a pasted page of text is not tried as a name at all.

The other languages have the new words too, for example "4′-хлорхалкон", "бензилтиоцианат", "4-метилбензол-1-сульфоногидразид", "Benzylthiocyanat", "oxalate de diéthyle". In German, French, Spanish, Portuguese, Japanese, Korean and Chinese, names of bridged rings and of alkoxides had stayed in English; they are translated now, "Natriummethoxid". In Japanese, Korean and Chinese "methylene" and "phenylene" had been spelled wrongly in the middle of a name, and in Russian a halogen's name is read with a vowel at its end too, "4-бромотолуол".

## 0.0.209

- The new style of 0.0.208 is named Formula Document. It is Formula's own style. Its proportions are close to those of the pictures in the IUPAC recommendations on structure diagrams, but IUPAC has neither made nor approved it.
- Captions stay in place when a CDX or CDXML file is opened. They moved to the right, in ACS Document 1996 by a quarter of their width, and again each time the file was saved and opened. Only styles with bonds of 30 pt, such as New Document, had no such fault. Centred captions of other programs, for example the names ChemDraw writes under structures, stood half their width too far to the right.
- A CDXML file saved as CDX keeps its captions; those that had not been changed were lost.
- The sign of a charge in a file from ChemDraw is no longer written twice when the file is saved.
- The pictures in the README and in the manual are new, and the README names phosphines as the program does. Some compound names and SMILES in this file had turned into links.

## 0.0.208

Bonds between two letters can be seen. In the style ACS Document 1996 the bond between two written atoms was often hidden by their letters: every third one showed less than a tenth of its length, and one in ten was missing altogether, as in nitro groups, azides, sulfonyl groups and N–N bonds. The numbers in brackets are the rules in the IUPAC recommendations of 2008 on structure diagrams that the changes follow.

- A new style for new drawings has letters of 10 pt and bonds of 21.6 pt, three times as long as the letters are high (GR-1.1). About half of a bond between two letters is seen.
- ACS Document 1996 keeps the numbers the ACS publishes, with bonds twice as long as the letters are high. What changes is how the bonds meet the letters. A bond stops beside the letter itself, not at a box around the label (GR-2.1.5), and where two letters leave little of it, its gaps close up: 30 % of it is seen.
- In both styles the letters stand with their middle at the end of the bond; they stood a little too high.
- In both styles a charge sign keeps out of the way of bonds and of other letters: it stands at the top right if there is room, else above the symbol, at the top left or below it (GR-5.1). It stood on the bond before, and the bond was cut short for it. After a label written from right to left it stands at the left, "⁺H3N–", and so it does on an atom at the left end of a chain, "⁻S–C≡N". A sign that has been dragged stays where it was put.
- In both styles a bond ends before a mass number in its way (GR-2.1.3), and wavy bonds are round.
- Files that were made in ACS Document 1996, by Formula or by ChemDraw, are shown in the new way. The other 20 styles draw as before.
- Pictures (PDF, EPS, EMF, SVG, PNG) and the fitted view show a long label at the edge whole; "OTs" or "CO2Et" could be cut. In the two styles PDF, EPS and EMF have a minus sign for a negative charge, not a hyphen.
- Clean Up and the drawings Formula makes itself keep five and six bonds at an atom evenly spread: hexafluorophosphate beside a crowded cation came out squeezed.

## 0.0.207

Name to Structure, names in English and in Russian:

- Usual names of more than 500 compounds are new, 750 in English and 600 in Russian: drugs and their salts, hormones, alkaloids, pesticides, dyes, indicators, ligands, reagents named after people, letters that stand for reagents, and inorganic compounds, such as "strychnine", "doxorubicin", "lidocaine hydrochloride", "rhodamine B", "Dess–Martin periodinane", "Mohr's salt", "xenon tetrafluoride"; "стрихнин", "доксорубицин", "родамин Б", "соль Мора", "угарный газ".
- Names of natural compounds that stand for one configuration are drawn with it: "cholesterol", "testosterone", "nicotine", "ascorbic acid", "quinine hydrochloride". They were drawn without.
- Complex ions and their salts are read, with the ligands under their older names too: "tetraamminecopper(II) sulfate", "sodium tetrahydroxoaluminate", "potassium hexachloroplatinate(IV)", "tris(ethylenediamine)cobalt(III) chloride"; "тетрагидроксоцинкат натрия", "хлорид гексаамминкобальта(III)", "триоксалатоферрат(III) калия". The state of the metal may be left out where only one is possible. A chloride that is a word of its own is drawn on the metal where it fills a free place, "bis(triphenylphosphine)palladium(II) dichloride", and beside it where all places are taken, "tetraamminepalladium(II) chloride".
- The number may stand after the word it belongs to, as in many textbooks: "butanol-1", "2-methylbutene-2", "butyne-2-diol-1,4"; "бутадиен-1,3", "нафталинсульфокислота-2". Greek letters count the atoms of a chain: "β-phenylethyl alcohol", "β-фенилэтиламин".
- More acids are read by their usual names, with their salts, esters and chlorides: "ethyl isovalerate", "dimethyl glutarate", "methyl acetylsalicylate", "naphthionic acid", "camphorsulfonyl chloride".
- "N-acetyl-4-aminobenzoic acid" is read as 4-acetamidobenzoic acid, and "N-acetylsarcosine" as a derivative of glycine.

Name to Structure, names in English:

- Salts of a metal with one usual state are read without it: "copper sulfate", "nickel chloride", "cobalt nitrate". "copper chloride" and "iron sulfate", which two compounds have, are left unread.
- Words of catalogues are read: "thiophene-2-carboxaldehyde", "isonicotinic hydrazide", "4-nitrobenzhydrazide", "4-tolylboronic acid", "phthaloyl dichloride".
- Rings may be written without their last letter, or by an older word: "1,4-dioxin", "dibenz[b,f]oxepin", "2,3-dihydro-1,4-benzodioxin", "dibenzo-p-dioxin", "1,4-benzodioxane", "phthalide", "1,2-benzisothiazol-3(2H)-one".

Name to Structure, names in Russian:

- Amino acids with groups on them, their esters and peptides are read: "N-ацетил-L-цистеин", "гидрохлорид метилового эфира L-валина", "глицил-L-аланин", "Boc-L-фенилаланин".
- So are sugars, their glycosides and nucleosides: "D-глюкоза", "метил-α-D-глюкопиранозид", "2′-дезоксиаденозин".
- Ketones, sulfides and sulfones of two groups may have a number: "метил-2-нафтилкетон", "4-хлорфенилметилсульфон".
- Household names and names of minerals are read: "марганцовка", "кальцинированная сода", "мрамор", "плавиковый шпат".
- A Latin letter typed among Russian ones of the same shape does no harm.

Put right:

- Ammonia and amines on a metal are drawn with all their hydrogens: "tetraamminecopper(II)" has four NH3 (they were NH2, and the formula lacked four hydrogens).
- The same ligands, water and alcohols keep the hydrogens of their labels when a ChemDraw file is opened, and when the label is typed next to a metal. One hydrogen was lost, so that water became hydroxide.
- "chloral hydrate" is 2,2,2-trichloroethane-1,1-diol, not chloral with water beside it. "ceric ammonium nitrate" has two ammonium ions and six nitrate ions. "diisobutylaluminium hydride" has its hydrogen on aluminium.
- "nitrogen dioxide" and "оксид азота(IV)" have their double bond.
- "lindane" is hexachlorocyclohexane with its configuration; it was drawn as indane. "caproyl chloride" has six carbon atoms, not ten. "sodium glutamate" and "глутамат натрия" have one sodium ion for each molecule of the acid, "disodium glutamate" two.
- A formula typed with Russian letters that look like Latin ones, "Н2О", made Formula quit, and so did a name with a letter such as "İ". Such formulas are read now, "КОН" and "СаСО3" too.
- A group without a number is no longer put at the end of a chain, which made the chain longer: "methylpropan-2-ol" is tert-butyl alcohol, "methylbutan-2-one" has a branch, "ethylhexanol" is 2-ethylhexan-1-ol. "methylpentane", which fits two compounds, is left unread.
- "3-methylbutanone", "4-phenylbutanone" and "butandione" are ketones; they were drawn as aldehydes.
- A place that a name of an older kind leaves open is drawn as open: "nitronaphthol-1", "β-hydroxyethylpyridine", "карбэтоксипиперидон-4". One place was chosen before.
- Salts of two metals of which one holds the anions are drawn with the complex ion and with as many ions as it needs: "potassium nickel cyanide", "potassium iron(III) oxalate", "sodium aluminium fluoride", "иодид калия-ртути(II)".
- "choline hydrochloride" and "berberine hydrochloride" have one chloride ion, "thiamine hydrochloride" has a molecule of hydrogen chloride besides. "caffeine citrate" has one molecule of citric acid for one of the base. "silver acetylide", "copper(I) acetylide" and "calcium acetylide" have no hydrogen left.
- Phenylhydrazones of ketones with rings, "4-methylcyclohexanone phenylhydrazone", were drawn with the rings joined. "di-o-tolylguanidine" has one group on each of two nitrogen atoms. "methyl-2-naphthyl ether" has two different groups.
- "quinaldehyde" and "muconitrile" are not made from quinic and mucic acid, "homophthalonitrile" has two nitrile groups, "maleic hydrazide" and "гидразид малеиновой кислоты" are rings, "indolylbutyric acid" is indole-3-butyric acid, "этилгексилацетат" is 2-ethylhexyl acetate.
- "dithiothreitol" is drawn as the racemate.
- "ethyl acetylsalicylate" was drawn with an open position, and "этилацетилсалицилат" as another compound.
- "D-glucose monohydrate" keeps its configuration. "алюмокалиевые квасцы" have their twelve molecules of water.

## 0.0.206

Name to Structure, names in Russian:

- Esters of one group with several acids in brackets are drawn as what they are: "(этан-1,2-диил)бис(хлорацетат)", "1,4-фениленбис(4-метилбензоат)", "(бутан-1,4-диил)ди(метансульфонат)". Some of them were drawn as the anion of another acid, and others were not read.
- Names that speak of one place of an acid with several are drawn as such: "моноэтиловый эфир малоновой кислоты", "мононатриевая соль щавелевой кислоты", "моноамид янтарной кислоты". Version 0.0.205 drew the diethyl ester, the disodium salt and the diamide.
- Esters may be named after their alcohol: "диацетат этиленгликоля", "дибензоат диэтиленгликоля", "ретинола ацетат", "глицеринтриацетат".
- More acids are read by their usual names, with their salts, esters and chlorides: "линоленовая кислота", "этиллиноленат", "диэтилсебацат", "стеароилхлорид", "оротат калия", "нипекотиновая кислота". So are peroxy acids ("этанпероксовая кислота"), mixed anhydrides ("уксусно-муравьиный ангидрид") and dianhydrides ("диангидрид пиромеллитовой кислоты").
- Reagents are read: "боргидрид натрия", "литийалюминийгидрид", "триацетоксиборгидрид натрия", "бис(трифторметансульфонил)имид лития", "хлорхромат пиридиния", "эфират трифторида бора", "реактив Лоуссона", "дибутилоловодилаурат", "тетрабутиламмонийперхлорат".
- Salts may be named after their base: "сульфат гидразина", "нитрат гуанидина", "новокаина гидрохлорид", "холинхлорид".
- In older names the word tells the state of the metal: "хлористая медь" is copper(I) chloride and "хлорная медь" copper(II) chloride, "закись железа" iron(II) oxide and "окись железа" iron(III) oxide. "пятиокись фосфора", "серный ангидрид", "кислый сернокислый калий" and "медный купорос" are read as well, and so are "динатрийфосфат" and "трилон Б".
- Names as they stand on the labels of reagents, with the noun first, are read: "натрий хлористый", "кислота серная", "спирт изопропиловый", "медь сернокислая 5-водная", "натрий сернокислый десятиводный", "натрий углекислый кислый", "железо(III) хлорид 6-водный".
- More than 200 usual names are new, such as "аллен", "ацетоин", "фарнезол", "менадион", "тетратиафульвален" and "триолеин", and the letters that stand for solvents and reagents: "ДМФ", "ДХЭ", "ТЭА", "ДИПЭА", "ТФУ", "АИБН".
- Salts of a metal with one usual state are read without it: "сульфат меди", "пентагидрат сульфата меди", "хлорид никеля", "ацетат палладия". So are alkoxides with their number, "тетраизопропилат титана".
- A name that two compounds have is left unread: "хлорид меди", "сульфат железа", or "бензилат натрия", which may be a salt of benzilic acid or of benzyl alcohol.

Name to Structure, all names:

- "palladium trifluoroacetate", "copper triflate" and "lead dimethyldithiocarbamate" are no longer drawn with another anion: the "tri" and "di" were taken for the number of anions. Such a name needs the state of the metal, "palladium(II) trifluoroacetate", or the number in front of brackets, "copper bis(trifluoroacetate)".

## 0.0.205

Compound names in Russian:

- An ester has a space before its acid where the name of the acid begins with a number, a letter for one, a bracket or a configuration: "этил 3-метилбутаноат", "диметил N-цианокарбонимидодитиоат", "диметил (4-хлорфенил)фосфонат" (there was a hyphen). Other esters stay one word: "метилацетат", "(пропан-2-ил)ацетат".
- Water stands after the name of the salt or compound: "хлорид железа(II) дигидрат", "сульфат меди(II) пентагидрат", "гидрохлорид пиридин-2-амина дигидрат" (was "дигидрат хлорида железа(II)").
- Esters that were left in English have Russian names: nitrates and nitrites ("этилнитрат", "этилнитрит"), carbonates ("метил-этил-карбонат", "ди(пиридин-2-ил)карбонат"), phosphinates ("этилметил(фенил)фосфинат"), esters of one acid with two alcohols ("метилэтилпропандиоат"), and esters of hydroquinones, catechols and resorcinols that carry other groups ("(2-хлор-1,4-фенилен)диацетат").
- So have salts of amides, phosphanides and phosphinic acids ("N-(пропан-2-ил)пропан-2-аминид лития", "дифенилфосфанид лития", "дифенилфосфинат натрия"), phosphinic amides ("P,P-диметилфосфинамид"), arynes ("1,2-дидегидробензол") and azoxy compounds ("(Z)-дифенилдиазеноксид").
- Compounds with the usual ring names adamantane, cubane, perylene, fluoranthene, pentacene and the like have Russian names ("1-бромадамантан", "8-метилфлуорантен"), and so have fused rings with several letters in their name ("7H-бензо[de]антрацен-7-он"), rings with a bridge ("1,4-дигидро-1,4-эпоксинафталин"), more ring prefixes ("фенантро", "изоиндоло", "хинолизино", "оксирено"), sulfanes ("диметилтрисульфан"), cyanamides, hydroxylamines, phosphinic, borinic and dithiocarboxylic acids ("дифенилфосфиновая кислота", "дифенилбориновая кислота", "бензолкарбодитиовая кислота").
- Two like groups of an ester have one pair of brackets: "ди(пропан-2-ил)фосфонат", "ди(додецил)бутандиоат" (was "[ди(пропан-2-ил)]фосфонат").
- The chloride of a thiophosphinic acid is left in English: it was written as one word that does not exist.

Compound names in all languages:

- Acetic acid and what is named after it have numbers where the carbon atom has a configuration: "(2S)-2-hydroxy-2-phenylacetic acid" (was "(S)-hydroxy(phenyl)acetic acid"), "ethyl (2E)-2-(hydroxyimino)acetate", "(2S)-2-hydroxy-2-phenylacetonitrile". Without a configuration the names stay as they were: "difluoroacetic acid".

Name to Structure, names in Russian:

- Older and spoken names are read: "метиловый спирт", "уксусный альдегид", "метилэтилкетон", "диметиловый эфир этиленгликоля", "оксим ацетона", "хлористый метил", "четыреххлористый углерод", "бензилхлорид", "окись этилена", "перекись бензоила", "п-крезол", "фурфурол", "йодоформ", "сахарин", "меламин", "ацетоуксусный эфир".
- Usual names are read with groups on them: "4-нитроанизол", "4-нитрокоричная кислота", "5-фторурацил", "7-гидрокси-4-метилкумарин", "2-меркаптобензотиазол", "4-морфолинобензальдегид", "дифенилкарбинол". "окси" may stand for "гидрокси": "п-оксибензойная кислота".
- Names with "адамантан", "перилен", "бензо[de]…", "эпокси" and "метано" in a ring, oxides of rings ("3-бромпиридин-1-оксид") and esters of more acids of phosphorus, sulfur and boron ("диэтилфосфорохлоридат", "диметилфенилборонат") are read.
- So are the names of what is made of an acid, "хлорангидрид бензойной кислоты", "диметиламид муравьиной кислоты", "нитрил акриловой кислоты", "натриевая соль уксусной кислоты", "дихлорангидрид фенилфосфоновой кислоты", "янтарный ангидрид", and of salts and compounds of metals, "солянокислый анилин", "уксуснокислый натрий", "метилат натрия", "н-бутиллитий", "метилмагнийбромид".
- Salts may have the cation first, as pharmacists write them: "натрия хлорид", "меди(II) сульфат пентагидрат", "анилина гидрохлорид".
- More of the names that Formula itself writes are read back: metal complexes ("гексацианидоферрат(II)"), compounds of two parts ("1-бензофуран—трифторид бора (1/1)"), salts of two metals ("бутандиоат калия-натрия") and names with hydrogen behind a number ("…пирроло[3,4-b]индол-1,3(2H,3aH)-дион").
- Esters of groups with several places, such as the acetates of sugars ("(…оксан-3,4,5-триил)триацетат"), are read in a second or two. Some took half a minute.
- Esters with a hyphen and salts with the water in front are read as before.

Name to Structure:

- Compounds named after an acid are read: "benzoic acid chloride", "acetic acid dimethylamide", "butyric acid nitrile", "adipic acid dichloride", "succinic acid imide".
- "1,1′-Oxybis(pentafluorobenzene)" and other names of two rings whose places are all taken are drawn as the one compound they are, not with open positions. "1,1′-Oxybis(dichlorobenzene)" stands for 21 compounds, not for 15.

## 0.0.204

Name to Structure, names in Russian:

- Esters are read as esters. In Russian an ester is one word, as the anion of its acid is, and about one ester in four was drawn as another compound: "(пропан-2-ил)ацетат" as the anion of 3-methylbutanoic acid, "фенилбензоат" as an anion of a biphenylcarboxylic acid. Now the compound is drawn to which Formula itself gives the typed name, and otherwise the ester: "фенилацетат", "метилфенилацетат", "(этан-1,2-диил)диацетат", "S-этилфенилкарбамотиоат".
- The anion is still read where the name is its own ("3-метилбутаноат"), in a salt ("фенилацетат натрия") and with the word "анион" ("фенилацетат-анион").
- Usual words of acids and groups are read: "изопропилацетат", "диметилфталат", "этиллактат", "триэтилцитрат", "дифенилкарбонат", "триэтилборат", "амилнитрит", "метилсульфит натрия". So are "о-", "м-", "п-" and "н-" before a group: "метил-п-толуолсульфонат", "н-бутилацетат".
- Two unlike groups of one acid are read: "метилэтилкарбонат", "бутилбензилфталат".
- Esters and ethers named in words are read: "этиловый эфир уксусной кислоты", "уксусная кислота, этиловый эфир", "метилфениловый эфир".
- "фенилфосфонат натрия" is the salt of phenylphosphonic acid (it was drawn as the salt of an ester), and "диэтилхлорфосфат" has its chlorine atom on phosphorus.
- Acyl cyanides ("бензоилцианид"), sulfonic acids with the older ending ("бензолсульфокислота") and abbreviations in capital letters ("ДМСО", "ТГФ") are read.
- Russian letters typed for Latin ones of the same shape are understood: "1Н-индол", "(Е)-бут-2-ен".
- The name of a sugar without its configuration is drawn as the English name is, as the open chain: "глюкоза".

The names that Formula writes have not changed.

## 0.0.203

Compound names in Russian:

- Salts of ions with several like endings have a Russian name, and it is read back: "бензол-1,2-бис(тиолат) натрия", "2,2′-оксиди(этан-1-сульфонат) натрия", "хлорид этан-1,2-бис(аминия)". They were left in English, or named as if they were esters.
- Several like organic cations are not counted, as metals are not: "сульфат N,N,N-триметилметанаминия".
- Hydrates of salts are read ("тригидрат ацетата натрия"). Salts with two or more metal ions, or with an organic cation, keep their water in the Russian name: "декагидрат сульфата натрия", "моногидрат иодида 1-метилпиридин-1-ия".

Compound names in the other languages:

- Hydrates of salts with two or more metal ions are written in the language: "Natriumsulfat-Decahydrat".
- A name that a language has no words for is shown as English has it, its anions counted: "ethane-1,2-bis(aminium) dichloride" (was "… chloride").

## 0.0.202

Compound names in Russian:

- The anions of alcohols, phenols and selenols are written with "-олат", as those of thiols were already: "пропан-2-олат натрия", "4-нитрофенолат натрия", "2-гидроксиэтан-1-селенолат натрия". The older spelling "-олят" ("фенолят натрия") is still read.

## 0.0.201

Names follow the 2013 recommendations of IUPAC in the hydrogen atoms that a name of a ring gives, and in the groups on a ring's nitrogen atom. Name to Structure reads the new spellings and the old ones.

Hydrogen that a suffix or a free valence needs beyond the ring's own stands behind its number:

- "6-Bromopyrimidine-2,4(1H,3H)-dione" (was "6-bromo-1,3-dihydropyrimidine-2,4-dione"), "2-ethyl-1H-isoindole-1,3(2H)-dione" (was "2-ethyl-2H-isoindole-1,3-dione"), "5-bromo-1H-indene-1,3(2H)-dione".
- "7a-Methyl-2,3,7,7a-tetrahydro-1H-indene-1,5(6H)-dione", "1-methylquinoline-2,4(1H,3H)-dione".
- "3,4-Dihydroquinoline-1(2H)-carbonitrile", "tert-butyl 6-bromo-3,4-dihydroisoquinoline-2(1H)-carboxylate".
- "1-(3,4-Dihydroquinolin-1(2H)-yl)propan-1-one", "3-(1,3-dioxo-1,3-dihydro-2H-isoindol-2-yl)propanoic acid", "3-(pyridin-1(4H)-yl)propanoic acid".
- "3,3′-(2,3-Dihydroquinoxaline-1,4-diyl)dipropanoic acid", "3,3′-(quinazoline-1,3(2H,4H)-diyl)dipropanoic acid".
- "Sodium 3,4-dihydroquinolin-1(2H)-ide", "2,4-dioxopyrimidine-1,3(2H,4H)-diide".

Hydroxy, amino and sulfanyl groups on a nitrogen, boron, phosphorus or other hetero atom of a ring are suffixes, as they are on carbon:

- "Pyrrolidin-1-amine" (was "1-aminopyrrolidine"), "pyrrolidin-1-ol", "pyrrolidine-1-thiol", "thiomorpholin-4-amine", "piperidine-1,4-diol".
- "6-Methyl-1H-benzotriazol-1-ol", "2,1-benzoxaborol-1(3H)-ol".
- They stay prefixes beside a senior group: "1-aminopyrrolidine-2,5-dione", "1-hydroxypiperidine-4-carbonitrile".

A formyl group on a ring's nitrogen atom is a carbaldehyde: "pyrrolidine-1-carbaldehyde" (was "(pyrrolidin-1-yl)methanone"), "1-formylpiperidine-4-carboxylic acid".

Name to Structure:

- Keeps the configuration of an amide prefix with a group on its nitrogen atom, "(2S)-2-[(2R)-N,2-dimethylbutanamido]propanoic acid", that of a middle group whose name gives its hydrogen in another place, and that of a group on the middle group, "2,2′-(2-((1S,2R)-2-ethylcyclopropyl)ethane-1,1-diyl)dipyridine".
- Reads middle groups in more spellings: "3,3′-(1H-indene-2,2(3H)-diyl)dipropanoic acid", "3,3′-(2-oxopyridine-1(2H),5-diyl)dipropanoic acid", "3,3′-(3-oxo-1,3-dihydroisobenzofuran-1,1-diyl)diphenol".

## 0.0.200

Names follow the 2013 recommendations of IUPAC in two more points: which numbers a name needs, and how an amide is written as a prefix. Name to Structure reads the new spellings and the old ones.

Numbers are left out where only one place is possible, or where the same group takes every place:

- One group on a ring whose atoms are all alike to it: "ethylthiirane", "bromopyrazine", "pyrazinecarbonitrile", "3-(thiiranylmethoxy)benzoic acid" (was "2-ethylthiirane", "2-bromopyrazine").
- Groups on acetyl, ethynyl and ethyne: "3-(bromoacetyl)benzoic acid", "3-(chloroethynyl)benzoic acid", "chloro(iodo)ethyne".
- Every place taken: "benzenehexathiol", "ethenetetramine", "cyclopropanetrione", "octafluorocyclopentene".
- Rings of one hetero element but for one atom: "trithietane", "bromotrithietane", "pentathiane".

Numbers are written where a name has another one, or where the parent needs it:

- "3-[(1E)-2-Bromoethen-1-yl]benzoic acid" (was "…2-bromoethenyl…").
- "1-(4-Chlorophenyl)methanamine", "1-cyclopentylmethanesulfonamide", "1,1,1-trichloromethanesulfonamide", "1,1′-(1,4-phenylene)dimethanamine".
- "2,4,6-Trichloro-1,3,5-triazine" (was "trichloro-1,3,5-triazine"), "1-oxacyclotridecan-2-one".
- The place of a double bond that joins a group: "N-[(2E)-pentan-2-ylidene]acetamide" (was "N-[(E)-pentan-2-ylidene]acetamide").

An amide with a group on its nitrogen atom is one prefix, with all its groups in one alphabetical order:

- "3-(2-Bromo-N-ethylacetamido)benzoic acid" (was "3-[(2-bromoacetyl)(ethyl)amino]benzoic acid"), "3-(N-ethylpyridine-4-carboxamido)benzoic acid", "3-(N-ethylbenzenesulfonamido)benzoic acid", "3-(N-hydroxypropanamido)benzoic acid".
- With two acyl groups the senior one gives the name: "3-(N-acetylpropanamido)benzoic acid".
- "3-(4-Chloro-N-ethylbenzene-1-sulfonimidoyl)benzoic acid" (was "3-(N-ethyl-4-chlorobenzene…").

Acid halides as prefixes:

- "3-Carbonochloridoylbenzoic acid" (was "3-(chlorocarbonyl)benzoic acid"), "3-carbonocyanidoylbenzoic acid", "3-carbonazidoylbenzoic acid", "3-(carbonobromidoyloxy)benzoic acid", "3-carbonochloridothioylbenzoic acid".
- "3-[(Ethoxysulfonyl)amino]benzoic acid" (was "3-(ethoxysulfonamido)benzoic acid").
- "3-(Chlorosulfinyl)benzoic acid" and "3-(morpholine-4-sulfinyl)benzoic acid" had no name.

Names in the other languages: compounds with "…carboxamido", "…sulfonamido" and similar prefixes have a name in each language now; until now their names stayed in English.

## 0.0.199

Name to Structure reads many more names as people type them, in the ways of catalogues, papers, CAS and PubChem.

Names that are read now:

- Well-known acids with their esters, salts, amides and chlorides: "propyl stearate", "trimethyl citrate", "ethyl gallate", "sodium oleate", "palmitoyl chloride". Where the usual name says a configuration, it is drawn: "propyl cinnamate", "methyl ferulate", "elaidic acid".
- The style of PubChem, without brackets: "1-pyridin-3-ylpiperidine", "4-propan-2-ylaniline", "potassium;4-chlorobenzoate".
- The order of CAS and its index names: "1,3-benzenediol", "2,6-piperidinedione", "1,2-ethanediyl", "Benzoic acid, 4-chloro-, methyl ester".
- A chain with its ring in front: "cyclopentanemethanol", "benzenepropanoic acid", "4-morpholinepropanesulfonic acid".
- Numbers that leave out a group: "p-bromonitrobenzene", "4-bromophenylacetic acid", "bromobenzene-4-sulfonic acid", "toluene-4-sulfonyl chloride", "4,4′-oxybis(bromobenzene)", "4-fluorophenylboronic acid", "4-bromobenzotrifluoride", "3-nitro-o-xylene".
- Classes of compounds under their usual names: "acetanilide", "butyrophenone", "benzaldehyde diethyl acetal", "N-nitrosodiethylamine", "azoxybenzene", "acetone azine", "N,N′-diisopropylcarbodiimide", "1,3-diphenyl-2-thiourea", "tributylstibine", "trimethylarsine oxide", "dioctyltin oxide", "5,5-dipropylbarbituric acid", "potassium tetraphenylborate".
- Reagents and other compounds with names of their own: "isobutane", "melamine", "pentaerythritol", "benzidine", "indan", "7-azaindole", "2-adamantanone", "choline chloride", "dansyl chloride", "2-chlorotrityl chloride", "phenacyl bromide", "8-bromocaffeine", "propylmagnesium bromide".
- Rows of benzene rings, for which Formula itself writes phane names: "4-[4-(4-methoxyphenoxy)phenoxy]phenol", "1-bromo-4-[4-(4-bromophenoxy)phenoxy]benzene".
- Like units on a centre, and esters of diols and triols: "[1,1′-biphenyl]-4,4′-diyldimethanamine", "2,2′-(butylazanediyl)diethanol", "1,2,3-propanetriyl tributyrate".
- More names that leave a place open are drawn with a variable attachment: "bromovanillin", "nitrocatechol", "butylmethylphenol", "methylenediphenyl diisocyanate".

Names that came out as another compound:

- "Ethanol-d" and "butan-1-ol-d" have their deuterium atom on oxygen (was on carbon).
- "N,N″-(Ethane-1,2-diyl)diacetohydrazide" is joined at the inner nitrogen atoms (was at the outer ones).
- "Ethylmethylphenol" has an ethyl and a methyl group (was propylphenol), and "decylpyridinium chloride" and "hexylmethylimidazolium bromide" have their chains on nitrogen. Version 0.0.198 drew them on any atom of the ring.
- "Methylenedibenzene-4,1-diyl diisocyanate" is the 4,4′-diisocyanate again.

A stated configuration is no longer lost:

- "trans-4-(trans-4-propylcyclohexyl)benzonitrile", "(1r)-1,3,5-triethylcyclohexane" and names of two like units of which one is Z and one E are drawn as they say.
- A configuration the compound cannot have, as in "(2E)-butane" or "trans-cyclohexanol", leaves the name unread.

Names that fit several compounds are not drawn any more: "dimethylpropanamide", "pentanone", "toluene-d", "4-bromomethylbenzene". Until now one of the compounds was drawn.

Other changes:

- Names of diol esters with long arms, "1,4-phenylenebis(oxyoctane-8,1-diyl) diacrylate" for example, are read at once (was up to 16 seconds), and a name whose label has no place is refused at once.
- Naming a drawing with an open place no longer ends the program for some parents, such as thymol.

## 0.0.198

Groups at an unknown place of a ring: a structure like "chlorobenzoic acid" can be drawn, saved, read and named.

Drawing:

- Structure ▸ Add Variable Attachment puts an asterisk in the middle of the selected ring, or of the only ring there is. A bond drawn from it, with a bond tool, the chain tool or a hot key, crosses the middle of a side of the ring and ends inside the ring, as the IUPAC recommendations for drawings prefer (2008, GR-9.4). The group at its end may be on any atom of the ring that has a hydrogen atom to give.
- A second group gets a bond of its own, from the same place or from another asterisk. In a fused system the bond runs through all the rings meant. If only some atoms of a ring are selected, the group is on one of those.
- The drawing stands for all the compounds it fits. Formula, masses and Check Structure treat it so. It has no predicted NMR spectrum, because each isomer has its own.
- CDX, CDXML, SMILES, Molfiles, SDfiles and RXN files keep such groups. A Molfile or RXN file that has one is written in the V3000 form, for the older form has no way to say it, and CML has none either.

Structure to Name:

- The name leaves out the numbers that the drawing leaves open: "chlorobenzoic acid", "bromo(chloro)benzene", "N-(fluorophenyl)acetamide", "pyridinecarboxylic acid". Where that name would mean something else, all the compounds are named: "5-, 6-, 7- or 8-chloronaphthalene-1-carboxylic acid", "2-, 3- or 4-methylaniline".

Name to Structure:

- A name that doesn't say where on its ring a group is, is drawn with a variable attachment: "dibromobenzene", "nitrophenol", "aminonaphthalenesulfonic acid", "chlorophenyl acetate", "cresol", "phenylenediamine", "tricresyl phosphate". Such a name was not read before, or was drawn as one of the isomers.
- If the group could also be outside one ring, as in "chloroacetophenone", "dimethylaniline" and "dichlorobiphenyl", nothing is drawn, and a message asks for the number.
- Names that came out as another compound: in "hydroxyphenylacetic acid", "chlorophenylmethanol" and "chlorophenoxyacetic acid" the group is on the benzene ring (was on the chain), "methylenedianiline" and "oxydianiline" are joined through their rings (was through nitrogen), and "(dichlorophenyl)methanol" has one ring with two chlorine atoms (was two rings).
- Two groups on benzene of which one has no number: "4-chloronitrobenzene", "2,4-dinitrochlorobenzene".
- Esters written without their space before a ring system in brackets: "chloromethyl[1,4′-bipiperidine]-1′-carboxylate".

Other changes:

- A long message in the status bar no longer runs into the hint of the tool.
- The manual describes groups at an unknown place, and gives the names Formula writes for phosphines today.

## 0.0.197

Group labels in drawings: almost every group written as a formula or an abbreviation now counts as the structure it stands for.

Labels:

- A label is read like a formula instead of being looked up in a short list, so a drawing with "SO2NH2", "NHCbz", "CH2CH2OH", "P(O)(OEt)2", "N(iPr)2", "CH=CHPh" or "C6H4-4-OMe" has a name, a SMILES and a predicted spectrum. Until now it had none of them.
- Labels written towards a bond on their right are read as well: "MeO", "HO2C", "O2N", "TBSO", "4-MeOC6H4". A label turns round when its bond moves to the other side, "CO2H" to "HO2C" and "Bpin" to "pinB".
- Labels between two atoms, in a chain or a ring: "CONH", "SO2", "NBoc", "CH2CH2". One with a bond at each end is read from left to right, so "CONH" and "NHCO" are different compounds.
- The charge of a label is on the atom that carries it, "NMe3⁺", "PPh3⁺", "CO2⁻", "BF3⁻", and ions that stand alone are read too: "BF4⁻", "Bu4N⁺", "HSO4⁻". On a metal, "PPh3", "CO", "OAc" and "py" are its ligands.
- A label that fits several groups gets no name, "C4H9" or "Tol" for example, and the panel with the name now says which label it could not read. "R", "X", "Ar" and other general labels stay open; "Ar" no longer counts as argon.
- The Nicknames window lists all abbreviations Formula knows, with their other spellings and their formulas.
- In ChemDraw files the structure that ChemDraw has stored behind a label counts where the text says something else. In the files Formula saves, the labels it can read carry their structures, in cdx as in cdxml, those between two atoms included.
- Bonds point at the bonded atom of a label and no longer run through its text.

Structure to Name:

- Two like units joined through further rings have the name built on both of them in more cases: "4,4′-[ethane-1,2-diylbis(oxymethylene-1H-1,2,3-triazole-4,1-diyl)]di(pyridin-2(1H)-one)" (was a name with one of the units inside the other).

Name to Structure:

- Usual names of rows of rings, for which Formula itself writes phane names, are read in more ways: with round brackets only, "(oxydi(4,1-phenylene))bis((4-((4-bromophenyl)methyl)phenyl)methanone)", and with brackets round a part of the middle group, "3,3′-{1,3-phenylenebis[oxy(3,1-phenylene)oxy]}diphenol".

Russian names:

- Decyl is "децил" (was "декил"), and so are its relatives: "три(децил)фосфан", "додецилсульфат натрия", "дец-1-ен", "ундец-10-еновая кислота". Names with the old spelling are still read.

## 0.0.196

Repairs of faults that an independent check of version 0.0.195 found, a good part of them old, and names for siloxanes, esters of diols and triols, and salts.

Structure to Name:

- Salts of compounds with several acid groups say of every group whether it has lost its hydrogen: "disodium 4-(carboxylatomethoxy)benzoate" (was "disodium 4-(carboxymethoxy)benzoate"), "potassium 3-sulfopropane-1-sulfonate" (was "potassium hydrogen propane-1,3-disulfonate"), "disodium (2-carboxyethyl)phosphonate" (was "disodium 3-phosphonatopropanoic acid"). "hydrogen" counts the places of the last-named group only: "disodium {[hydroxy(propoxy)phosphoryl]methyl}phosphonate" (was "disodium hydrogen {[hydroxy(propoxy)phosphoryl]methyl}phosphonate"). "sodium trihydrogen (4-amino-1-hydroxybutane-1,1-diyl)bis(phosphonate)", the alendronate, had no name, nor had "disodium 2,2′-oxydi(ethan-1-olate)".
- Several like ions are counted in salts of metals too: "dialuminium tris(sulfate)" (was "dialuminium sulfate"), "aluminium potassium bis(sulfate)", "dialuminium trioxide" (was "dialuminium oxide").
- Two hydroxy or sulfanyl groups on one carbon atom are both in the ending: "2,2,2-trifluoroethane-1,1-diol" (was "2,2,2-trifluoro-1-hydroxyethan-1-ol"), "cyclohexane-1,1-diol".
- Like groups on a ring or chain: "1,1′-(1,3-phenylene)di(ethan-1-one)" (was "1-(3-acetylphenyl)ethan-1-one"), "(1,3-phenylene)bis(phenylmethanone)", "(1,3-phenylene)dimethanamine", "(butane-1,4-diyl)bis(triphenylphosphanium) dibromide". A central group may have a configuration or groups of its own: "[(2S)-propane-1,2-diyl]bis(diphenylphosphane)", "4,4′-(2-aminopropane-1,3-diyl)dibenzoic acid", and so may the units: "(ethane-1,2-diyl)bis[(R)-(2-methoxyphenyl)(phenyl)phosphane]".
- Siloxanes are named on their chain: "octamethyltrisiloxane" (was "[dimethylsilanediylbis(oxy)]bis(trimethylsilane)").
- Esters of diols and triols with unlike acids or with other groups: "propane-1,2,3-triyl 1,3-diacetate 2-benzoate" (was "1,3-bis(acetyloxy)propan-2-yl benzoate"), "2-hydroxypropane-1,3-diyl diacetate", "2-chloro-1,4-phenylene diacetate", "oxydi(ethane-2,1-diyl) diacetate". A silyl group stands beside an alkyl group: "ethyl trimethylsilyl propanedioate" (was "trimethylsilyl 3-ethoxy-3-oxopropanoate").
- Phosphates and sulfates that carry another ester or acid group are named as phosphates and sulfates: "2,3-bis(hexanoyloxy)propyl 2-(trimethylazaniumyl)ethyl phosphate" (was a name on "azanium"), "sodium 2-(acetyloxy)ethyl sulfate". "2-acetamidoethyl methyl carbonate" is a carbonate (was "N-{2-[(methoxycarbonyl)oxy]ethyl}acetamide"), and "sodium methyl sulfite" a sulfite.
- Cations with a double bond at nitrogen: "N,N-dimethylpropan-2-iminium iodide" (was "dimethyl(propan-2-ylidene)azanium iodide"), "benzenecarboximidamidium chloride" (was "[amino(phenyl)methylidene]azanium chloride"), "N,N,N′,N′-tetramethylmethanimidamidium chloride".
- Ions with several charges: the ring or chain with the most groups of the anion is the parent, whatever other ring is charged. "1-[3-(morpholin-4-ium-4-yl)propyl]pyridin-1-ium-3-carboxylate" (was "{1-[3-(morpholin-4-ium-4-yl)propyl]pyridin-1-ium-3-yl}formate"), "1-(2-carboxylatoethyl)pyridin-1-ium-3-carboxylate" (was "3-(3-carboxylatopyridin-1-ium-1-yl)propanoate"). The salts of such ions had no name: "potassium 2,3,3-trimethyl-1-(3-sulfonatopropyl)-3H-indol-1-ium-5-sulfonate", "sodium 2-azaniumylbutanedioate".
- Compounds with two like groups that differ in R and S or in E and Z have one name, whichever was drawn first: "ethane-1,2-diyl (2R)-2-chloropropanoate (2S)-2-chloropropanoate". Where the two ester groups of such an acid differ, they have numbers: "1-ethyl 2-methyl (1R,2S)-cyclopropane-1,2-dicarboxylate".
- Tin and lead compounds with a hydrogen atom on the metal have their R or S: "(R)-ethyl(methyl)(phenyl)stannane".
- Square brackets stand round a group that begins with its configuration and has braces inside: "[(1E)-2-{[(1E)-2-phenylethenyl]sulfonyl}ethenyl]benzene".
- Labels: "N-[4-hydroxy(2,3,5,6-²H₄)phenyl]acetamide" (was "N-[(2,3,5,6-²H₄)4-hydroxyphenyl]acetamide"), "ethane-1,2-diyl di[(1-¹³C)acetate]" and "2-(acetyloxy)ethyl (1-¹³C)acetate", which had no name.
- Nitro and azido groups, which are written with charges, no longer make a compound look like a salt: thio and seleno esters, thiocyanates and esters of diols beside them have their usual names.

Name to Structure:

- "2,2′-oxybis(ethane-2,1-diyl) diacetate", the spelling of other programs for the esters of diethylene glycol. Version 0.0.195 drew another compound. "[ethane-1,2-diylbis(oxy)]bis(ethane-2,1-diyl) dibenzoate" is read as well.
- Salts named without their numbers: "aluminium potassium sulfate", "ammonium iron(III) sulfate", "magnesium ammonium phosphate", and the lead halides "methylammonium lead triiodide" and "formamidinium lead tribromide".
- The words cis and trans for each double bond, "cis,cis-1,5-cyclooctadiene", "trans,trans-1,4-diphenyl-1,3-butadiene", and within a name, "4-(trans-4-propylcyclohexyl)benzonitrile", "(trans-cyclohexane-1,2-diyl)bis(diphenylphosphane)".
- Esters of diols and triols with acids whose everyday name states E or Z: "propane-1,2,3-triyl trioleate" is drawn with its Z double bonds, "ethane-1,2-diyl dicinnamate" with its E double bonds.
- Glycosides whose alcohol has a configuration: "(1R,2S,5R)-2-isopropyl-5-methylcyclohexyl β-D-glucopyranoside".
- "acetoacetic acid", its esters and its anilide "acetoacetanilide"; "N,N,N-trimethylbenzenaminium iodide"; "benzamidinium chloride"; "(1-¹³C)acetophenone".
- Names that fit no compound are no longer drawn as another one: "butane-1,4-diyl acetate", "1,4-phenylene dichloroacetate", "propane-1,2,3-triyl trifluoroacetate", "magnesium dioxide", "ethanaminium dichloride".

SMILES:

- The marks of E and Z in a copied SMILES are right in every order of the atoms. In compounds with neighbouring double bonds, such as "(2E,4E)-hexa-2,4-diene", and in rings, they could be left out or contradict the drawing when the atoms had been drawn in an unusual order. The fault is an old one.

Speed:

- Naming takes about a quarter less computing time than in version 0.0.195. A few kinds of compound take longer, up to 1.4 seconds instead of 0.9: esters of sugars and other polyols, and diphosphanes on a bridged ring.

## 0.0.195

Repairs of faults found while version 0.0.194 was checked, three of them new in that version.

Structure to Name:

- The number of anions is written beside an organic cation with two or more charges: "N¹,N¹,N¹,N²,N²,N²-hexamethylethane-1,2-bis(aminium) dibromide" (was "…-1,2-bis(aminium) bromide"), "ethane-1,2-bis(aminium) diacetate", "1,1′-dimethyl-4,4′-bipyridine-1,1′-diium bis(tetrafluoroborate)".
- A trans double bond is stated in every ring that can hold one. In small bridged and fused rings and in eight-membered rings with several double bonds, the cis and the trans compound had one name: "(1R,4E,9S)-4,11,11-trimethyl-8-methylidenebicyclo[7.2.0]undec-4-ene" (caryophyllene), "[(4E)-bicyclo[6.1.0]non-4-en-9-yl]methanol", "(1Z,5E)-cycloocta-1,5-diene". As IUPAC recommends, the "Z" of the cis compound is still left out there: "cycloocta-1,5-diene".
- The configuration at silicon, germanium, tin and lead is stated: "(R)-ethyl(methyl)(phenyl)silanol", "[(S)-ethyl(methyl)(phenyl)silyl]acetic acid", "(1R,3S)-1,3-diethyl-1,3-dimethyl-1,3-diphenyldisiloxane". Only the letters of silicon atoms in rings were given before. The letters in chains of arsenic atoms have their numbers: "(2R)-1,1,2-trimethyl-2-phenyldiarsane".
- Of two like parents that differ in configuration alone, one with like letters (R,R or S,S) comes before one with unlike letters, and then R before S: "(1S,2S)-1-methyl-2-{[(1R,2S)-2-methylcyclohexyl]oxy}cyclohexane" (was "(1S,2R)-1-methyl-2-{[(1S,2S)-2-methylcyclohexyl]oxy}cyclohexane"), "(R)-ethyl{4-[(S)-ethyl(phenyl)phosphanyl]phenyl}(phenyl)phosphane".
- A compound with two like centres, one of them drawn with a wedge, has one name whichever atom was drawn first: "[(2R)-4-phenylpentan-2-yl]benzene".
- Two alcohols on four like acid groups have the numbers that tell the isomers apart: "1,2-diethyl 4,5-dimethyl benzene-1,2,4,5-tetracarboxylate" (was "diethyl dimethyl benzene-1,2,4,5-tetracarboxylate").
- Two esters on a diol have their usual name also where the acid's name needs braces: "ethane-1,2-diyl bis{4-[(2-hydroxyethyl)amino]benzoate}" (was "2-({4-[(2-hydroxyethyl)amino]benzoyl}oxy)ethyl 4-[(2-hydroxyethyl)amino]benzoate"). Such names were not read either.
- "carbamimidoselenoic acid" (was "amino(imino)methaneselenol").
- A label far down a long chain: "(18-¹³C)octadecyl acetate" had no name, and the names of some other such compounds changed with the order in which the atoms were drawn.
- Long chains with many ester groups, such as protected peptides, are named several times faster, and a drawing of several large molecules no longer holds up the window.

Name to Structure:

- "tribromide", "trichloride" and "triiodide" beside an organic cation with three charges are three ions: "1,1′,1″-(benzene-1,3,5-triyl)tri(pyridin-1-ium) tribromide". Version 0.0.194 read the first two as three Br₃⁻ or Cl₃⁻ ions. Beside a single charge they are one ion: "tetrabutylammonium tribromide".
- The number of other anions: "1,1′-methylenedi(pyridin-1-ium) dinitrate", "ethane-1,2-bis(aminium) bis(trifluoroacetate)".
- The "E" of the rings above, which used to be passed over without notice: "(1R,4E,9S)-…bicyclo[7.2.0]undec-4-ene", "(E)-bicyclo[6.1.0]non-4-en-9-ylmethanol".
- The letter of a silicon atom in names with several descriptors: "(S,E)-allyl(methyl)(phenyl)(styryl)silane".
- Esters of a diol whose group is made of several parts: "1,4-phenylenebis(methylene) diacetate", "oxydi(ethane-2,1-diyl) dibenzoate", "cyclohexane-1,4-diylbis(methylene) dihexadecanoate", and the older spellings "1,4-phenylenedimethylene diacetate" and "oxydi-2,1-ethanediyl dibenzoate". Version 0.0.194 could hold up the window for half a minute on such a name.
- Isocyanates and nitrates named in the same words: "hexane-1,6-diyl diisocyanate", "methylenedi-4,1-phenylene diisocyanate", "ethane-1,2-diyl dinitrate".
- Two units on a biphenyl or binaphthalene that has hydroxy or amino groups: "4,4′-(2,2′-dihydroxy[1,1′-binaphthalene]-3,3′-diyl)dibenzoic acid", "4,4′-(2,2′-diamino[1,1′-biphenyl]-5,5′-diyl)dibenzoic acid". They were left unread after a search of up to ten seconds.
- "(1,2-¹³C₂)acetophenone" has its labels on the chain. They used to be put on the ring.
- "carbamimidoselenoic acid" and "carbonohydrazonodiselenoic acid" were drawn without the hydrogen atom on selenium.

SMILES:

- A copied SMILES keeps E and Z where a ring closes at a double bond, as in "C1C/C=C/CC/C=C\1". The marks used to be left out of the whole molecule.
- Arrows from a donor atom to a metal are read, and drawn as plain bonds: `[NH3]->[Pt]([Cl])([Cl])<-[NH3]`.

## 0.0.194

One compound, one name. Until now the name of some compounds, about one in forty, could change with the order in which their atoms were drawn, because a rule was missing that decides between two rings, places or groups that look alike. The rules of the IUPAC recommendations of 2013 for the senior parent, for numbering and for the order of prefixes now decide in these cases, and a number of common names change with them.

Structure to Name:

- The senior ring: "4-(morpholin-4-yl)quinoline" (was "4-(quinolin-4-yl)morpholine"), "2-(4,5-dihydro-1,3-thiazol-2-yl)pyridine" (was "2-(pyridin-2-yl)-4,5-dihydro-1,3-thiazole"), "(cyclohexyloxy)benzene" (was "phenoxycyclohexane").
- A ring as a group is numbered from its indicated hydrogen: "4-(1-methyl-1H-pyrazol-5-yl)benzoic acid" (was "4-(2-methyl-2H-pyrazol-3-yl)benzoic acid").
- "4-(2,3-dihydro-1H-indol-1-yl)benzoic acid" (was "4-(indolin-1-yl)benzoic acid") and "3,4-dihydro-2H-1-benzopyran-6-yl acetate" (was "chroman-6-yl acetate"): indoline and chroman have no groups of their own in these recommendations.
- Rings with two or more nitrogen atoms and no double bond: "5,5-diethyl-1,3-diazinane-2,4,6-trione" (was "5,5-diethyldihydropyrimidine-2,4,6(1H)-trione"), "1-methyl-1,2-diazinane", "1,3,5-trimethyl-1,3,5-triazinane", "4-methyl-1,2,4-triazolidine-3,5-dione".
- Sulfonic acids and their kin on a ring nitrogen atom have their suffix: "piperidine-1-sulfonamide" (was "1-sulfamoylpiperidine"), "morpholine-4-sulfonic acid" (was "4-sulfomorpholine"), "pyrrolidine-1-sulfonyl chloride" (was "1-(chlorosulfonyl)pyrrolidine").
- Salts of amides, imides, phosphides, silanides and carbanions, most of which had no name: "lithium N-(propan-2-yl)propan-2-aminide" (LDA), "potassium 1,1,1-trimethyl-N-(trimethylsilyl)silanaminide", "sodium 2,5-dioxopyrrolidin-1-ide", "lithium diphenylphosphanide", "sodium nitromethanide". A bond drawn from the metal to such an atom is read as the same salt, and the number of anions is given: "magnesium bis(N-ethylethanaminide)", "calcium di(cyclopenta-2,4-dien-1-ide)".
- Amides rank in the order of their acids: "N-(methanesulfonyl)acetamide" (was "N-acetylmethanesulfonamide"), "4-[(methylcarbamoyl)amino]benzene-1-sulfonamide" (was "N-methyl-N′-(4-sulfamoylphenyl)urea"), "N-(propan-2-ylidene)acetamide" (was "N-acetylpropan-2-imine"), "ethyl acetylcarbamate" (was "ethyl acetamidoformate"). A nitrate is an ester and comes before them: "2-acetamidoethyl nitrate" (was "N-[2-(nitrooxy)ethyl]acetamide").
- N-Nitroso compounds: "N-ethyl-N-nitrosourea" (was "1-ethyl-2-oxohydrazine-1-carboxamide"), "[methyl(nitroso)amino]acetic acid" (was "(1-methyl-2-oxohydrazin-1-yl)acetic acid").
- Ureas, thioureas and guanidines joined by a chain, or beside phosphorus and silicon: "N,N″-(ethane-1,2-diyl)bis(N′-methylthiourea)" (was "3,8-disulfanylidene-2,4,7,9-tetraazadecane"), "N,N‴-(butane-1,4-diyl)diguanidine" (was "N-(4-carbamimidamidobutyl)guanidine"), "N-[2-(diphenylphosphinoyl)ethyl]-N′-phenylthiourea" (was "diphenyl{2-[(phenylcarbamothioyl)amino]ethyl}-λ⁵-phosphanone").
- Guanidines keep the configuration of a C=N bond that is drawn, "(E)-N,N-dimethyl-N″-nitroguanidine" (was "[(E)-amino(dimethylamino)methylidene]nitramide"), and so do cyanamides: "[(E)-3-methyl-1,3-thiazolidin-2-ylidene]cyanamide" (was "{[(E)-3-methyl-1,3-thiazolidin-2-ylidene]amino}methanenitrile").
- Which of several ester groups names the compound: "benzyl 2-[(tert-butoxycarbonyl)amino]propanoate" (was "tert-butyl [1-(benzyloxy)-1-oxopropan-2-yl]carbamate"), "3,4,5-tris(acetyloxy)-6-[(acetyloxy)methyl]oxan-2-yl acetate" (was "[3,4,5,6-tetrakis(acetyloxy)oxan-2-yl]methyl acetate").
- Compounds of silicon, tin, boron and phosphorus: a nitrogen chain comes first, "(Ξ)-phenyl[4-(trimethylsilyl)phenyl]diazene" (was "trimethyl{4-[(Ξ)-phenyldiazenyl]phenyl}silane"), then the atom of the hydride with more groups, "{2-[ethyldi(methyl)silyl]ethyl}tri(methyl)silane" (was "1-[ethyldi(methyl)silyl]-2-(trimethylsilyl)ethane"). Silanols end in "ol": "1,1,3,3-tetramethyldisiloxane-1,3-diol" (was "(1,3-dihydroxy-1,3,3-trimethyldisiloxanyl)methane"). A phosphane oxide beside a sulfone is a phosphanone, as it is alone: "[2-(methanesulfonyl)ethyl]di(phenyl)-λ⁵-phosphanone".
- Hydrides of the heavier elements: "stannane", "distannane", "distibane", "λ⁵-phosphane" (these had no name), "triethyl-λ⁵-arsane" (the "λ⁵" was left out, which makes it another compound).
- Ions with several charges on nitrogen: "pyridin-1-ium-4-aminium" (was "4-azaniumylpyridin-1-ium"), "2-(piperidin-1-ium-4-yl)ethan-1-aminium" (was "[2-(piperidin-1-ium-4-yl)ethyl]azanium").
- The order of prefixes: letters first, and only then locants: "3-(2-chlorophenyl)-4-(4-chlorophenyl)pyrrolidine" (was "3-(4-chlorophenyl)-4-(2-chlorophenyl)pyrrolidine"). "adamantan-1-yl" stands under a: "5-(adamantan-1-yl)-2-bromobenzoic acid" (was "2-bromo-5-(adamantan-1-yl)benzoic acid").
- Low locants: a double bond before a triple bond, "hex-1-en-5-yne" (was "hex-5-en-1-yne"); in a ring, Z double bonds before E, "(1Z,5E)-cyclododeca-1,5-diene".
- Side bridges are numbered from the highest bridgehead: "15-chlorotetracyclo[5.5.2.2²,⁶.1⁸,¹²]heptadecane" (was "17-chlorotetracyclo[5.5.2.2²,⁶.1⁸,¹²]heptadecane").
- "2-methyl-1H-perimidine" (was "2-methyl-1H-benzo[de]quinazoline"); "4-([1,1′-biphenyl]-4-carboxamido)benzoic acid" (was "4-([1,1′-biphenyl]-4-ylcarboxamido)benzoic acid").
- An amide with a group on its nitrogen atom, beside a senior class: "[2-(N-methylacetamido)ethyl]boronic acid" (was "N-(2-boronoethyl)-N-methylacetamide"), "3-(N-methylacetamido)propanoyl chloride" (was "N-(3-chloro-3-oxopropyl)-N-methylacetamide"), "4-[N-(chloromethyl)acetamido]benzoic acid" (was "4-[acetyl(chloromethyl)amino]benzoic acid"). Thioamides follow the same rule: "(ethanethioamido)acetic acid" (was "[(ethanethioyl)amino]acetic acid").
- Guanidine and amidine groups: "2-amino-5-(carbamimidoylamino)pentanoic acid" (was "2-amino-5-carbamimidamidopentanoic acid"), "4-[(N-methylcarbamimidoyl)amino]benzoic acid" (was "4-{[imino(methylamino)methyl]amino}benzoic acid"). The configuration of their C=N bond is given where it is drawn.
- Names with "di" or "bis" keep the configuration of their parts: "(2S,2′S)-N,N′-(ethane-1,2-diyl)bis(2-chloropropanamide)" (was "(2S)-2-chloro-N-{2-[(2S)-2-chloropropanamido]ethyl}propanamide"), "1,1′-oxybis{4-[(1Ξ)-prop-1-en-1-yl]benzene}" (the "1Ξ" was missing).
- Ketenes: "ethenone" (was "ethenal"), "cyclohexylidenemethanone" (was "cyclohexanecarbaldehyde"). Arynes: "1,2-didehydrobenzene" (was "cyclohexa-3,5-dien-1-yne").
- Cyanides of sulfur and phosphorus acids: "diethyl phosphorocyanidate" (was "diethyl cyanophosphonate"), "morpholine-4-sulfonyl cyanide" (was "(morpholine-4-sulfonyl)methanenitrile"), "N,N-dimethylsulfamoyl cyanide" (had no name). Cyanamides: "hydroxy(methyl)cyanamide" (was "[hydroxy(methyl)amino]methanenitrile").
- Phosphorus: "P,P-dimethylphosphinic amide" (was "aminodi(methyl)-λ⁵-phosphanone"), "triethyl-λ⁵-phosphanol" (was "[diethyl(hydroxy)-λ⁵-phosphanyl]ethane"), "3-(oxophosphanyl)propanoic acid" (was "3-phosphinoylpropanoic acid"), "3,3-bis(phosphanyl)propanoic acid" (was "3,3-diphosphanylpropanoic acid", which has two phosphorus atoms in a row).
- Sulfur on nitrogen: "N-(methylsulfanyl)aniline" (was "[(methylsulfanyl)amino]benzene"), "N-chloro-N,N′,N′-trimethylsulfuric diamide" (was "[chloro(dimethylsulfamoyl)amino]methane"), "4-(ethenesulfonyl)benzoic acid" (was "4-(ethenylsulfonyl)benzoic acid").
- "dichlorosilane", "chlorodisiloxane" and "hexachlorodisiloxane", which had no name.
- An ester of three acid groups and two alcohols: "1-ethyl 2,3-dimethyl propane-1,2,3-tricarboxylate" (was "3-ethyl 1,2-dimethyl propane-1,2,3-tricarboxylate"). The chain of an unsaturated acyl group: "3-(2-methylprop-2-enamido)propanoic acid" (was "3-(2-methylidenepropanamido)propanoic acid").
- Charges that a name had lost: "3-(2,2,2-trimethylhydrazin-2-ium-1-yl)propanoate" (was "3-(2,2,2-trimethylhydrazin-1-yl)propanoate"), "disodium 3-sulfinatopropanoate" (was "disodium 3-sulfinopropanoate"), "5-(4-carboxyphenyl)dibenzo[b,d]thiophen-5-uide" (was "5-(4-carboxyphenyl)-4H-5λ⁴-dibenzo[b,d]thiophen-4-ide"). "2-[(pyridin-1-ium-1-yl)amino]benzoate" had been given two pyridine rings.
- R and S in the names of some thio, seleno and telluro acids, their salts, anhydrides, radicals and ions of carbon were those of a related compound: "(2R)-3-methoxy-2-methyl-3-oxopropanethioic S-acid" (was "(2S)-3-methoxy-2-methyl-3-oxopropanethioic S-acid"). For the same reason trans-azoxybenzene is now "(Z)-diphenyldiazene oxide" (was "(E)-diphenyldiazene oxide", the letter of the diazene without its oxygen atom).
- Metals: "chloridohydridozinc(II)" (was "chloridozinc(I)"), "diaquadichloridoiron(II)" (was "dichloridodihydroxidoiron(IV)"), "tetrakis(N-methylmethanaminido)titanium(IV)" (was "tetrakis(N-methylmethanamine)titanium(0)"), "(2,5-dioxopyrrolidin-1-ido)silver(I)" (was "(pyrrolidine-2,5-dione)silver(0)"), "magnesium hydride" and "aluminium hydride" (had no name).
- "tetrachloromethane", with "carbon tetrachloride" as its usual name; "4-methyl-1,2,4-oxadiazolidine" (was "4-methyltetrahydro-1,2,4-oxadiazole"); "1-(cyclohex-1-en-1-yl)cyclohex-1-ene" (was "2,2′,3,3′,4,4′,5,5′-octahydro-1,1′-bi(cyclohexene)").
- Salts: "calcium bis(methoxyacetate)" (was "calcium dimethoxyacetate", the salt of another acid), "(1-methylpyridin-1-ium bromide)—ethanol (1/1)" (was "bromide—1-methylpyridin-1-ium—ethanol (1/1/1)"). A salt drawn as two like units is named once.
- Nitro groups, azides, diazo groups and N-oxides drawn with five bonds on the nitrogen atom have names: "nitrobenzene", "azidoethane".
- An atom drawn with more bonds than it can have, such as a carbon atom with five, gives no name. The name used to leave one of its groups out.
- The components of a mixture stand in the order of their seniority, not of the drawing: "acetonitrile—pyridine—oxolane (1/1/1)" (was "oxolane—pyridine—acetonitrile (1/1/1)").

Name to Structure:

- All of the names above, and nearly all of the older ones they replace.
- A group without a locant on an imine is on its carbon atom: "phenylmethanimine", "(4-chlorophenyl)methanimine". It used to be put on the nitrogen atom.
- "LDA", "LiHMDS", "NaHMDS", "KHMDS", "LiTMP", "lithium anilide", "magnesium bis(diisopropylamide)", "sodium saccharin", "ammonium dinitramide".
- Nitro-, cyano-, hydroxy- and aminoguanidines: "N-methyl-N′-nitroguanidine", "N″-cyano-N-methylguanidine", "N″-hydroxyguanidine".
- Tin and lead compounds by their usual names: "dibutyltin dichloride", "triphenyltin hydride", "allyltributyltin", "hexamethylditin", "bis(tributyltin) oxide", "tetraethyllead". The charge of "trimethylstannanide" is on the tin atom; it used to be put on a carbon atom.
- Side bridges by the same rule as above. A published name that numbered them another way is read as another compound than its authors meant.
- Two groups that are counted: "1,2-disulfanylethane", "2,3-disulfanylbutanedioic acid", "1,2-diphosphanylbenzene" have two sulfanyl or phosphanyl groups, by their two locants.
- Many usual ways of writing a name that had been drawn as another compound:
  - groups without brackets: "3-(cyanomethylamino)propan-1-ol", "ethoxymethoxyethane", "N-hydroxyethylurea", "bromoethynylcyclohexane";
  - "4-chlorothiophenol", "3-methylthioanisole", "4-methoxythiobenzamide";
  - a group with "N" or "N′" on one of two amides: "N-methylbenzene-1,2-dicarboxamide" and "N-methyl-N′-phenylbenzene-1,2-dicarboxamide" had it on both;
  - two rings joined: "2,2′-biimidazole", "3,3′-biindole", "9,9′-bifluorene" (had a double bond between the rings), "2,2′-dichloro-5,5′-bipyridine", "5,5′-bipyridine-2,2′-dicarboxylic acid" (had the groups in other places);
  - "4,4′-oxybis(methylbenzene)", "4,4′-sulfonylbis(methylbenzene)", "N1,N1′-(ethane-1,2-diyl)bis(ethane-1,2-diamine)";
  - amines, ureas and amino acids: "ethylmethylpropylamine", "ethylpiperazine", "6-ethyladenine", "dicyclohexylurea", "diethylthiourea", "p-chlorophenylalanine", "aminohexanoic acid";
  - esters written as one word: "ethylacetate", "methylbenzoate", "diethylmalonate" had been drawn as ions of other acids; "dimethylphthalate", "diethylmaleate" were not read;
  - ketones: "2-bromo-4′-methylacetophenone", "2-phenylacetophenone"; acids: "phenylpropionic acid", "phenylbutyric acid";
  - "tris(hydroxymethyl)aminomethane", "diazoaminobenzene", "diphenylphosphoryl azide", "ethyl diethylphosphonoacetate", "tetraethylammonium tribromide", "sodium diacetate", "iodine chloride".
- Typed names take every way of reading that published names had already: an ester with a hyphen for its space, "ethyl-2-(4-chlorophenyl)acetate", "dimethyl-2-oxosuccinate". "diethyl-2-oxopropylphosphonate" had been drawn as an ion, and "methyl-N-phenylcarbamate" as the carbamate of a cresol.
- "diphenylphosphinic amide", "dimethylphosphinothioic amide" and "diphenylborinic amide" have their groups on phosphorus or boron, not on nitrogen. "methyl-n-butylamine" is N-methylbutan-1-amine (it was read as pentan-2-amine).
- A name that fits several compounds is not drawn as one of them any more: "fluorophenylalanine", "methylbenzotriazole", "hydroxypropyl methacrylate", "aminobutyric acid", "chloropropionic acid". With a locant they are read.
- A name that puts a group on a nitrogen atom the compound does not have, such as "N′-methylbutanamide", is not read. The group used to be left out. "N,N′-dimethylformamide", a common slip, is read as N,N-dimethylformamide (it was read as N-methylformamide). "4-(N-methyl)benzoic acid" is not read either (it was read as 4-methylbenzoic acid).
- Salts of usual names keep their configuration: "(2S,4R)-4-hydroxyproline methyl ester hydrochloride", "(2S,4R)-4-fluoroproline hydrochloride".
- Groups without brackets keep the configuration stated before them: "(4R,6R)-6-acetoxymethyl-2,2-dimethyl-4-(2-hydroxyethyl)-1,3-dioxane".
- Names that were not read: "2,4-di-tert-pentylphenol", "isohexyl bromide", "dimethyl 3,3′-oxybis(2-methylpropanoate)", "N,N′-diphenylethane-1,2-diimine", "tert-butyl peroxybenzoate", "3-aminopropyltriethoxysilane", "sodium triethylsilanolate", "1,4-phenylenebis(boronic acid)", "4,4′-oxybis(methoxybenzene)", "hexaaquacobalt(II)", "bis(N-methylmethanaminido)zinc(II)", "triethylaluminium", "boron triiodide".
- A single letter of another alphabet, typed as a name, closed Formula. It no longer does.

Drawings, SMILES and names:

- A hydrogen atom drawn on a wedged or hashed bond, as is usual at the ring junctions of steroids, shows the configuration of the atom it is on. The name had left out the R or S of every such atom; now it gives them: `[H][C@](C)(O)CC` is "(2R)-butan-2-ol" (was "butan-2-ol"). A wavy bond to a hydrogen atom beside a double bond gives "Ξ".
- Hydrogen atoms drawn as atoms on phosphorus, arsenic, sulfur, selenium or iodine are counted: `C[As](C)(C)([H])[H]` is "trimethyl-λ⁵-arsane" (was "trimethylarsane"), `[H]I(C)[H]` is "methyl-λ³-iodane" (was "iodomethane").
- A compound has one name however its charges are drawn: a phosphane oxide as P⁺–O⁻, a sulfone as S²⁺ with two O⁻, an isocyanide as "CN#C". These drawings had no name.
- Hydrogen atoms on tin, lead, antimony, bismuth and other metals are kept, those written in SMILES and those a name brings: `CCCC[SnH](CCCC)CCCC`, `Cl[ZnH]`, "diethylstannane".

Not covered yet: rings such as uracil, whose ketone groups bring hydrogen atoms with them, are named "1,3-dihydropyrimidine-2,4-dione"; IUPAC writes these hydrogen atoms after the locants of the ketones. Oxalic acid and its kin have systematic names. The configuration of a ligand is not stated in the name of a metal complex. The other languages keep their wording for the new salts where they have none of their own.

## 0.0.193

Configuration that earlier versions left out of a name, or lost in reading one, is kept now: centres on sulfur, phosphorus and nitrogen, centres that only the configuration around them makes (r and s), and axes, as in allenes and crowded biaryls (M and P). Of the 66 preferred names of the IUPAC recommendations of 2013 that lost a descriptor in 0.0.191, 58 come back letter for letter.

Structure to Name:

- Centres on sulfur, phosphorus and nitrogen: "(S)-2-methylpropane-2-sulfinamide", "1-[(S)-methanesulfinyl]-4-methylbenzene", "(S)-(ethyl methyl phenyl phosphate)", "S-methyl (R)-[methyl(phenyl)phosphinothioate]", "(R)-ethyl(methyl)(phenyl)sulfanium chloride", "(R)-N-ethyl-N-methylaniline N-oxide". Where the letter could be taken for a carbon atom's, the rest of the name is enclosed: "(S)-(pentane-2-sulfinamide)", "(S)-(butan-2-yl ethyl methylphosphonate)".
- r and s, for a centre between two branches that differ only in configuration: "(1r,4r)-4-ethylcyclohexan-1-ol" (the trans isomer), "(3R,4s,5S)-3,5-dichloroheptan-4-ol". Xylitol and ribitol are told apart by them, and have their usual names beside the systematic one.
- Axes: "(2M)-hexa-2,3-diene", "(1M)-[1,1′-binaphthalene]-2,2′-diol" (known as (R)-BINOL), "[(1P)-[1,1′-binaphthalene]-2,2′-diyl]bis(diphenylphosphane)" (known as (S)-BINAP). Draw one wedged or hashed bond at the axis, in one of the two rings; each ring needs a group beside the axis.
- A double bond that joins a group has its descriptor in front, with those of the parent: "(3Z)-3-ethylidene-5-methylhexan-2-one" (was "3-[(Z)-ethylidene]-5-methylhexan-2-one"), "(2Z)-2-benzylidenecyclopentan-1-one", "(1Z,2E)-1,2-diethylidenecyclohexane". On a nitrogen atom it stays with its group.
- A double bond that has two forms only because of the centres beside it: "(3seqCis,5R)-5-bromo-4-[(1S)-1-bromopropyl]hept-3-ene" (the "3seqCis" was left out).
- Double bonds side by side in a large ring keep their descriptors: "(1E,3E)-cycloicosa-1,3-diene".
- Two like parts with configuration in a ring are named together: "(1R,1′R,3S,3′S)-3,3′-oxydi(cyclohexan-1-ol)" (was "(1R,3S)-3-[(1S,3R)-3-hydroxycyclohexyloxy]cyclohexan-1-ol").
- "di", "tri" and "bis", "tris" follow the IUPAC rule throughout. A group whose name begins with a number word is set off by marks: "tri(decyl)phosphane" (was "tridecylphosphane", which is another compound), "1,4-di(dodecyl)benzene", "trihexyl(tetradecyl)phosphanium". A group without substituents takes "di" even where its name has locants or a descriptor: "ethane-1,2-diyl di(prop-2-enoate)", "N,N-di[(2S)-butan-2-yl]acetamide" (both had "bis").
- Partial esters of the thiophosphoric acids, and their salts, have their class names: "S-benzyl O,O-diethyl phosphorodithioate", "sodium O,O-diethyl phosphorothioate".
- Marks in the names of esters: "S-(2-hydroxyethyl) ethanethioate" (was "S-2-hydroxyethyl ethanethioate"), "propan-2-yl methylphosphonofluoridate" (was "(propan-2-yl) methylphosphonofluoridate"). A substituted ring before "oxy" is enclosed when it has a descriptor too: "4-{[(1r,4r)-4-methylcyclohexyl]oxy}benzoic acid".
- "ethenylidene" as a group: "4-ethenylideneheptane" (the longer chain comes before the double bonds; was "3-propylhexa-1,2-diene").
- "[1,1′-bi(cyclopentan)]-2-ol", without the "e" before "-2-ol".

Name to Structure:

- All of the names above, and the same compounds as other authors write them: "(R)-1,1'-bi-2-naphthol", "(S)-BINAP", "(R)-hexa-2,3-diene", "trans-4-ethylcyclohexan-1-ol", "(Rp)-O-ethyl O-phenyl methylphosphonothioate", "2-[(S)-(4-methoxybenzyl)sulfinyl]-1H-benzimidazole".
- The ester of a diol and one acid is a ring: "ethane-1,2-diyl carbonate", "propane-1,3-diyl sulfate", "1,1'-binaphthyl-2,2'-diyl hydrogen phosphate". Such names were read as open chains with a charge.
- "1,1'-bi-2-naphthol" and names like it have the group on both rings; one of the two used to be lost.
- "bi(cyclohexyl)", "4,4'-dipropyl-1,1'-bi(cyclohexyl)".
- Older words for the piece between two like parts: "4,4'-isopropylidenediphenol", "4,4'-ethylidenebisphenol", "1,1'-vinylidenebis(4-chlorobenzene)", "3,3'-benzylidenebis(1H-indole)"; and for the groups on it: "4,4'-(2,5-diisopropyl-1,4-phenylene)dibenzaldehyde", "3,3'-(1-isopropyl-1H-pyrazole-3,5-diyl)dianiline".

SMILES:

- The marks of sulfur and phosphorus centres ("[S@]", "[P@@]") are read and written.
- Double bonds side by side in a large ring keep their marks ("C1CCCCCCCCCCCCCCC/C=C/C=C/1"); one of the two used to become unspecified, as in many macrolides.

Helicenes, and planar chirality as in ferrocenes and cyclophanes, are still named without a descriptor. The other languages keep their former wording where they have no marks for "di(…)".

## 0.0.192

Phane names, the IUPAC names for rings joined into a large ring or a long row, are given and read; and the charge of a metal salt stays where it is drawn.

Structure to Name:

- Rings that are members of a larger ring (cyclophanes): "1,6(1,4)-dibenzenacyclodecaphane", "3,6,10,13-tetraoxa-1,8(1,3)-dibenzenacyclotetradecaphane", "1,5(1,4)-dibenzenacyclooctaphane-1²-carboxylic acid". These had von Baeyer names ("tricyclo[…]") or none.
- Rows of four or more rings, seven or more members long, with at least one aromatic ring: "2,4,6-trithia-1,7(1),3,5(1,4)-tetrabenzenaheptaphane", "1,7(2),3,5(2,5)-tetrathiophenaheptaphane", "2,4,6-trioxa-1,7(1),3,5(1,3)-tetrabenzenaheptaphane-1⁴,7⁴-diamine". IUPAC puts these names before the substitutive and multiplicative ones. A row is not used where its chain holds the senior group of the compound, so an amide in the chain is still named as an amide.
- Phanes as groups: "1,7(1),3,5(1,4)-tetrabenzenaheptaphan-1⁴-yl acetate".
- Seven or more like rings joined directly: "1,7(1),2,3,4,5,6(1,4)-heptabenzenaheptaphane"; up to six are still a ring assembly ("sexiphenyl").
- Salts with the charge on sulfur, selenium or tellurium beside a hydroxy group or an acid: "sodium 4-hydroxybenzene-1-thiolate" (was "sodium 4-sulfanylphenolate", the wrong atom), "potassium 2-hydroxyethane-1-selenolate", "disodium 2-sulfidobenzoate", "sodium 2-carboxybenzene-1-thiolate".
- The configuration of the double bond in a large ring with a heteroatom, or in a large bridged ring, is now cited where the ring is a group as well: "[(5E)-2,3,4,7,8,9-hexahydrooxonin-2-yl]acetic acid" (the "5E" was left out).
- The other languages name these structures without phanes, as before.

Name to Structure:

- All of the phane names above, with their raised locants typed raised ("1⁴") or on the line.
- The older names "[2.2]paracyclophane", "4-nitro[2.2]paracyclophane", "[3.3]metacyclophane", "[10]paracyclophane", with their own numbering.
- "-selenolate" and "-tellurolate" salts; "sodium ascorbate".
- A name that gives a locant to a nitrogen atom the compound does not have ("N5-methylbenzene-1,4-diamine") is no longer read; the group used to be dropped without a word.

## 0.0.191

Esters and halides of imidic and hydrazonic acids have their IUPAC names of 2013 now, whatever stands on the nitrogen atom, and are read under their older names too. In the collection of published names 85 more are read (32,475 to 32,560, of 35,382).

Structure to Name:

- Imidic esters with a group on nitrogen: "ethyl N-phenylethanimidate", "methyl N-(4-methylphenyl)propanimidothioate", "propan-2-yl N-cyanopyridine-3-carboximidate" (these were named as derivatives of the hydrocarbon). Two or more alike groups are named together: "diethyl N¹,N⁴-diphenylbutanediimidate". An acid on the nitrogen atom of a ring: "methyl morpholine-4-carboximidate".
- Hydrazonic esters: "ethyl (Ξ)-N-phenylpropanehydrazonate".
- Imidoyl halides, cyanides and azides, with the configuration of the C=N bond: "(Z)-N-hydroxypropanimidoyl chloride" (a hydroximoyl chloride; was "{chloro[(Z)-hydroxyimino]methyl}…" on a ring), "(Ξ)-N-phenylbenzenecarbohydrazonoyl chloride", "N-phenylmorpholine-4-carboximidoyl fluoride". Beside a carboxylic ester or an amide the cyanide stays a "cyano" group: "2-cyano-2-[(Ξ)-ethoxyimino]acetamide".
- The same for carbonic acid: "N-hydroxycarbonimidoyl dibromide", "diethyl N-hydroxycarbonimidodithioate", "ethyl N-phenylcarbonochloridimidothioate", "N-phenylcarbonohydrazonoyl dichloride".
- The groups as prefixes: "3-(C-methoxycarbonimidoyl)benzoic acid", "3-(C-methoxy-N-phenylcarbonimidoyl)benzoic acid", "3-carbonochloridimidoylbenzoic acid", and "ethanimidoyl" or "benzenecarboximidoyl" for a group with =NH on any atom (were "1-iminoethyl" and "imino(phenyl)methyl").
- Silyl groups on an amide's, urea's or imine's nitrogen atom: "N-(trimethylsilyl)propanamide", "N,N′-bis(trimethylsilyl)urea", "trimethylsilyl N-(trimethylsilyl)ethanimidate" (known as BSA), "1,1,1-trimethyl-N-(propan-2-ylidene)silanamine". The last two had no name.
- Russian names for this family: "этил-N-фенилэтанимидат", "N-фенилкарбонимидоилдихлорид". The other languages show these names in English for now.

Name to Structure:

- Names built on the usual names of the acids: "ethyl acetimidate", "methyl benzimidate hydrochloride", "ethyl nicotinimidate", "dimethyl adipimidate", "methyl thiobenzimidate", "S-ethyl N-phenylthioacetimidate".
- "Benzohydroximoyl chloride", "acetohydroxamoyl chloride", "N-phenylbenzohydrazonoyl chloride", "N-phenylacetimidoyl chloride", "N-hydroxycyclopropanecarbonimidoyl chloride".
- "N,O-bis(trimethylsilyl)acetamide" and its trifluoro form.
- Amidines and amide oximes named on an acid's usual name: "benzamidine", "N,N-dimethyl-N′-phenylformamidine", "2-phenylacetimidamide", "N-phenylpicolinimidamide", "4-chlorobenzamidoxime".
- Salts of an amine or amidine under its usual name: "benzylamine sulfate", "triethylamine acetate", "formamidine acetate".
- Hydroxamic acids named on the parent: "4-chlorobenzenecarbohydroxamic acid", "propanehydroxamic acid".
- "(Methylcarbamoyloxy)" inside a longer name.

## 0.0.190

Thiocarbamates, dithiocarbamates, xanthates and their relatives have their IUPAC names of 2013 now, as esters, salts, halides and amides of carbamic and carbonic acids, and are read under their older names too. In the collection of published names 25 more are read (32,450 to 32,475, of 35,382).

Structure to Name:

- Thio, dithio and seleno esters of carbamic acids: "S-ethyl phenylcarbamothioate", "O-ethyl phenylcarbamothioate", "ethyl dimethylcarbamodithioate", "S-ethyl piperidine-1-carbothioate" (these were named as derivatives of the hydrocarbon, for example "[(ethoxycarbonothioyl)(methyl)amino]benzene"). The letter is given where two different atoms could carry the group, and left out where both are alike.
- Their acids and salts: "dimethylcarbamothioic S-acid", "sodium diethylcarbamodithioate".
- Two or three carbamates on a common centre are named together: "dimethyl (ethane-1,2-diyl)dicarbamate", "di-tert-butyl [oxydi(ethane-2,1-diyl)]dicarbamate", "diethyl (ethane-1,2-diyl)bis(carbamodithioate)"; and the esters of a diol: "ethane-1,2-diyl bis(dimethylcarbamodithioate)".
- Thiuram sulfides are diamides of dicarbonic acid: "N¹,N¹,N³,N³-tetraethyl-2-dithioperoxy-1,3-dithiodicarbonic diamide".
- Esters and salts of thiocarbonic acids: "O,S-diethyl carbonodithioate", "dimethyl carbonotrithioate", "potassium O-ethyl carbonodithioate" (a xanthate).
- Chloroformates are "ethyl carbonochloridate", carbamoyl chlorides "N,N-dimethylcarbonochloridic amide", and the matching thio compounds, fluorides, cyanides and azides go the same way: "O-ethyl carbonochloridothioate", "phenylcarbamothioyl cyanide", "tert-butyl carbonazidate". A chloride on the nitrogen atom of a ring stays "piperidine-1-carbonyl chloride".
- Imidic forms: "benzyl carbamimidothioate" (an S-benzylisothiourea) with any group on nitrogen, "dimethyl N-cyanocarbonimidodithioate", "N-phenylcarbonimidoyl dichloride", "N,N,N′-trimethylcarbamimidoyl chloride".
- A carbamate that has to be a prefix is written "[(tert-butoxycarbonyl)amino]" and no longer "(tert-butoxycarboxamido)".
- "[(Benzyloxy)carbonyl]", "[bis(benzyloxy)phosphoryl]": the benzyloxy group is enclosed (were "benzyloxycarbonyl" and "dibenzyloxyphosphoryl").
- Simple groups that stand side by side without numbers are each enclosed after the first one, halogens included, with "di" and "tri" outside the marks: "chloro(fluoro)acetic acid", "[bromodi(fluoro)methyl]benzene", "fluoro(phenyl)methanol" (was "fluorophenylmethanol", which could also mean a ring with the fluorine atom on it).
- The two acids of a mixed anhydride are put in order by their letters alone.

Name to Structure:

- The older words are read: thiocarbamate and dithiocarbamate, thiono- and thiolocarbamate, xanthate, dithio- and trithiocarbonate, thiuram disulfide, thiocarbamoyl chloride, chlorothioformate, dithiocarbazate, dithioimidocarbonate, isothiourea.
- A thiocarbamate or thiocarbonate named without O or S gives both esters, with "and/or" between them.
- "4-Phenylsemicarbazide" and "4-phenylthiosemicarbazide" are read with the phenyl group on the amide nitrogen atom. They came out as the 1-phenyl compounds before.
- Dicarbamates are read with the ester groups and the centre written together: "dibenzyl(hexane-1,6-diyl)dicarbamate".

Other languages: the Russian names of these compounds are translated ("S-этилфенилкарбамотиоат"). The other seven languages keep their usual words for chloroformates and carbamoyl chlorides, and show the thio names in English for now.

## 0.0.189

Rows of three and more like rings (terphenyls, terpyridines, terthiophenes and so on) have one name now, as the IUPAC recommendations of 2013 give it, and are read in every usual spelling. In the collection of published names 145 more are read (32,305 to 32,450, of 35,382).

Structure to Name:

- Three to ten like rings in a row are named as one parent, with composite locants, in which the raised figure is the place and the figure before it is the number of the ring: "1¹,2¹:2⁴,3¹-terphenyl" (was "1,4-diphenylbenzene"), "2⁴-methyl-1²,2²:2⁶,3²-terpyridine", "1⁵-chloro-1²,2²:2⁵,3²-terthiophene", "[1¹,2¹:2⁴,3¹-terphenyl]-1⁴,3⁴-dicarboxylic acid" (was "4,4′-(1,4-phenylene)dibenzoic acid").
- In a branched assembly the row with the senior groups is the parent, then the longest one: "2⁵-phenyl-1¹,2¹:2³,3¹-terphenyl" (was "1,3,5-triphenylbenzene").
- Nitrogen atoms on such a row carry the ring and the place: "N¹⁴-ethyl-N³⁴-methyl[1¹,2¹:2⁴,3¹-terphenyl]-1⁴,3⁴-diamine".
- A ring assembly with groups of its own can be the centre of a multiplicative name: "3,3′-(2,2′-dimethyl[1,1′-biphenyl]-4,4′-diyl)dipropanoic acid".
- "[1,1′-Biphenyl]-4-yl" and groups like it are put in alphabetical order under "b" and no longer under "y": "4-([1,1′-biphenyl]-4-yl)-2-chloropyridine".
- Two unlike amides on biphenyl are named together: "N⁴-ethyl-N⁴′-methyl[1,1′-biphenyl]-4,4′-dicarboxamide". Sulfonyl groups on biphenyl have lost a stray "e".
- A chain with an amide or amine at each end is no longer cut in the middle: "N¹,N⁶-diphenylhexanediamide" (was "2,2′-(ethane-1,2-diyl)bis(N-phenylacetamide)").

Name to Structure:

- Ring assemblies with composite locants, also written "1(1),2(1):2(4),3(1)-", with primed locants, or with "o-", "m-" and "p-": "4″-fluoro-1,1′:4′,1″-terphenyl", "p-quaterphenyl", "4′-methylterpyridine", "α-terthienyl".
- Centres put together shell by shell, as ChemDraw writes them: "4,4′-(((1,3-phenylene)bis(methylene))bis(oxy))dibenzaldehyde".
- Amides of dicarboxylic acids by their usual names: "malonamide", "N,N′-diphenyladipamide", "N,N′-diethyloxalamide".
- Rings joined to a chain the way Chemical Abstracts does it, "3-chloropyridine-4-methanol", and groups without their marks, "furan-2-ylmethanesulfonamide".

## 0.0.188

Phosphorus names, nucleosides and phospholipids as papers write them. In the collection of published names 748 more are read (31,557 to 32,305, of 35,382). Some names that used to be read as another compound are put right. Structure to Name gives the same names as before.

Name to Structure, phosphorus:

- Phosphonates, phosphinates, phosphates, phosphites, phosphoramidates and phosphoramidites, with their sulfur and selenium forms and their chlorides, whichever way the ester groups are written: "diisopropyl (4-bromobenzyl)phosphonate", "diethyl α-hydroxybenzylphosphonate", "2-cyanoethyl N,N-diisopropylchlorophosphoramidite".
- Several acids on one group: "tetraethyl propane-1,3-diylbisphosphonate", "[(propylimino)bis(methylene)]bis(phosphonic acid)".
- Phosphines, their oxides and sulfides, phosphonium salts, cyclotriphosphazenes, and rings such as "phospholanium" and "2-phosphoniaspiro[4.4]nonene".

Name to Structure, nucleosides and lipids:

- Names built on adenosine, guanosine, cytidine, uridine, thymidine and their relatives, with groups on the sugar and the base, deoxy, deaza and aza forms, and phosphates: "5′-O-trityluridine", "2-iodoadenosine 5′-monophosphate", "7-deaza-2′-deoxyadenosine". The configuration of the sugar is drawn.
- Glycerophospholipids: "1,2-dimyristoyl-sn-glycero-3-phosphocholine".
- The bases as groups: "5-(adenin-9-yl)pentanoic acid".

Name to Structure, names that were read as another compound:

- "4-(pyridin-4-ylmethylamino)butanoic acid" has the ring on a CH₂ group; it was read with the ring and a methyl group both on the nitrogen atom.
- "Aminoethanol", "hydroxyethyl methacrylate" and "N-(chloroethyl)aniline" have their group at the far end of the ethyl chain; it was put on the near carbon atom.
- Salts keep the configuration of their acid: "sodium oleate", "maleic acid sodium salt". In a compound with an acid and an alcohol, the acid gives up the hydrogen atom.
- D and L are drawn for tartaric, lactic, malic, mandelic and glyceric acid with their esters and salts, and for menthol, camphor, limonene, biotin, carnitine, ascorbic acid and pantothenic acid. They were left out without a word.
- "cis" and "trans" for two groups on a ring are drawn when a chain has a stereocentre too.

Name to Structure, other forms:

- Acids named with the ring first: "piperazine-1,4-diacetic acid".
- Multiplicative names with an amino or phosphonic acid group on the middle part: "2,2′-(2-amino-1,4-phenylene)diacetic acid".
- "But-2-yl", "biphenyl-4,4′-diol", "hydrazinocarbonyl", "trimethylammonio", and more names of the triflimide ion.
- Names with a hyphen left over from the end of a line ("tetra-hydrofuran"), with hyphens between the groups of an amine ("methyl-phenyl-amino"), or without the hyphen after a locant ("pyrimidin-4yl").
- Not done: thiocarbamic acids and their esters; terphenyl and terpyridine with primed locants; sulfoximines; the configuration of a phosphorus atom.

## 0.0.187

Fusion names in other styles, and a numbering fault in Formula's own names. Name to Structure reads fusion names written with other components, another order of prefixes, another numbering or without their indicated hydrogen. In the collection of published names 2,211 more are read (29,346 to 31,557, of 35,382), and sixteen more names of the Blue Book test set. On the way three faults of Structure to Name came to light and are put right, so some of its names change. Naming a structure and reading a name take about 30 % less time together.

Structure to Name:

- Fixed: the numbering of three fused rings in an angle about a ring of seven or more members, which includes many drugs of the benzodiazepine kind. The orientation of the drawing settles where the numbering starts, before low locants for the heteroatoms (P-25.3.2.3, P-25.3.3.1.1): "1-ethyl-8-fluoro-6-phenyl-4H-[1,2,4]triazolo[4,3-a][1,4]benzodiazepine", not "3-ethyl-7-fluoro-9-phenyl-11H-…"; "6,7-dihydro-5H-dibenzo[a,c][7]annulene", not "10,11-dihydro-9H-…".
- Rings with two unlike heteroatoms between two benzene rings have their preferred names (P-25.2.2.3): "phenoxathiine", "10H-phenoselenazine", "10H-phenoxaphosphinine", "10H-phenoxasiline", "5,10-dihydrophenazaborinine", where the names were built on "dibenzo[b,e]…". Likewise "9H-selenoxanthene", "9H-telluroxanthene", "telluranthrene", and the cations "selenoxanthylium" and "telluroxanthylium".
- Fusion names for rings that had none: three rings that share a nitrogen atom, purine as a component ("3H-imidazo[2,1-i]purine"), the other phenanthrolines, and benzo rings with tellurium, antimony, bismuth or germanium ("2-ethyl-1-benzotellurophene").

Name to Structure:

- Fusion names with their components in another order or of another kind ("4H-benzo[f][1,2,4]triazolo[4,3-a][1,4]diazepine" for a triazolobenzodiazepine), with older components ("4H-thieno[3,2-c]chromene"), with brackets, hyphens and locants set differently ("pyrrolo-[2,3-b]pyridine", `benzo[d](1,2,3)triazole`), and with numbers that belong to the name's own arrangement of the rings.
- Indicated hydrogen left out where it can be in one place only ("1-bromofluorene", "2-chlorobenzo[d][1,3,2]dioxaphosphole"), or given at the wrong nitrogen atom: "2-ethyl-1H-benzotriazole" is the 2H compound. Such a name used to give a nitrogen atom with four bonds.
- Hydro prefixes before the other prefixes, as older names and CAS have them: "1,2,3,4-tetrahydro-1-ethylquinoline".
- Former names of the ring systems above: "phenarsazine", "phenoxaphosphine", "10H-phenoxasilin", "phenoxathiin".
- Spiro names with "indoline", "isoindoline", "chromane" and "indane" as components.
- Phosphorus groups: "2-oxido" and "2-sulfido" on a ring phosphorus atom are P=O and P=S, where they were read as anions; "diphenyl (thiophen-2-yl) phosphine oxide".
- Esters written with a hyphen or nothing for the space: "ethyl-4-(pyridin-3-yl)benzoate", "quinolin-8-yl-2-chloroacetate", "ethylacetate".
- Several groups on benzyl and allyl: "4-(5-bromo-2-methoxybenzyl)morpholine", "1-(1,1-difluoro-2-phenylallyl)-1H-benzimidazole".
- Groups cited with the letter of their nitrogen atom: "tert-butyl N-ethyl-N-(pyridin-3-yl)carbamate", "3-(N,N-diethylsulfamoyl)benzoic acid", "N-benzyl-N-ethylamine"; and Boc, Cbz, Fmoc and Alloc as groups.
- Fixed: "ethylmethylamine" was read as propan-1-amine and "benzylmethylamine" as 2-phenylethan-1-amine; both are amines with two groups on nitrogen.
- A name that an earlier version of Formula gave to one of the wrongly numbered rings is no longer read: its locants do not fit the ring.
- Not done: thiocarbamic acids and their esters, which have no name and are not read; terphenyl and terpyridine with primed locants; bis(phosphonate) esters; "didehydro" names.

## 0.0.186

Name to Structure knows many more of the words chemists use. The published names the app still could not read were mostly not damaged but written in another vocabulary: class names, older group and acid names, CAS habits, common names of reagents and solvents. In the collection of published names 3,302 more are read (26,044 to 29,346, of 35,382), none reads worse, and nine more names of the Blue Book test set are read back. Names in another structure than the published one fell from 491 to 176. Structure to Name is unchanged, but for one compound with two oxane rings, which is now "…bis(oxane)" and no longer "…dioxane".

- Classes of compounds: "ethyl phenyl ether", "allyl alcohol", "benzyl mercaptan", "methyl vinyl ketone", "phenyl disulfide", "cyclohexanone oxime", "diisopropylcarbodiimide", "benzyl pyrophosphate". The configuration stated for a group is drawn: "(1R)-1-phenylethyl diphosphate".
- Amines named by their groups: "dibenzylamine", "N-methyl-1-phenylethylamine".
- About a hundred common names: "putrescine", "phloroglucinol", "triphosgene", "diglyme", "hexamethyldisilazane", "bis(pinacolato)diboron", "Meldrum's acid", and the fatty, dicarboxylic and peroxy acids.
- Older words for groups and rings: "geranyl", "oleyl", "cetyl", "phthalimido", "thien-2-yl", "naphth-1-yl", "tolyl", "anisyl", "tosyl hydrazide", o-, m- and p- forms.
- Locants where CAS or older practice puts them, or leaves them out: "5-hexenol", "1,3-butadiene", "1,4-butanediamine", "6-chloro-9-methylpurine", "[1,2,3]triazol-1-yl", "1,3-dimethyl-2,6-dioxopurin-7-yl".
- Perfluoro groups ("perfluorobutyl iodide"), oxides and sulfides of ring sulfur and phosphorus ("thiophene 1,1-dioxide", "1-phenylphospholane 1-sulfide"), sulfonic esters of diols ("propane-1,3-diyl dimethanesulfonate").
- Salts said in words: "methylamine hydrochloride salt", "benzoic acid sodium salt", "piperazine 2HCl", "pyridine·HCl", "benzylamine TFA salt".
- Primes typed as quotation marks or accents: "2,2’-bipyridine".
- Fixed: a diamine or triamine of a ring with N, N′ locants lost a group ("N,N′-dibenzylbenzene-1,3-diamine" was read with one benzyl group); "4-(diphenylphosphinomethyl)pyridine" was read with the phosphorus atom in the wrong place; "1-phenylphosphindole" was read as a λ⁵ compound; a word in square brackets could be taken for a typed formula.
- How some words are read: "diethyl phosphite" is (EtO)₂P(O)H; "benzyl diphosphate" is the anion, and "benzyl trihydrogen diphosphate" the acid; "anisyl" is methoxyphenyl, but "anisyl alcohol" is methoxybenzyl alcohol; a borane adduct is drawn as two molecules.
- Not done: abbreviations (Boc, Fmoc) inside other names, fusion names written without their indicated hydrogen, nucleotides, and mixed esters of bis(phosphonic) acids.

## 0.0.185

Name to Structure reads names that were damaged on their way from a page. A name copied from a paper or its supporting information often arrives broken at the end of a line, with invisible hyphenation marks in it, or with the number of the compound after it; such a name was not read at all. This was the largest single group among the published names the app could not read: in the collection of published names 3,181 more are read (22,863 to 26,044, of 35,382), none reads worse, and seven more names of the Blue Book test set are read. Only a name that is not read as it stands is repaired, so names that were read before are read exactly as before. Structure to Name is unchanged.

- A break after a hyphen: "4-(pyridin-2- yl)phenol", "5-chloro-2- methyl-1H- indole", "4-chloro-N- (4-fluorobenzyl)aniline".
- Invisible characters: soft hyphens, zero-width spaces and non-breaking spaces inside a name.
- A break inside a word: "2-chloro ethanol", "imida zolidine", "3-(2,2-dichloro vinyl)phenol", "N-(4-fluoro phenyl) acetamide", "4-methylbenzene sulfonamide", "vinyl phosphonic acid". A locant keeps its hyphen: "4-(pyrimidin-2 yl)aniline" is 4-(pyrimidin-2-yl)aniline.
- Spaces in a list of locants and around a hyphen beside a locant: "2, 3-dimethylbutane", "(2Z, 4E)-…", "7 - fluoroindole".
- Spaces at the square brackets of fusion and von Baeyer names: "benzo[b] [1,4] dioxine", "3-azabicyclo [3.1.0] hexane".
- A stray hyphen after a space: "methyl -4-bromobenzoate", "methyl 2 -(4-methoxyphenyl)acetate".
- What stands around the name: the compound's number ("ethyl 4-bromobenzoate 12a", "propyl 3-nitrobenzoate (3b)", "butyl acetate – 12"), parentheses around the whole name, and atom labels of the structure's picture before it.
- The words of an ester or a salt are never joined: "diethyl …phosphonate" stays an ester and "sodium acetate" a salt. A name of two words that would be one compound or another when joined ("phenyl formamide") is left unread.
- Fixed: a name of a thio acid anion that the reader does not know (for one, a "…phosphonofluoridodithioate" with two groups written as one word) sent Name to Structure into endless recursion, which closed the app.
- Not done: a number broken in two ("7,8,9,1 1,12"), names with a letter missing, and the Greek letter λ set apart from its number.

## 0.0.184

Carbohydrate names (P-102). Name to Structure reads the names of sugars with their configuration: D and L for the whole chain, α and β for the anomeric centre of a ring form. Structure to Name gives a monosaccharide drawn with its configuration its usual name. Until now a sugar name was read without configuration ("D-glucose" gave the flat ring of the table), or not at all. In the collection of published names 202 more are read (22,661 to 22,863) and none reads worse.

- Aldoses and ketoses by their retained names (P-102.2): "D-glucose", "L-arabinose", "D-fructose", "D-glyceraldehyde", and the others from the trioses to the hexoses, with "L-rhamnose", "L-fucose" and "D-quinovose". The name alone is the open-chain form: "D-galactose" is (2R,3S,4S,5R)-2,3,4,5,6-pentahydroxyhexanal.
- Ring forms (P-102.3.4): "β-D-glucopyranose", "α-D-mannopyranose", "β-D-ribofuranose", "β-D-fructofuranose"; without α or β the anomeric centre is left without configuration ("D-galactopyranose"). α or β before a name without a ring size means the pyranose: "β-D-glucose".
- Systematic names with configurational prefixes (P-102.3.3, P-102.5): "D-arabino-hex-2-ulose", "2-deoxy-β-D-erythro-pentofuranose", "L-glycero-D-manno-heptose".
- Without D or L only the relative configuration is known: "galactose" is drawn as the D form with the words "or enantiomer"; "DL-arabinose" is the racemate, drawn with "and enantiomer" (P-102.3.7). A meso compound gets no words ("xylitol", "galactitol"). "Glyceraldehyde" alone has no configuration.
- Alditols and acids (P-102.5.6): "D-glucitol" (also "sorbitol"), "D-mannitol", "meso-galactitol", "D-gluconic acid", "D-galacturonic acid", "D-glucaric acid", lactones ("D-glucono-1,5-lactone"), esters and salts ("methyl D-gluconate").
- Deoxy and amino sugars (P-102.5.3, P-102.5.4): "2-deoxy-D-ribose", "6-deoxy-L-mannose", "D-galactosamine", "N-acetyl-D-glucosamine", "2-azido-2-deoxy-…", "2-deoxy-2-fluoro-D-mannose", and two like groups on one carbon atom, "2-deoxy-2,2-difluoro-β-D-erythro-pentofuranose". Glycals: "D-galactal", "3,4-di-O-acetyl-L-rhamnal", also written as "1,5-anhydro-2-deoxy-D-lyxo-hex-1-enitol".
- Glycosides and glycosyl compounds (P-102.5.6.1): "methyl β-D-galactopyranoside", "phenyl 1-thio-β-D-glucopyranoside", "β-D-xylopyranosyl azide", glycosyl halides, phosphates and amines ("β-D-galactopyranosylamine").
- Groups on the oxygen atoms ("O-"), on carbon ("C-") and on nitrogen ("N-"): "methyl 2,3-di-O-methyl-α-D-glucopyranoside", "2,3,4,6-tetra-O-acetyl-α-D-galactopyranosyl chloride", "2-C-methyl-D-erythritol". Acetals on two oxygen atoms: "ethyl 4,6-O-benzylidene-β-D-galactopyranoside", "1,2:5,6-di-O-isopropylidene-α-D-glucofuranose"; cyclic carbonates and silylene groups likewise. Anhydro sugars: "1,6-anhydro-β-D-mannopyranose". A sulfur or selenium atom in place of an oxygen atom: "5-thio-D-glucopyranose". Phosphates: "D-mannose 6-phosphate".
- A glycosyl group on another sugar or in another name: "4-O-β-D-galactopyranosyl-D-glucopyranose", "α-D-glucopyranosyl α-D-glucopyranoside", "1-(β-D-ribofuranosyl)uracil", "9-β-D-arabinofuranosyladenine", "N-(β-D-glucopyranosyl)acetamide", and on carbon ("4-(2-deoxy-β-D-erythro-pentofuranosyl)aniline").
- Names of single compounds now come with their configuration: sucrose, lactose, maltose, cellobiose, trehalose, sorbitol, and the nucleosides adenosine, guanosine, inosine, cytidine, uridine and thymidine with their 2′-deoxy forms.
- The nucleobases with groups on them are read: "1-methyluracil", "9-ethyladenine", "5-bromouracil". A letter locant before the name is a ring nitrogen atom by its number or the amino group: "N9-propyladenine" is 9-propyladenine, "N6-propyladenine" has the group on the amino group. A group on N-7 of a purine base gives the 7H form ("7-ethyladenine"). Also read as groups: "4,4′-dimethoxytrityl", "p-toluoyl", "p-toluenesulfonyl", "phthalimido".
- Structure to Name: a monosaccharide drawn with its whole configuration gets its usual name: "D-galactose", "α-D-mannopyranose", "β-D-ribofuranose", "D-mannitol", "meso-galactitol", "D-mannonic acid", "D-galacturonic acid", "D-glucaric acid", "L-glyceraldehyde". Of two names for one compound the first in the alphabet is given (P-102.4): "D-glucitol", not "L-gulitol". With the words beside the drawing: "DL-mannose", "mannose". The systematic name is unchanged.
- A name of the table of compounds that stands for one configuration is no longer given to a drawing with another one: a nucleoside drawn as the α anomer is not called "adenosine". Drawings without configuration keep the names they had.
- Not done: names of oligosaccharides with arrows ("(1→4)"), sialic acids and other "ulosonic" acids, "…osyluronate" esters, dithioacetals, and usual names for sugars that carry groups (a drawn methyl glycoside gets its systematic name only). The pentitols with a plane of symmetry (xylitol, ribitol) are read but get no usual name, as the app does not yet name the r and s centres that tell them apart. In languages other than English the usual names of ring forms and alditols are not given yet.

## 0.0.183

Names of amino acids and peptides in Name to Structure (P-103). Places on an amino acid are read from numbers, Greek letters and letter locants, and peptides are read from the three-letter symbols of their amino acids. Structure to Name gives the same names as before. In the collection of published names 56 more are read (22,605 to 22,661) and none reads worse.

- Peptides and amino acids written with three-letter symbols (P-103.3.3, P-103.3.4): "Gly-Gly-Gly", "H-Ala-Phe-OH", "Tyr-D-Ala-Gly-Phe-Leu". A symbol is the L form; "D-" before it gives the D form ("Ac-D-Ala-NH2"); "DL-" is read for a single amino acid ("DL-Val"). The group before the first symbol is on the nitrogen atom ("Boc-", "Fmoc-", "Z-", "Ac-", "H-"), the one after the last is on the carbonyl group ("-OH", "-OMe", "-OtBu", "-NH2", "-NHMe", "-ol" for the alcohol, "-H" for the aldehyde). A group on the side chain stands in parentheses: "H-Lys(Boc)-OMe", "Fmoc-Ser(tBu)-OH", "H-Asp(OtBu)-OH", "Fmoc-Cys(Trt)-OH", "H-His(Trt)-OH", "Fmoc-Arg(Pbf)-OH". "MeAla" or "N-Me-Ala" is the N-methyl residue. Rings: "cyclo(Ala-Gly)", "cyclo(-Pro-Phe-)", also with the names of the acyl groups, "cyclo(glycyl-L-prolyl)". The symbols known are those of the twenty common amino acids and aIle, aThr, Abu, Aib, βAla, Cha, Chg, Cit, Dab, Dap, Glp (pGlu), Hcy, Hph, Hse, Hyp, Nle, Nva, Orn, Pen, Phg, Sar, Sec and Tle. Symbols are read with their capitals only ("Ala", not "ala"), so that an ordinary name is not taken for a peptide. The app does not write names in symbols.
- Numbers before an amino acid's name are places on it (P-103.1.2, P-103.2.3). On phenylalanine, tyrosine, tryptophan and histidine they are places on the ring: "4-chloro-L-phenylalanine", "3,5-diiodo-L-tyrosine", "5-hydroxy-L-tryptophan", "1-methyl-D-tryptophan". On the other amino acids they are places on the chain: "3-hydroxy-L-leucine", "4-fluoro-L-proline", "(4S)-4-fluoro-L-proline". These names were not read.
- Greek letters for the carbon atoms of the chain, α being C-2: "β-hydroxy-L-leucine", "β-chloro-D-alanine", "(βS)-β-hydroxy-L-phenylalanine". D and L keep their meaning when a group changes the order of the groups on C-2: "3-chloro-L-alanine" is (2R)-2-amino-3-chloropropanoic acid.
- A group in place of the hydrogen atom of C-2: "α-methyl-L-leucine", "2-methyl-D-serine", "α-methyl-L-proline", "α-methyl-DL-phenylalanine". The amino group, the carboxy group and the side chain are placed as in the amino acid itself.
- Letter locants of the other nitrogen atoms (P-103.2.1): "Nω-nitro-L-arginine" (also "NG-"), "Nτ-benzyl-L-histidine" and "Nπ-benzyl-L-histidine", "N5-propyl-L-glutamine", "N4-benzyl-D-asparagine", "Nin-acetyl-L-tryptophan"; several at once: "Nα,Nτ-diethyl-L-histidine".
- The acyl groups of aspartic and glutamic acid (P-103.2.5): "L-γ-glutamyl-L-alanine", "γ-L-glutamylglycine", "L-α-glutamylglycine", "L-aspartylglycine", "β-D-aspartylglycine". "Aspartyl" and "glutamyl" without a letter are the α groups.
- Esters of one carboxy group of aspartic or glutamic acid (P-103.2.6): "1-ethyl L-aspartate", "4-benzyl D-aspartate", "γ-ethyl L-glutamate", "L-glutamic acid 5-benzyl ester", "α-ethyl γ-benzyl L-glutamate".
- A Greek letter alone before an amino acid's name is the place of the amino group, as in β-alanine: "β-leucine" is 3-amino-4-methylpentanoic acid, "β-phenylalanine" is 3-amino-3-phenylpropanoic acid, and "L-α-alanine" is L-alanine. With a hyphen after the group the letter belongs to the group: "β-phenyl-L-alanine" is L-phenylalanine. D and L are not read with the β isomers, for which they are not defined.
- "L-hydroxyproline" is read as the natural trans-4-hydroxy-L-proline, (2S,4R)-4-hydroxypyrrolidine-2-carboxylic acid, and "D-hydroxyproline" as its mirror image. It was read as 1-hydroxyproline.
- Retained names of chain acids with groups on them: "4-aminobutyric acid", "2-chloropropionic acid", "3-phenylbutyric acid", "2-methylsuccinic acid", "5-aminolevulinic acid", and their amides, nitriles and aldehydes. Only the bare names were read.
- Greek letters for the places on the chain of such an acid, α being the carbon atom next to the carboxy group: "γ-aminobutyric acid", "ε-aminocaproic acid", "α-aminoisobutyric acid", "D-α-aminobutyric acid", "β-hydroxybutyric acid", "α-ketoglutaric acid", "ethyl α-bromoisobutyrate".
- Corrected: "imidazo[1,2-a]pyrimidine" was read as imidazo[1,2-a]pyrazine, with the nitrogen atom of the six-membered ring at position 7 in place of 8. The names of structures were right; only Name to Structure was wrong.
- Corrected: a cage with a three-membered ring on a nitrogen atom that three rings share (2-azatetracyclo[4.3.1.0²,⁴.0³,⁸]decane) stopped the app when it was named or its name was read, because naming the parts of the ring system went round in a circle. It is named now: "octahydro-2,4-methanoazirino[2,1,3-cd]indolizine".
- Not done: peptides in symbols with a branch or with a bond through a side chain, one-letter symbols, and the older names of ring groups ("2-thienyl", "2-naphthyl", "2-pyridyl", "2-furyl"), which Name to Structure does not read yet.

## 0.0.182

Derivatives of acids, first batch (P-65 to P-68). Structures of this part of the IUPAC recommendations that had no name are named, some names that were not the preferred ones are corrected, and Name to Structure reads the new names. In the test set of preferred names, the structures of P-65 to P-68 without a name went from 52 to 38 and the names that are exactly the preferred ones from 899 to 918 (of 1,163).

- Groups of sulfinic and sulfonic acids as prefixes beside a senior group (P-65.3.2.2.2, P-65.6.3.2.3, P-66.1.1.4.2): "4-(aminosulfinyl)benzene-1-sulfonic acid", "4-[(dimethylamino)sulfinyl]benzoic acid", "3-[(ethoxysulfinyl)oxy]propanoic acid", "methyl 4-[(ethylsulfanyl)sulfonyl]benzoate". These structures had no name.
- The same groups with sulfur, selenium or tellurium in place of oxygen: "(methanesulfinothioyl)benzene", "4-(ethanesulfonothioyl)benzoic acid", "4-(methoxysulfinothioyl)benzoic acid", "[(methanesulfinothioyl)(methyl)amino]acetic acid". Name to Structure reads "sulfinothioyl", "sulfinoselenoyl", "sulfinotelluroyl", "sulfonothioyl", "sulfonoselenoyl", "sulfonotelluroyl" and "sulfonodithioyl".
- A hydrazide of a sulfur acid as a prefix is named on hydrazine (P-66.3.2.1): "(2-methylhydrazine-1-sulfonyl)acetic acid", "4-(hydrazinesulfinyl)benzoic acid". The first kind was "(hydrazinylsulfonyl)…", which is still read; the second had no name.
- Halides of seleninic, selenonic, tellurinic and telluronic acids (P-65.5.1): "methaneseleninyl chloride", "benzenetellurinyl bromide". They had no name and were not read.
- Hydroxylamine with an acyl group of a sulfur acid on its oxygen atom (P-68.3.1.1.1.2): "O-(ethanesulfinyl)hydroxylamine", "O-(4-methylbenzene-1-sulfonyl)hydroxylamine", which was "amino 4-methylbenzene-1-sulfonate".
- An acyl group of a carboxylic acid on the oxygen atom of hydroxylamine or of an amine that is not in a ring makes a ketone, not an ester (P-65.6.3.4, P-68.3.1.1.1.2): "1-(aminooxy)propan-1-one", "1-[(ethylamino)oxy]ethan-1-one", "1-[(dimethylamino)oxy]ethan-1-one", which was "dimethylamino acetate". Where the compound has a group senior to the ketone, the acyloxy group is a prefix on the nitrogen atom: "N-(acetyloxy)acetamide", "methyl (acetyloxy)carbamate", "methyl (benzoyloxy)(methyl)carbamate", "[(acetyloxy)(methyl)amino]acetic acid", "methyl 4-[(acetyloxy)amino]benzoate"; these were named as esters of the other acid, "(methoxycarbonyl)amino acetate". A nitrogen atom in a ring keeps the ester name: "2,5-dioxopyrrolidin-1-yl acetate". The ester forms are still read.
- "N-(aminooxy)ethanamine" for H₂N–O–NH–R, "N-sulfanylpropanamide" for an amide with –SH on its nitrogen atom, and "S-ethyl(thiohydroxylamine)" for R–S–NH₂ (P-68.3.1.1.1.5). They had no name.
- Tellones of phosphorus and arsenic: "trimethyl-λ⁵-phosphanetellone".
- Thiols, selenols and tellurols of silane, germane, stannane and plumbane (P-68.2.5): "methylsilanethiol", "dimethylsilanedithiol", "trimethylstannanethiol". They had no name and were not read.
- The "a" at the end of a multiplying prefix is elided before a suffix that begins with "a" or "o" (P-16.7.1 c): "cyclobutane-1,2,3,4-tetrone", "cyclopentane-1,2,3,4,5-pentol", "cyclobutane-1,2,3,4-tetramine", "tetrasodium cyclobutane-1,2,3,4-tetrolate"; these were "tetraone", "pentaol", "tetraamine" and "tetraolate". Name to Structure reads both forms. Prefixes keep the vowel ("tetraoxo"), and the names in the other interface languages are unchanged.
- Not done yet in this part: the suffixes of hydroxylamine on its oxygen atom ("hydroxylamine-O-sulfonic acid"); λ compounds of sulfur ("tetramethoxy-λ⁴-sulfane", "dimethyl(methylidene)-λ⁴-sulfane"); "chlorosylbenzene" and other halogen compounds; mixed anhydrides with phosphorus and boron acids; esters of sulfur acids with silicon and germanium groups; names of polynuclear acids (P-67.2, P-67.3); and the larger groups of names that are not the preferred ones (derivatives of di- and polycarbonic acids, carbon suffixes on heteroatom parents, hydrazides of thio acids).

## 0.0.181

Amino acids with D and L (P-103.1.3) and names built on amino acid names (P-103.2). Name to Structure now draws the configuration that "L-", "D-" and "DL-" before an amino acid's name state; until now such names were drawn without wedges. Structure to Name gives the descriptor in the usual name of an amino acid that is drawn with its configuration, beside the systematic name with R and S. Names of esters, salts, amides and peptides built on amino acid names are read as well.

- Name to Structure, D and L: "L-valine" is drawn (2S) and "D-valine" (2R). L is the configuration of L-alanine at the α-carbon atom. That is S for most amino acids, and R where the side chain comes before the carboxy group in the CIP order: "L-cysteine", "L-selenocysteine" and "L-cystine" are R, and "D-penicillamine" is S. Small capitals, "(L)-" and a sign of rotation written with the descriptor ("L-(+)-valine", "(−)-D-valine") are understood. So are the small letters "l-" and "d-" before an amino acid's name ("l-valine", "isopropyl benzoyl-l-alaninate"): that is how the small capitals of a printed name usually reach a text. Before other names ("l-menthol") they are read as before, without configuration.
- Isoleucine and threonine have a second centre: "L-isoleucine" is (2S,3S), "L-alloisoleucine" (2S,3R), "L-threonine" (2S,3R) and "L-allothreonine" (2S,3S); the D forms are their mirror images. The names "isoleucine", "threonine", "alloisoleucine" and "allothreonine" without D or L state the relative configuration of the two centres (Tables 10.4 and 10.5 of the recommendations), so they are drawn as the L form with the words "or enantiomer".
- "DL-valine" (also "dl-valine" and "D,L-valine") is the racemate: the L form is drawn with the words "and enantiomer". In 0.0.180 the R form was drawn.
- Another centre takes R or S while D or L stays with the α-carbon atom: "(4R)-4-hydroxy-L-proline", "trans-4-hydroxy-L-proline", "cis-4-hydroxy-D-proline". "meso-cystine" has one half L and the other D.
- D or L inside a longer name is drawn at the amino acid it stands before: "N-acetyl-D-leucine", "L-valine hydrochloride". It is also read before the systematic name of an α-amino acid: "L-2-aminobutanoic acid".
- New names of amino acids, read and given as usual names: ornithine, citrulline, homoserine, homoserine lactone, homocysteine, cystine, lanthionine, cystathionine, cysteic acid, allysine, thyroxine, sarcosine, β-alanine, 5-oxoproline, selenocysteine, 3-hydroxyproline, 4-hydroxyproline and dopa. Read only: pyroglutamic acid, hydroxyproline, tert-leucine, phenylglycine, homophenylalanine, penicillamine, and norvaline and norleucine, which are no longer recommended.
- Structure to Name: the usual name of an amino acid drawn with its configuration has the descriptor: "L-valine", "D-cysteine", "L-alloisoleucine", "(4R)-4-hydroxy-L-proline", "meso-cystine"; with the words "and enantiomer" it is "DL-valine". A drawing without wedges keeps "valine". The IUPAC name is the systematic one, as before: "(2S)-2-amino-3-methylbutanoic acid", "rac-(2R)-2-amino-3-methylbutanoic acid". "levodopa" is now given to the L form only; the drawing without configuration is "dopa" and the D form "D-dopa". In the other interface languages the descriptor stays before the translated name ("D-валин").
- Names built on amino acid names (P-103.2) are read: esters and salts ("methyl L-valinate", "L-valine methyl ester hydrochloride", "diethyl L-glutamate", "sodium L-valinate"), amides ("D-valinamide"), groups on the nitrogen, oxygen and sulfur atoms ("N-acetyl-D-leucine", "N,N-dimethyl-L-valine", "O-benzyl-L-serine", "S-methyl-L-cysteine", "N6-acetyl-L-lysine", "1-acetyl-D-proline") and peptides, each residue with its own descriptor ("L-valyl-D-proline", "glycyl-L-valine", "N-acetyl-L-leucyl-L-serine"). A group written without a letter locant is on the nitrogen atom, as other programs write such names: "ethyl benzoyl-L-valinate". The short forms Boc, Cbz, Fmoc, Ac, Bz, Bn, Ts and Trt are understood in these names ("Boc-D-proline"), and so is a CIP descriptor in front ("(R)-N-acetylleucine").
- A glycine with D or L has its group on the carbon atom: "L-allylglycine", "D-phenylglycine".
- Histidine is drawn as the tautomer of its systematic name, 2-amino-3-(1H-imidazol-4-yl)propanoic acid; both tautomers are named histidine.
- Name to Structure, group names in any name: "trityl", "benzhydryl", "pivaloyl", "nicotinoyl", "isonicotinoyl", "picolinoyl" and "cinnamoyl" are read, and a ring group written without parentheses before "carbamoyl", "carbamothioyl" or "sulfinyl" ("1-(pyridin-2-ylcarbamoyl)piperidine").
- "benzyloxy" is a group on a group and is written in parentheses (P-16.5.1): "2-(benzyloxy)ethan-1-ol", which was "2-benzyloxyethan-1-ol".
- Not done yet: a number or a Greek letter before an amino acid's name, which is a position on the amino acid itself ("4-chloro-L-phenylalanine", "α-methyl-L-valine"); γ-glutamyl and β-aspartyl residues; amino alcohols ("L-valinol"); the three-letter notation of peptides ("Boc-Ala-OH"); D and L of carbohydrates. The new usual names have no translations yet: in the other interface languages those structures show the systematic name only.

## 0.0.180

Relative configuration and racemates (P-93.1.2, P-93.1.3). Where only the relative configuration of a compound is known, or the compound is a racemate, Formula now draws one enantiomer with the words "or enantiomer" or "and enantiomer" under it, as the IUPAC recommendations on the drawing of configuration advise (ST-6.3), and names such a drawing with "rel-" or "rac-". Until now these names were not read at all ("rel-", "rac-"), were drawn as if the configuration were absolute (starred descriptors), or were drawn without configuration ("RS"/"SR", "(±)", ring "cis-"/"trans-" of a pair of mirror images). All 18 names with "rel-" or "rac-" in the local Blue Book test set are now read and come back letter for letter, and 3,011 of that set's 3,308 names are read (2,995 before). Of 3,832 published names that state a configuration, 3,781 are read with exactly that configuration (3,752 before) and 19 lose it (45 before).

- Name to Structure, relative configuration: "rel-(1R,2R)-2-methylcyclohexan-1-ol", the starred form "(1R*,2R*)-2-methylcyclohexan-1-ol" and "trans-2-methylcyclohexan-1-ol" are drawn as one enantiomer with "or enantiomer" under it. "cis-" and "trans-" on a ring whose two groups make a compound that is its own mirror image ("cis-cyclohexane-1,2-diol") are drawn as before, without words.
- Name to Structure, racemates: "rac-(1R,2R)-2-methylcyclohexan-1-ol", "(1RS,2RS)-2-methylcyclohexan-1-ol", "(±)-trans-2-methylcyclohexan-1-ol", "(±)-pentan-2-ol", "rac-pentan-2-ol", "(2RS)-pentan-2-ol", "racemic pentan-2-ol" and "DL-alanine" are drawn as one enantiomer with "and enantiomer" under it. A name that states no descriptor is drawn where the compound has one centre only, with that centre as R; with more centres and no descriptor the name does not say which racemate is meant, and nothing is added.
- The enantiomer drawn is the one the name writes: "rel-(1S,2S)-…" is drawn (1S,2S). A name without R or S ("trans-…", "(±)-…") gives the enantiomer that a name cites.
- Structure to Name: a structure with the words "or enantiomer" beside it is named "rel-(1R,2R)-2-methylcyclohexan-1-ol", and with "and enantiomer", "rac-(1R,2R)-2-methylcyclohexan-1-ol", whichever enantiomer is drawn: the name cites the one whose first centre is R (P-93.1.2.1). The prefix stands before the whole name of an ester or a salt: "rac-methyl (2R)-2-hydroxybutanoate", "rac-(1R)-1-phenylethan-1-aminium chloride"; "methyl rac-(2R)-2-hydroxybutanoate" is read as well.
- The words are an ordinary caption. Name to Structure puts them in one group with the structure, so the two are selected and moved together. Typed with the text tool, they belong to the structure they are grouped with, or else to the nearest one within three bond lengths. "or its enantiomer", "and its enantiomer", "racemic", "racemate", "rac", "rel" and "(±)" are understood in the same way, with or without brackets and capitals. The words say nothing of a compound that is its own mirror image or of a drawing without wedges: such a structure keeps its plain name.
- Several structures named together (nothing selected, or a selection of more than one): each compound takes the words that belong to it and gets a line of its own, and ions drawn apart that share their words are still one salt. Words by the cation of a salt are enough for "rac-… chloride", as long as the other ion is drawn without wedges.
- The name panel now follows a wedge that is changed, added or removed at once. It was refreshed only when atoms or bonds changed, so the name could show the old configuration until the next edit of the structure.
- In names given in another language the prefixes "rel-" and "rac-" stay as they are.
- Not done yet: a set of centres of known relative configuration beside centres that are known (P-93.1.2.2, starred and plain descriptors in one name) is read as before, as if all were known; SMILES and molfiles are written for the enantiomer that is drawn, without a mark for the racemate; the words are in English in every language; "L-" and "D-" before an amino acid's name are still drawn without configuration, so "DL-alanine" is drawn with its centre as R.

## 0.0.179

Ions (P-72 to P-75): anions, cations, zwitterions and radical ions. Of the 316 ion structures in the local Blue Book test set, 296 are now named (270 before) and 222 get exactly the preferred name (186 before); 268 of the book's own names are read (240 before).

- Ions of a λ hydride, and halogens on an onium centre: "tetrachloro(methyl)-λ⁴-sulfanium", "bromo(methyl)chloranium", "ethyl(oxo)-λ⁴-sulfanide".
- A group joined by a triple bond is a prefix ending in "ylidyne", in names and in the reader: "ethylidynesilane", "ethylidynephosphane", "propylidyneoxidanium".
- The anion of an acid takes the acid's name (P-72.2.2.2.1): "butaneperoxoate", "diphenylphosphinite", "ethanimidate".
- Anions of a chain of chalcogens and of hydrazine: "ethyltetraoxidanide", "2-methylhydrazin-1-ide", "2-propanoylhydrazine-1,1-diide", and the radical "2-(methanesulfonyl)hydrazin-1-id-1-yl".
- Cations that have lost a hydride ion (P-73.2): a ring nitrogen with two bonds is "-ylium", not "-ium" ("2,6-dioxopiperidin-1-ylium"); "2-acetylhydrazin-1-ylium"; "5λ⁵-arsaspiro[4.5]decan-5-ylium"; two charges on two atoms or on one, "cyclopent-3-ene-1,2-bis(ylium)", "propylazanebis(ylium)", "2,2-diethylhydrazine-1,1-bis(ylium)". A SMILES atom written "[N+2]" keeps the hydrogen count it states.
- "-ium" and "-ylium" in one name (P-73.5.2): "4,4-diethylpiperazin-4-ium-1-ylium".
- A cationic suffix cited more than once: "benzene-1,3-bis(diazonium)", "pentanebis(nitrilium)", "benzene-1,3-bis(carbonitrilium)". A doubly protonated dinitrile was named as the neutral dinitrile; that wrong name is gone.
- Acylium ions of sulfur, phosphorus and arsenic acids (P-73.2.3.1): "ethanesulfinylium", "methanesulfonylium", "diethylphosphinoylium".
- Of two unlike onium centres the parent is the one that comes first in the order N, P, As, Sb, Bi, O, S, Se, Te, and the other is a prefix on it (P-73.7): "4-(diethylsulfaniumyl)-N,N,N-trimethylbutan-1-aminium", "[4-(dimethylsulfaniumyl)butyl]tri(methyl)phosphanium". These were named on the sulfur centre.
- A cation as a prefix on a senior cation or on a radical: "(1-oxidaniumylpropylidene)oxidanium", "4-(ethyloxidaniumylidene)-1-methylcyclohexylium", "3-(oxidaniumylidyne)propyl". The doubly protonated acid had no name.
- An anion as a prefix on a senior anion (P-72.7): "(3-silanidylpropyl)phosphanide", "(3-phosphanidylpropyl)arsanuide", "2-(2-carboxylatoethyl)benzoate".
- The suffixes "olate", "thiolate", "selenolate", "tellurolate" and "aminium" are multiplied with "bis", "tris" (P-72.2.2.2.2, P-73.1.1.2): "propane-1,3-bis(olate)", "propane-1,3-bis(aminium)", and in salts "disodium propane-1,3-bis(olate)". The names "…diolate" and "…diaminium", which Formula gave until now, are still read.
- Retained names of Table 7.5: "xanthylium" and "thioxanthylium" are given ("3-methylxanthylium"); "selenoxanthylium" and "telluroxanthylium" are read. The "-ylium" cation of a λ ring atom is named without the indicated hydrogen it has lost: "1λ³-iodol-1-ylium", not "1H-1λ³-iodol-1-ylium", which is still read.
- Not done yet: an anionic centre in the parent beside an anionic suffix ("…-1-ide-4-sulfonate"), λ ring anions, a few dipolar compounds named as oxides, sulfides or imides of a parent, tellurium ring cations, and the amidium and uronium names, which are not read.

## 0.0.178

Name to Structure keeps the configuration of names written in other styles than Formula's own. Until now a stereodescriptor was placed through the name and numbering Formula itself gives the structure, so a name as ChemDraw, CAS or a journal writes it, "(E)-1-chloro-4-(prop-1-en-1-yl)benzene" or "N-((S)-1-phenylethyl)acetamide", was drawn without its configuration. The reader now carries each descriptor to the atoms it speaks of by the name's own numbering. Of 3,832 published names that state a configuration, 1,768 were drawn so that Formula gives the published structure's name; 3,752 are now, 25 more have the same descriptors under another name, and no name in the set is drawn with letters other than those of the published structure.

- A descriptor with a locant names an atom of the parent or of the group it stands before, whatever numbering the name uses: "(2S,3R)-…", "N-((1S,2R,4R)-2,3,3-trimethylbicyclo[2.2.1]heptan-2-yl)methanesulfonamide".
- A descriptor without a locant in front of a group in enclosing marks is that group's one centre or double bond: "N-((S)-1-phenylethyl)acetamide", "4-((R)-1-hydroxyethyl)-N-((S)-1-phenylethyl)benzamide". At the front of a name it is the parent's, or the one the whole compound has: "(R)-1-(1-chloroethyl)-4-methylbenzene", "(R,E)-4-phenylbut-3-en-2-ol".
- A descriptor group written before the first word of an ester's name is the acid's: "(E)-ethyl but-2-enoate", "(2E)-ethyl 2-(4-oxo-3-phenylthiazolidin-5-ylidene)acetate". Starred descriptors are read as the letters they carry.
- Salts, hydrochlorides and esters of polyols keep the configuration of their parts: "sodium (1R,2R,5S)-6,6-dimethyl-3-azabicyclo[3.1.0]hexane-2-sulfonate", "(2R,3R,4S,5R,6R)-2-(acetoxymethyl)-6-fluorotetrahydro-2H-pyran-3,4,5-triyl triacetate".
- Multiplicative names with descriptors inside their units, in any style: "1,1′-oxybis(4-((R)-1-chloroethyl)benzene)", "N,N′-(ethane-1,2-diyl)bis(N-((R)-1-phenylethyl)acetamide)", "((1E,1′E)-sulfonylbis(ethene-2,1-diyl))dibenzene".
- "cis-" for two groups on a ring is drawn where the compound is its own mirror image: "cis-cyclohexane-1,2-diol" is (1R,2S)-cyclohexane-1,2-diol. Where "cis-" or "trans-" names a pair of mirror images the structure is still drawn without configuration: Formula cannot yet draw a relative configuration.
- Hyphens typed as U+2010 to U+2013 or as a minus sign are read as hyphens around descriptors.
- Nothing is drawn where the name does not say which centre it means: one descriptor without a locant where there are two centres ("tert-butyl (S)-[1-hydroxy-1-(thiazol-2-yl)propan-2-yl]carbamate"), or a compound with a stereogenic phosphorus, sulfur or silicon atom, a hindered biaryl bond or an allene, to which Formula gives no descriptors.
- Formula's own names are read back with their configuration more often: 9,181 of 9,213 names in the test corpus, against 8,248 before; 9 come back with another configuration, against 174.
- In a ring that is a substituent, R takes the lower locant where the numbering is open, as it already did in a parent (P-31.1.4.3.4), whichever way round the ring is drawn: "(2R,6S)-2,6-dimethylmorpholin-4-yl", "(1R,5S)-8-oxa-3-azabicyclo[3.2.1]octan-3-yl". These came out as "(2S,6R)" or "(1S,5R)" for some drawings.
- A compound with a configuration is given a multiplicative name where the same compound without one had it: "1,1′-[(1E,3E)-2-hexylbuta-1,3-diene-1,4-diyl]dibenzene", "(2S,2′S)-N,N′-(ethane-1,2-diyl)bis[…propanamide]". (The name was refused before because it could not be read back with its descriptors.)
- A check for this is kept with the tests: `check_published_configuration` reads every published name of the corpus that states a configuration and compares the result with the published structure.

## 0.0.177

Isotopically substituted compounds, the rest of P-82: small molecules, salts, anhydrides, carbonates, the central groups of multiplicative names and hydro prefixes. Labelled structures that had no name now have one, and several that were named by a roundabout substitutive name get the form the recommendations give.

- Small molecules and acids carry the descriptor before the name, with no locant where every place is labelled or the places are alike (P-82.6.1): "(²H₂)water", "(²H₁,³H₁)water", "(¹⁵N)ammonia", "(²H₃)phosphane", "(²H₂)sulfuric acid", "(¹⁸O₁)sulfuric acid", "(¹⁸O₁)carbonic acid", "(¹⁵N₁)urea", "(¹³C,¹⁵N₁)urea". The oxygen atoms of an acid group count as alike whichever of them carries the hydrogen.
- In a name of two words each nuclide stands before the word of its element (P-82.2.4): "(²H)hydrogen chloride", "(²H)hydrogen (³⁵Cl)chloride", "(¹³C)carbon dioxide", "carbon (¹⁸O₁)dioxide", "(¹³C)carbon disulfide". The elements as substances: "(²H₂)hydrogen", "(¹⁸O₂)oxygen", "(¹⁵N₁)nitrogen".
- Salts name the ion that carries the nuclide: "lithium (²H)hydride", "sodium (²H)hydroxide", "calcium (²H)hydroxide", "sodium (¹³C)cyanide", "(¹⁵N)ammonium nitrate" and "ammonium (¹⁵N)nitrate", "sodium (²H₄)tetrahydridoborate", "lithium (²H₄)tetrahydridoaluminate". A labelled ammonium salt no longer loses its label. The ions of hydrogen take their own names: hydron, proton, deuteron, triton, hydride, protide, deuteride, tritide.
- Hydrogen cyanide is named "formonitrile", the retained name (P-66.5.1.2.1), which also holds its nuclides without locants: "(¹³C,²H)formonitrile".
- Anhydrides: each acid is cited with its own nuclides, and a nuclide on the linking oxygen stands before the last word: "(¹⁸O₁)acetic acetic anhydride", "acetic (¹⁸O)anhydride", "acetic propanoic (¹⁸O)anhydride".
- Diesters of carbonic acid cite each group with the oxygen it is on, the nuclide itself being the locant of a group on a labelled oxygen (P-82.6.4): "O-ethyl O-methyl (¹⁸O₁)carbonate", "O-ethyl ¹⁸O-methyl (¹⁸O₂)carbonate", "¹⁸O-ethyl O-methyl (¹⁸O₁)carbonate", "diethyl (¹³C)carbonate".
- Multiplicative names take the nuclide of the central group before that group: "2,2′-(¹⁸O)oxydi(ethan-1-ol)", "1,1′-(¹³C)methylenedibenzene", "4,4′-(¹⁸O)oxydibenzoic acid". These had no name or a substitutive one ("(¹⁸O)phenoxybenzene").
- Hydro prefixes that are themselves the nuclide are cited as such, before the unlabelled ones (P-82.2.3): `2,3-di[(²H)hydro](2,3-²H₂,¹⁵N)-1H-indole`, "6-methyl-2,3-di[(²H)hydro]-1,4-dihydro(2,3-²H₂)naphthalen-1-ol".
- The carbon of an acyl group that has no locant is named on its ring (P-82.6.3.2): "benzene(¹⁴C)carbonyl chloride", "[benzene(¹⁴C)carbonyl]phosphonic acid", "cyclohexane(¹³C)carbonyl chloride". The earlier "(O-¹⁴C)benzoyl chloride" was wrong and is no longer written or read.
- Like labelled groups on a mononuclear parent hydride are enclosed as on any other parent: "di[(²H₃)methyl]di(methyl)silane".
- Name to Structure reads all of these, and besides them "deuterium oxide", "heavy water", "deuterium", "tritium", "deuterium chloride" and its likes, "lithium aluminium deuteride", "acetic (²H)acid", and the elements as substances ("oxygen", "nitrogen", "hydrogen", "chlorine", "iodine").
- The hydrides of aluminium and gallium drawn as anions keep their hydrogen atoms (AlH₄⁻, GaH₄⁻).

## 0.0.176

Isotopically substituted compounds (P-82): a drawn structure with nuclides is named as the 2013 recommendations give it, and those names are read. All 103 labelled structures of the test set are named, 93 of them letter for letter; in the literature set 22 more structures get a name.

- The nuclide descriptor stands before the part of the name it belongs to (P-82.2.1): before the parent ("(2-¹³C)butane"), a group ("4-(²H₃)methoxybenzoic acid", "2-(¹³C)methoxy-N-[2-(¹⁸O)methoxyethyl]ethan-1-amine"), the suffix ("phen(¹⁸O)ol", "(2-¹³C)propan-1-(¹⁵N)amine", "benzene(¹³C)carbonitrile", "N-methylbenzene(¹³C)carboxamide") or the central group of a multiplicative name ("1,1′-(¹⁸O)sulfinyldibenzene").
- Locants and subscripts are cited only where they are needed (P-82.6.1): none where the parent has one atom of the element or every place is labelled ("(¹³C₂)ethanol"); one nuclide on a parent whose places are all alike takes the subscript and no locant ("(²H₁)cyclopentane", "(¹⁴C₁)cyclohexane", "(³H₁)benzene").
- A hydrogen nuclide on a heteroatom is cited with that atom as its locant, and with the atom's own nuclide where it has one (P-82.2.5): "(O-²H)acetic acid", "(¹⁸O-²H,¹⁸O)acetic acid", "(N-²H₂)aniline".
- The two oxygen atoms of an acid are one place ("(¹⁸O₁)acetic acid", "ethane(¹⁸O₁)sulfonic acid", "sodium (¹⁸O₁)acetate"). In an ester they differ, and the alkyl group is cited with its oxygen (P-82.6.4): "O-ethyl propan(¹⁸O₁)oate" for the carbonyl oxygen, "¹⁸O-ethyl propan(¹⁸O₁)oate" for the other.
- Like groups labelled unlike: the most modified one is the suffix and the others become prefixes (P-82.2.2.2): "3-carboxypropan(¹⁸O₁)oic acid", "1-carboxycyclohexane-1-(¹⁸O₁)carboxylic acid", "3-hydroxypropan-1-(¹⁸O)ol", "2-aminoethan-1-(¹⁵N)amine". Labelled alike, the suffix is multiplied with its descriptor: "butanedi[(¹⁸O₁)oic acid]", "cyclohexane-1,1-di[(¹⁴C)carboxylic acid]", "ethane-1,2-di[(¹⁵N)amine]".
- A labelled simple group keeps the multiplier of the unlabelled one and its place in alphanumerical order: "1,2-di[(¹³C)methyl]benzene", "2,3-di[(¹⁸F)fluoro]propanoic acid".
- Numbering and the choice of parent: nuclides take low locants after everything else (P-82.5), "1-(2-phenylethynyl)(4-²H)benzene"; of like parents the one with more nuclides, then of higher atomic number, then of higher mass is chosen (P-44.4.1.11), "methoxy(¹³C)methane"; then lowest locants go to the labelled groups (P-45.4).
- Configuration: a heavier nuclide ranks above a lighter one of the same element, and an unlabelled atom counts by its natural mass (P-92.3), so a configuration that exists only through a nuclide is named: "(1R)-(1-²H₁)ethan-1-ol", "(1E)-(1-²H₁)prop-1-ene", "(2S)-1-(¹²⁵I)iodo-3-iodopropan-2-ol". The stereodescriptor comes first (P-82.4). Fixed with it: a (²H₃)methyl group could change the E or Z of its double bond.
- Ring assemblies, mononuclear parent hydrides and names made by their own rules take descriptors too: "(4-²H)-1,1′-biphenyl", "(5-²H)-2,2′-bipyridine", "phenyl(²H₃)silane", "(2-¹³C)acetic anhydride", "(1-¹³C)acetyl chloride", "(¹³C)urea". A benzene acid, ester, amide or nitrile with a nuclide in the group is named on benzene: "methyl benzene(¹³C)carboxylate".
- Read: all the forms above, the older square brackets, a nuclide standing as a locant ("¹⁸O-ethyl …"), and the configuration a labelled name states, which used to be dropped. Names that say too little are not read: "(²H₂)benzene", "(¹³C₁)propane".
- A substituted group is enclosed before "oxy", labelled or not: "[(5-chloropentyl)oxy]benzene" (was "(5-chloropentyloxy)benzene"), "2-bromo-1-{[2-(⁸¹Br)bromopentyl]oxy}pentane".
- Fixed: a group drawn in one line with a double bond could not be given the E or Z that a name states; it is now turned so that it can.
- Not done yet: labelled water, ammonia, hydrogen halides and carbon dioxide; a labelled central group ("oxy", "methylene") of a multiplicative name; urea with two unlike nuclides; labelled hydro prefixes (P-82.2.3); anhydrides with one acid labelled. The square-bracket names of isotopically labelled compounds (P-83) are read as the substituted compound, which is all a drawing can say. Labelled compounds take longer to name than unlabelled ones, and long labelled names with many stereodescriptors take seconds to read.

## 0.0.175

The compounds of P-8 without their isotope labels: every structure of the chapter's examples is named in its unlabelled form and read back, which is the ground the labelled names will be built on.

- The oxide of a ring nitrogen is named by functional class (P-62.5, P-74.2.1.2; a zwitterion name is never the preferred one): "pyridine 1-oxide", "4-methylmorpholine 4-oxide", "4-nitropyridine 1-oxide", "2-[(1-carboxyethyl)amino]pyrazine 1-oxide", "1-methyl-1H-imidazole 3-oxide". They were "1-oxidopyridin-1-ium" and the like, which are still read. Two oxides in one ring keep the older name for now.
- Imine oxides outside rings likewise, where the double bond has no configuration to state: "N-methylpropan-2-imine N-oxide", "N-chloromethanimine N-oxide".
- The usual spellings of nitrogen oxides are read: "pyridine N-oxide", "pyridine-N-oxide", "4-methylmorpholine N-oxide", "trimethylamine N-oxide", "quinoline N-oxide", and with a suffix before the oxide, "pyridine-4-carboxylic acid 1-oxide", "quinolin-8-ol 1-oxide".
- Anisole is the preferred name of the unsubstituted ether only (P-34.1.1.4, P-63.2.3): "anisole", but "1-chloro-4-methoxybenzene".
- Azoxy compounds cite the groups with their locants where the place of the oxygen is known (P-68.3.1.3.3.1): "(1Ξ)-1-(1-chloronaphthalen-2-yl)-2-phenyldiazene 2-oxide", "(1Ξ)-1-ethyl-2-methyldiazene 2-oxide". With like groups on both sides the name stays "… oxide".
- Read: the systematic names of the benzene acids and their relatives, which the labelled names are built on (P-82.6.3.2): "benzenecarboxylic acid", "benzenecarbonitrile", "benzenecarbaldehyde", "benzenecarboxamide", "methyl benzenecarboxylate".
- Read: acid esters with "hydrogen" and their salts (P-65.6.3.2.3): "ethyl hydrogen butanedioate", "methyl dihydrogen benzene-1,3,5-tricarboxylate", "sodium ethyl butanedioate".
- Read: the retained names of the dicarboxylic acids as esters and salts: "diethyl succinate", "dimethyl phthalate", "dimethyl terephthalate", "diethyl oxalate", "diethyl adipate", "sodium ethyl succinate"; "diethyl fumarate" and "dimethyl maleate" with the configuration their names state.
- Read: "O-ethyl propanoate", "O-ethyl O-methyl carbonate" (the locant O on a plain ester, P-82.6.4), "di(benzoyl) peroxide", and amino acids with groups on the nitrogen: "N-methylalanine", "N-(pyrazin-2-yl)alanine", "N,N-dimethylglycine", "N-acetyl-N-methylalanine".
- Fixed: a substituted methyl group written without its parentheses ("3-acetoxymethyl-5-nitropyridine", "1-bromo-4-chloromethylbenzene", "4-hydroxymethylphenol") was read as two groups, the methyl put wherever there was room. It is read as one group now; a name that gives one group a locant and another none is no longer guessed at.

## 0.0.174

The parent hydrides of P-2 that were still parked: all fifteen are now named as the 2013 recommendations give them, and read back.

- A fusion name may run through an atom that belongs to three or four rings (P-25.3.1.3): "cyclopenta[1,2-b:5,1-b′]difuran", "naphtho[1,8a-b]azirine", "5λ⁵-phosphinino[2,1-d]phosphinolizine", "phosphinolizino[4′,5′,6′:3,4,5][1,4]azaphosphinino[2,1,6-de]quinolizine". Such systems were von Baeyer names before, so many natural-product skeletons change: morphine is now "(4R,4aR,7S,7aR,12bS)-3-methyl-2,3,4,4a,7,7a-hexahydro-1H-4,12-methano[1]benzofuro[3,2-e]isoquinoline-7,9-diol".
- A λ atom at a fusion position takes the locants the λ convention gives it (P-25.6): "7λ⁴-[1,2]dithiolo[5,1-e][1,2]dithiole"; the older "[1,5-b]" is still read.
- Replacement names choose the senior hydrocarbon that can be formed (P-25.5.2): "10-azacyclobuta[1,7]indeno[5,6-b]anthracene".
- Multiparent names take further components (P-25.3.7): on the parents ("thieno[2′,3′:3,4]cyclopenta[1,2-e]furo[3′,4′:6,7]cyclohepta[1,2-b:5,4-b′]dipyridine", "tribenzo[c,d′,e]benzo[1,2-a:4,5-a′]di[7]annulene") and three components between the parents ("benzo[1′′,2′′:3,4;4′′,5′′:3′,4′]dicyclobuta[1,2-b:1′,2′-c′]difuran"). The grouped spelling "…bis(cyclobuta[1,2-c]furan)" is read.
- Fixed: the reader took the two locants of a fusion in either direction, so "[1,2-a:5,4-a′]" and "[1,2-a:4,5-a′]" gave one structure. They are different compounds and now read as such.
- Bridged fused systems (P-25.4, P-25.5): up to three bridges; the fused system to be bridged is the one with more rings in a horizontal row where the earlier criteria tie ("octadecahydro-6,13-methano-2,14:7,9-dipropanodicyclohepta[a,e][8]annulene"); the bridge "metheno" ("12,19:13,18-di(metheno)dinaphtho[2,3-a:2′,3′-o]pentaphene"); and replacement prefixes in front of a bridged hydrocarbon for a system that has no fusion name with its heteroatoms ("2,3,9-trioxa-5,8-methanocyclopenta[cd]azulene").
- Orientation of a fused system (P-25.3.2.3.3): where two horizontal rows hold as many rings as each other, each is tried as the main row, rings that are not fused on to a row do not count in it, and the numbering starts in the uppermost ring furthest to the right also when that ring lies in the middle of a bent chain of rings. "dinaphtho[2,3-a:2′,3′-o]pentaphene" is numbered as the book numbers it.
- Three ring systems on one spiro atom (P-24.8.3, P-24.8.4): "2λ⁶,2′,2″-spiroter[[1,3,2]benzodioxathiole]", "2λ⁶-spiro[[1,3,2]benzodioxathiole-2,2′-([1,2,3]benzoxadithiole)-2,5″-dibenzo[b,d]thiophene]", "2λ⁶-spiro[bis([1,3,2]benzodioxathiole)-2,2″:2′,2″-[1,2,3]benzoxadithiole]".
- A von Baeyer component whose spiro atom is phosphorus, arsenic, sulfur, selenium or tellurium carries its replacement prefixes in its own name, with the locants in square brackets (P-24.8.4.1): "3H-1′λ⁵-spiro[[1,4,2]oxazaphosphole-2,1′-[2,8,9]trioxa[1]phosphaadamantane]". A λ⁵ atom may be a bridgehead of its component.
- Replacement names are built on adamantane and cubane (P-23.7, P-52.1.6.2): "2-oxaadamantane", "1,3,5,7-tetraazaadamantane", "2,8,9-trioxa-1-phosphaadamantane" (they were "…tricyclo[3.3.1.1³,⁷]decane", which is still read). Spiro names cite adamantane where the alphabet puts it: "spiro[adamantane-2,1′-cyclohexane]".
- Hydro prefixes lose their locants when every position of the ring system is saturated in the same way (P-14.3.4.5, P-31.1.4.2.4): "decahydronaphthalene", "octahydro-1H-indole", "hexahydro-2H-isoindole-1,3-dione", "5-(2-oxohexahydro-1H-thieno[3,4-d]imidazol-4-yl)pentanoic acid" (biotin). A partly saturated system keeps them ("1,2,3,4,4a,5,8,8a-octahydronaphthalene"), and the names with every locant written out are still read. Until now Formula always wrote the locants.
- Reading a fusion name is faster where many spellings have to be tried: a reading is worked out once and kept, and a hopeless one is given up sooner.
- A name that keeps a numbering of its own is read with that numbering also when its hydro prefix has no locants: "hexadecahydro-1H-cyclopenta[a]phenanthren-3-yl acetate" has the ester at position 3 of the steroid numbering.
- A multiplicative name on a large central group with stereodescriptors is read at once (one such name took twenty seconds, and was not read before): "2,2′,2″-{(4R)-4-[(5S,8R,9S,10S,13R,14S,17R)-10,13-dimethylhexadecahydro-1H-cyclopenta[a]phenanthren-17-yl]pentane-1,1,2-triyl}tris(4,4,5,5-tetramethyl-1,3,2-dioxaborolane)" is read; Formula itself still gives this compound its substitutive name.

## 0.0.173

- Multiplicative names take rings inside the arms of a composite central group (P-15.3.1.2.2.2, P-15.3.2.1): "2,2′-[oxydi(4,1-phenylene)]diacetic acid", "2,2′-[propane-2,2-diylbis(4,1-phenyleneoxy)]diacetic acid", "2,2′-[sulfonylbis(4,1-phenyleneoxy)]di(ethan-1-ol)", "3,3′-[oxydi(pyridine-2,5-diyl)]dipropanoic acid". A ring that carries two units is a "triyl" arm: "[oxydi(pyridazine-5,3,4-triyl)]tetramethanol". They were long substitutive names before.
- A double bond inside an arm states its configuration (P-93.6): "(2S,2′S)-2,2′-{oxybis[(1E)-ethene-2,1-diyl-4,1-phenylene]}dipropanoic acid". Arms with unlike configurations keep the substitutive name.
- A long arm with four or more oxygen, sulfur, selenium or tellurium atoms is written as a replacement name (P-15.4.3, P-51.4): "3,3′-{furan-3,4-diylbis[oxy(3,6,9,12-tetraoxatetradecane-14,1-diyl)oxy]}difuran".
- One-carbon units with a suffix are multiplied: "(1,4-phenylene)dimethanol", "[oxydi(4,1-phenylene)]dimethanol", "oxydimethanol", "nitrilotrimethanol", "(benzene-1,3,5-triyl)trimethanethiol".
- More central groups and units: substituted centres and arms ("4,4′-[oxybis(1-fluoroethane-2,1-diyl)]di(cyclohexane-1-sulfonic acid)", "3,3′-[bis(4-carboxyphenyl)methylene]dibenzoic acid", "1,1′-(2,2-dibenzylpropane-1,3-diyl)dibenzene"), ring assemblies as centres ("10,10′-[[1,1′-biphenyl]-4,4′-diylbis(oxy)]di(decanoic acid)"), diamido centres ("4,4′-butanediamidodibenzoic acid"), units of phosphorus acids and of parent hydrides ("[azanediylbis(methylene)]bis(phosphonic acid)", "(naphthalene-2,6-diyl)bis(phosphonous acid)", "[silanediyldi(ethane-2,1-diyl)]bis(silane)"), hydroxylamine units ("O,O′-(ethane-1,2-diyl)bis(hydroxylamine)"), and units with a configuration of their own ("(1E,1′E)-1,1′-sulfanediyldi(cyclooct-1-ene)", "1,1′-[(1E)-1-(4-chlorophenyl)ethene-1,2-diyl]dibenzene"). The reader keeps the configuration written inside a unit.
- Carbanions are named on the anionic parent hydride with every characteristic group as a prefix (P-72.2.2.1, P-72.7): "cyanomethanide" (it was "acetonitrilide"), "2-oxopropan-1-ide" (it was "propan-2-onide"), "2-oxoethan-1-ide", "1-oxoethan-1-ide", "2-cyanobutan-2-ide", "2,4-dioxopentan-3-ide", "cyano(phenyl)methanide", "1,1,4,4-tetracyanobutane-1,4-diide". The anionic centres take the lowest locants. The reader takes the new forms and still reads the old ones.
- Fixed: a structure with two carbanion centres could get the name of the neutral compound, with the charges left out (a dianion came out as "[4-(dicyanomethyl)phenyl]propanedinitrile"). It is now "(1,4-phenylene)bis(dicyanomethanide)"; assemblies of parent anions are multiplied with "bis" (P-72.5.1.1): "(1,4-phenylene)bis(methanide)", "2,2′-(1,4-phenylene)di(propan-2-ide)", "[3-(dicyanomethylidene)cycloprop-1-ene-1,2-diyl]bis(dicyanomethanide)". A name for a structure with a charged carbon atom now stands only if it reads back as that structure.
- Radical ions give the radical centre the first claim to a low locant (P-75.2): "9,10-dihydroanthracen-10-id-9-yl", "butan-4-id-2-yl" (it was "butan-1-id-3-yl"). Fixed: a radical and a negative charge on one carbon atom were named as if on two atoms ("ethan-1-id-2-yl"); the name is now "ethan-1-id-1-yl".
- Arsenic: "[(2-methylpropyl)amino]arsanone" and "O-methyl phenylarsinothioate" are named and read (P-61.6, P-67.1.3.2).
- A central group is a prefix and so is every group on it: etidronic acid is "(1-hydroxyethane-1,1-diyl)bis(phosphonic acid)". An acid of phosphorus inside the central group, or its ester, keeps the compound an acid or ester: "[di(pyridin-2-yl)methyl] diphenylphosphinate", "diphenylmethyl dihydrogen phosphate". Several anions with a multiplicative name are counted in a salt: "tetrasodium bis[dihydrogen (1-hydroxyethane-1,1-diyl)bis(phosphonate)]".
- Two negative charges on one atom cite its locant twice (P-72.2.2.1): "propane-2,2-diide" (it was "propane-2-diide"), "1-methyl-1,2-dihydro-1-benzazocine-2,2-diide"; the older form is still read.
- The free valences of a central group take the lowest locants before a hydroxy or other group on it (P-31.1.4.3.4): "5,5′-[4-hydroxy-5-(trifluoromethoxy)-1,3-phenylene]di(pyrimidine-2-carbonitrile)" (it was "…phenol-2,4-diyl…"). Fixed: a unit with a group in front of the place it is joined at could lose a hyphen ("6-amino2-(dicyanomethylidene)…").
- The one group on an ethynide is cited with its locant, as on ethenide and ethanide (P-14.3.3): "2-phenylethyn-1-ide" (it was "phenylethyn-1-ide", while the cyclohexyl compound was "2-cyclohexylethyn-1-ide"); both forms are read.
- Enclosing marks (P-16.5.1) are right where a name passes through more than once: "2,2′,2″-(10-{2-oxo-2-[(prop-2-yn-1-yl)amino]ethyl}-1,4,7,10-tetraazacyclododecane-1,4,7-triyl)triacetic acid" had braces outside braces, "tetrakis{1-[(2Ξ)-…]-1H-1,2,3-triazole-4-carboxylate}" had parentheses outside square brackets.
- Fixed: where the name of a compound is multiplicative, the reader and the namer of labelled compounds, anions and descriptors took the atom numbers of whatever had been named last; they now take the numbering of the substitutive name.
- Naming and name reading take about a quarter less time than in 0.0.172 on the test set, and a name the multiplicative reader cannot place gives up quickly (one took 30 seconds).

## 0.0.172

- Borane is a parent hydride (P-68.1.5). CH₃BH₂ came out as "boranylmethane"; it is now "methylborane", and likewise "trimethylborane", "triphenylborane", "dimethyl(phenyl)borane". Boron ranks after N, P, As, Sb, Bi, Si, Ge, Sn and Pb and before O, S and carbon, so "(furan-2-yl)di(methyl)borane" but "2-(dimethylboranyl)pyridine" and "(difluoroboranyl)tri(methyl)silane", which had no name.
- The halides and pseudohalides of the boron acids are named on borane (P-67.1.2.5.2): "chlorodi(methyl)borane", "dichloro(methyl)borane", "bromo(chloro)(phenyl)borane", "isocyanatoborane", "methyl(nitro)borane", in place of "dimethylborinic chloride" and "methylboronic dichloride". The acids themselves, their salts, esters and anhydrides keep their names ("methylboronic acid", "methyl dimethylborinate", "ethylboronochloridic acid"), and the old halide and amide names are still read. BCl₃ and BF₃ stay "boron trichloride" and "boron trifluoride".
- Amines on borane, silane and germane take the suffix on the hydride (P-62.2.1.3, P-67.1.2.6.2, P-68.1.1.2.2): "boranamine", "boranediamine", "boranetriamine", "N-hydroxyboranamine", "N,N,1,1-tetramethylboranamine", "1-methyl-N-(methylboranyl)boranamine", "N,N′-bis(butylboranyl)boranediamine", "N,N,N′,N′-tetrakis(trimethylsilyl)boranediamine", "1,1,1-trimethylsilanamine", "methylsilanetriamine", "N-silylsilanamine", "silanetetramine", "1,1,1-trimethyl-N-(trimethylsilyl)silanamine". The parent is the atom that holds every amine nitrogen (P-44.1.1), so "N¹,N²-bis(diphenylboranyl)ethane-1,2-diamine"; where one nitrogen joins silicon or boron and carbon, silicon or boron is the senior parent (P-44.1.2), so (CH₃)₃Si–NH–C₆H₅ is now "1,1,1-trimethyl-N-phenylsilanamine" (it was "N-(trimethylsilyl)aniline", which is still read). A ring with nitrogen stays the parent: "N-(dimethylboranyl)pyridin-2-amine".
- Nitriles and carboxylic acids on borane and silane (P-68.1.5.1, P-68.2.5): "boranecarbonitrile", "silanecarbonitrile", "trimethylsilanecarbonitrile", "ethylsilanecarboxylic acid", "trimethylsilanecarboxylic acid", in place of "boranylmethanenitrile" and "(trimethylsilyl)formic acid".
- Chains of boron (P-68.1.1.2): "diborane(4)", "triborane(5)", "tetramethyldiborane(4)", "diboroxane", "tetramethyldiboroxane", "tetramethyldiborathiane". "diborane" without its number of hydrogens is the bridged B₂H₆, which Formula does not draw, so it is not read as a chain.
- Triesters of boric acid: "trimethyl borate", "ethyl dimethyl borate", "triphenyl borate" (they came out as "[(dimethoxyboranyl)oxy]methane").
- Boron takes a double bond in a ring (P-68.1.1.3.2), so a saturated ring boron is stated: "1H-borepine", "1H-borole", "2H-1,3,2-dioxaborole", "2-(methylsulfanyl)-2H-1,3,2-oxathiaborepine", and the unsaturated rings are named: "borinine", "1,3,5,2,4,6-triphosphatriborinine", "1,3,5,2,4,6-triazatriborinine". Because of this "2,2-difluoro-3,4,6-trimethyl-2H-1,3,2-oxazaborinin-3-ium-2-uide" now carries its "2H".
- Fusion names with boron (P-68.1.1.3.4): "5H-dibenzo[b,d]borole", "2-phenyl-2H,4H-[1,3,2]dioxaborolo[4,5-d]imidazole", "2-methyl-2H-1,3,2-benzodioxaborole", "1-methoxy-1,3-dimethyl-1H-1-benzoborol-1-uide"; they were von Baeyer names. The retained names "boranthrene", "selenanthrene", "phosphanthrene", "arsanthrene" and "silanthrene" are given and read (P-25.2.2.4).
- Multiplicative names take borane units: "(ethane-1,2-diyl)bis(dimethylborane)", "(1,4-phenylene)bis(dimethylborane)", "[1,2-phenylenebis(methylene)]bis(borane)".
- An acyl group on boron, silicon, germanium, tin, lead, phosphorus, arsenic or antimony is named as a ketone (P-64.1.2.1, P-64.3.2): "1-(trimethylsilyl)ethan-1-one" (it was "acetyltri(methyl)silane"), "1-silylethan-1-one", "1-phosphanylpropan-1-one", "1-(dimethylboranyl)ethan-1-one", "phenyl(trimethylsilyl)methanone", "1-(4,4,5,5-tetramethyl-1,3,2-dioxaborolan-2-yl)ethan-1-one". Where the atom belongs to an acid or its ester the acyl prefix stays ("acetylboronic acid", "diethyl acetylphosphonate"). The acyl names are still read.
- The letter of a fusion locant no longer counts in the alphabetical order of prefixes: a group such as "(3a-methyl-…-octahydro-1H-inden-2-yl)methyl" was sorted under "a" and so came before "methoxy" or "chloro"; it now stands where its first letter puts it.
- Russian: H₂Te is "теллан"; "теллуроводород" and "теллуран" are still read.

## 0.0.171

- Parent hydrides with no carbon are named and read as the parents they are. Formula named the derivatives ("dimethyldiphosphene", "dimethyltrisulfane") but not the bare structures: HP=PH is now "diphosphene", HAs=AsH "diarsene", HN=NH "diazene", and "diphosphane", "disulfane", "trisulfane", "triselane", "triazane", "triaz-1-ene", "disilane", "disiloxane" get their names (P-21.2, P-31.1.4.2.4). Rings without carbon are named too, "trisilirane", "pentazolidine", "octathiocane", and a ring of one element throughout drops its locants, "hexasilinane" (P-22.2.5). GeH4 is "germane", AsH3 "arsane" and H2Te "hydrogen telluride"; "arsine", "oxidane", "azane", "sulfane", "selane" and "tellane" are read. Read from a name, "diarsene" and "triselane" used to come out with free valences in place of hydrogen.
- Rings of repeating units and boron rings follow the Hantzsch–Widman rules throughout (P-22.2.6, P-68.1.1.3.2). The bare boron rings had no name: borazine is now "1,3,5,2,4,6-triazatriborinane", boroxin "1,3,5,2,4,6-trioxatriborinane", borthiin "1,3,5,2,4,6-trithiatriborinane", and "1,3,2,4-dithiadiboretane", "tetraboretane" and "1,3,5,2,4,6-triphosphatriborinane" are named. The P₃N₃ ring is "1,3,5,2,4,6-triazatriphosphinine" and no longer "triphosphorus trinitride". Rings without carbon that carry halogen atoms or ring =O groups are named, "2,2,4,4,6,6-hexachloro-1,3,5,2λ⁵,4λ⁵,6λ⁵-triazatriphosphinine", "2,4,6-trichloro-1,3,5,2,4,6-triazatriborinane"; such a name is given only when it reads back as the drawing. A ring of more than ten atoms of one element has no locants, "dodecasilacyclododecane" (P-22.2.5).
- More ring names are read: "borazine", "boroxin", "boroxine", "borthiin" and their derivatives ("2,4,6-trimethylborazine"); the "cyclo" names of rings of one element or of two in turn, "cyclotrisiloxane", "octamethylcyclotetrasiloxane", "decamethylcyclopentasiloxane", "cyclotriborazane", "cyclotetragermoxane", "cyclopentaazane", "cyclohexasilane", "cyclododecasilane"; and ten-membered Hantzsch–Widman names with all ten locants, "1,3,5,7,9,2,4,6,8,10-pentoxapentasilecane", which were too long for the reader, so that the D5 siloxane is now "decamethyl-1,3,5,7,9,2,4,6,8,10-pentoxapentasilecane".
- Groups written without locants on a saturated ring are read where they say one structure: all places filled ("dodecamethylcyclohexasiloxane", "hexadecamethyl-1,4,7,10-tetraoxacyclododecane"), or one group on each atom of the only element that can take one ("tetramethylcyclotetrasiloxane"). Formula used to put them on the first atoms with room, which drew "trimethyl-1,3,5,2,4,6-triazatriborinane" with methyl groups on N1, B2 and N3; such a name is no longer read.
- Multiplicative names for units that carry a charge: "1,1′-oxybis(4-nitrobenzene)", "4,4′-(ethane-1,2-diyl)bis(1-methylpyridin-1-ium)", "2,2′-(1,3-phenylene)di(propan-2-ylium)", "4,4′-oxydibenzoate" (P-72.5.1, P-73.5.1). A charged atom is never the central group.
- Chains of three or more sulfur, selenium, tellurium or oxygen atoms are multiplied as units, "1,1′-(ethane-1,2-diyl)bis(3-methyltrisulfane)" (P-51.4.1.2), and inside an arm they are written as one group, "trisulfanediyl", "peroxy". Disulfides keep their "disulfanyl" names (P-63.3.1).
- Central groups that end in phosphorus or arsenic with two units each, "3,3′,3″,3‴-[1,2-phenylenebis(arsanetriyl)]tetrapropanoic acid" (P-68.3.2.3.2.2), and the one-atom centres "boranetriyl", "arsanetriyl", "silanetetrayl", "germanetetrayl".
- A central chain named by skeletal replacement stands: "2,2′-(3,6,9,12-tetraoxatetradecane-1,14-diyl)dibenzoic acid" (P-51.3.1). Polyamine units joined through a larger centre are multiplied where a unit holds more amine groups than the centre would, "N¹,N¹′-[1,4-phenylenedi(ethane-2,1-diyl)]di(propane-1,3-diamine)", "N¹,N¹′-[azanediyldi(ethane-2,1-diyl)]di(ethane-1,2-diamine)" (P-62.2.4.1.3). With as many in each, a ring amine in the units is senior to chain amines in the centre, "N,N′-[1,4-phenylenebis(methylene)]dianiline" (P-44.1.2.2).
- Salts whose cation has a multiplicative name are named as salts, "1,1′-methylenedi(pyridin-1-ium) iodide", and read.
- Hydrazides: "N′,N‴-methylenediacetohydrazide" is named and read (P-15.3.2.2.1), and a halogen on the far nitrogen no longer turns the name into a hydrazine, "N′-bromoacetohydrazide".

## 0.0.170

- A central group with substituents of its own is numbered from its free valences, "(3,3,3-trifluoropropane-1,2-diyl)" where earlier versions wrote "(1,1,1-trifluoropropane-2,3-diyl)" (P-31.1.4.3.4), and a substituted benzene centre is written as a phenylene, "(4-methyl-1,3-phenylene)" (P-29.6.1). The older forms are still read.
- A double bond between two phosphorus atoms was lost from the name ("dimethyldiphosphane" for CH3–P=P–CH3). Such chains are now "diphosphene", "triphosph-1-ene", with E, Z or Ξ; the arsenic and antimony ones, which had no name, are "diarsene" and "distibene" (P-31.1.4.2.4). As groups they are "diphosphenyl", "diarsenyl", and as central groups "diphosphenediyl", "diarsenediyl": "4,4′-diarsenediyldiphenol" (P-68.3.2.3.2.2).
- Two like acyl groups on a chain of three or more oxygen, sulfur, selenium or tellurium atoms are named as ketone units: "1,1′-trisulfanediyldi(propan-1-one)", "1,1′-trioxidanediyldi(ethan-1-one)" in place of "diacetyltrioxidane" (P-68.4.1.3). Anhydrides and peroxyanhydrides keep their names.

## 0.0.169

- EDTA and its relatives get the Blue Book's multiplicative name, "2,2′,2″,2‴-(ethane-1,2-diyldinitrilo)tetraacetic acid": a central group may now end in nitrogen atoms that carry two units each ("nitrilo", P-15.3.2.1). The reader also takes "azanetriyl" for the same group.
- Central groups whose arms hold an imine bond are named and read with their configuration, "2,2′-{ethane-1,2-diylbis[(E)-azanylylidenemethanylylidene]}diphenol" (P-62.3.1.2).
- Units joined to the central group by double bonds are named and read: "(ethane-1,2-diylidene)", "hydrazinediylidene", "bis(azanylylidene)" (P-68.3.1.2). Where such a bond is drawn E or Z, the substitutive name is kept.

## 0.0.168

- Multiplicative names with a double bond in the central group keep its configuration: `1,1′-[(1E)-ethene-1,2-diyl]dibenzene`, `1,1′-[(1E,3E)-buta-1,3-diene-1,4-diyl]dibenzene`, `4,4′-[(Z)-diazenediyl]dibenzoic acid`. The reader draws the configuration such a name states. Where the configuration cannot be confirmed, the substitutive name is given.
- A ring named by replacement keeps the locant of its heteroatom in a multiplied name: `1,1′-methylenebis(1-azacyclododecane)`.
- Esters, chains of nitrogen atoms and central groups with a suffix of their own are not multiplied.

## 0.0.167

- Multiplicative names with central groups that have atoms of their own: `4,4′-carbonyldibenzoic acid`, `1,1′-sulfinyldibenzene`, `1,1′-sulfonyldibenzene`, `4,4′-triselanediyldibenzoic acid`, `4,4′-diselenoxanediyldiphenol`.
- Tin, lead, phosphorus, arsenic and antimony hydrides as multiplied units: `(thiophene-2,5-diyl)bis(trimethylstannane)`, `(ethane-1,2-diyl)bis(dimethylphosphane)`, `(1,2-phenylene)bis(arsane)`.
- Central groups with arms: `1,1′-[1,4-phenylenebis(oxy)]dibenzene`, `1,1′-[methylenebis(oxy)]dibenzene`, `2,2′-[ethane-1,2-diylbis(oxy)]diacetic acid`, `7,7′-[carbonylbis(azanediyl)]di(naphthalene-2-sulfonic acid)`. An arm no longer splits a carbon chain: `[hexane-1,6-diylbis(oxy)]`.
- One-atom central groups with a substituent: `4,4′-(hydroxyphosphoryl)dibenzoic acid`, `4,4′-(acetylazanediyl)dibenzoic acid`, `2,2′-(methylazanediyl)di(ethan-1-ol)`.
- Added hydrogen is not counted as a level of enclosing marks: `1,1′-carbonothioyldi(pyridin-2(1H)-one)`; a unit that holds a bracketed group is enclosed in braces.

## 0.0.166

- Multiplicative names (P-15.3.2): the place where the central group is attached takes the lowest locant the unit allows, "1,1′-methylenebis[3-bromo-4-(chloromethyl)benzene]".
- Chain units on ring atoms are multiplied: "2,2′-(naphthalene-2,3-diyl)diacetic acid", "3,3′-(1,4-phenylene)di(propan-1-ol)" (P-15.6.1.4).
- Silane units are written as they are named alone and take no locants: "(benzene-1,3,5-triyl)tris(trimethylsilane)", "peroxybis(trimethylsilane)".
- A unit whose other places all carry one halogen has no locants: "1,1′-methylenebis(pentafluorodisilane)", "4,4′-sulfanediylbis(tetrafluoropyridine)".
- A substituted silicon atom as the central group: "N,N′-[ethenyl(methyl)silanediyl]bis(N-methylacetamide)".
- "di(decanoic acid)": a unit that begins with a numerical term is enclosed.
- Rings on a silicon or germanium centre without a suffix of their own are its substituents: "bis(4,5-dihydrothiophen-2-yl)dimethylgermane".

## 0.0.165

- Amine units joined through their nitrogen are multiplied only where the bridge with those nitrogens is not the senior parent (P-44.1.1): "N¹,N¹,N²,N²-tetramethylethane-1,2-diamine" and "N,N′-diethylmethanediamine" are substitutive names again; "N,N′-oxybis(N-methylmethanamine)" and "N¹,N¹′-methylenedi(ethane-1,2-diamine)" stay multiplicative.

## 0.0.164

- Peroxides and polysulfides that end on silicon: "[(disilanylmethyl)peroxy]disilane", "2-(disilanyldisulfanyl)-1,1,1-trimethyldisilane", "(methylperoxy)silane".
- Phosphorus atoms joined by oxygen, sulfur, selenium or tellurium in an open chain: "1,3-dimethyldiphosphoxane", "ethylidene(methylidene)triphosphoxane" (P-21.2.3.1).
- No locants for two doubly bonded groups that only the end atoms of a chain can carry: "dimethylidenedisilane" (P-14.3.4.4).

## 0.0.163

- No locants where every substitutable hydrogen is replaced by the same group (P-14.3.4.5): "hexachloroethane", "hexafluorobenzene", "heptafluorobutanoic acid", "octafluoropropanimidamide", "tetrafluorourea", "(pentafluorophenyl)methanol", "1-chloro-2-(pentafluoroethyl)benzene". The reader takes these names, and no longer guesses the places of a partly substituted ring named without locants.
- Halogens on sulfur, selenium and tellurium: "methyl thiohypochlorite" (P-61.3.2.2), "(chlorosulfanyl)acetic acid", "(bromodisulfanyl)methane". Fluorine and the other halogens on amine, imine, amidine and urea nitrogens: "N,N-difluoromethanamine", "N-chloropropan-2-imine", "(difluoroamino)acetic acid".
- Units joined through the nitrogen of their suffix are multiplied: "N,N′-oxybis(N-methylmethanamine)", "N,N′-methylenediethanamine" (P-15.3.2.4.1, P-62.2.5.2).
- Nitrile oxides: "acetonitrile oxide", "benzonitrile oxide".
- A carbon doubly bonded to silicon, germanium, phosphorus or arsenic is an ylidene group on the hydride: "methylidenephosphane", "difluoro(methylidene)germane", "1-chloro-2-ethylidenedisilane".
- "di(propan-2-ylidene)hydrazine" and "N¹,N¹′-methylenedi(pentane-1,3,4-triamine)" take "di", not "bis".

## 0.0.162

- Where a system with a ring fused across two others has no fusion name for its heteroatoms, the hydrocarbon's fusion name takes replacement prefixes (P-25.5.1): "6H-1,7-dioxacyclopenta[cd]indene", "1,2,3,4,5,6-hexaazacyclopenta[cd]pentalene". The reader takes such names.
- A benzo heterocycle is one attached component (P-25.2.2.4, P-25.5): "6H-[1,4]benzothiazino[3,2-b]quinoline", "6H-[1,3]benzoxazino[3,4-a]indole", "2H-[1,3]benzodioxino[6′,5′,4′:10,5,6]anthra[2,3-b]azepine".
- After a bridge prefix a benzo heterocycle keeps its locants after a hyphen: "2H,7H-4a,7-ethano-1-benzopyran", "1H,3H-3a,7a-methano-2-benzofuran". The bracketed form is still read.
- The base component of a fusion name holds a heteroatom where the system has one, and a lesser attached component does not take the place of a senior one (P-25.3.1.3, P-25.3.4.1.1).

## 0.0.161

- Fusion prefixes of the second order that are peri-fused to their host (P-25.3.4.2.4): "7H-indeno[7′,1′:5,6,7]cycloocta[1,2,3-de]quinoline", "cyclobuta[1,7]indeno[5,6-b]naphthalene". The reader takes them too.
- Identical second-order prefixes with locants of their own are written together: "dithieno[2′,3′:3,4;2′′,3′′:6,7]cyclohepta[1,2-d]imidazole".
- A ring fused on across three atoms of its base adds a bond and no atom: "cyclopropa[de]anthracene".
- A component may share four bonds with its base ("2H,6H-quinolizino[3,4,5,6,7-defg]acridine"), and pentalene serves as a prefix ("pentaleno[2,1-b]pyridine", "cyclopenta[ij]pentaleno[2,1,6-cde]azulene").
- Fused numbering: an interior heteroatom lies as near as it can to the lowest-numbered fusion atom (P-25.3.3.1.2 (e)): "6H-quinolizino[3,4,5,6-ija]quinoline".
- Branched polyspiro systems: the spiro atoms take the lowest locants as a set (P-24.2.3.1), and systems of up to ten rings are named: "tetraspiro[2.2.2.2⁹.2.2¹⁴.2⁶.2³]icosane", "nonaspiro[…]henicosane".
- Spiro systems with three or four indicated hydrogens: "1H,1′H,1″H,3′H-2,2′:7′,2″-dispiroter[naphthalene]".
- A λ⁵ phosphorus spiro atom may carry a double bond of a mancude ring: "3H-2λ⁵-spiro[[1,3,2]benzoxazaphosphole-2,2′-[1,3,5,2]triazaphosphinine]".

## 0.0.160

- Multiparent fusion names for larger systems (P-25.3.7.1): "benzo[1,2-f:4,5-g′]diindole", "phenanthro[4,5-bcd:1,2-c′]difuran", "1H-benzo[1,2:3,4:5,6]tri[7]annulene", "pyrazino[2,1,6-cd:3,4,5-c′d′]dipyrrolizine". The senior interparent component is chosen: "anthra[2,1,9-def:6,5,10-d′e′f′]diisoquinoline". Three-ring names follow: "benzo[1,2:4,5]di[7]annulene", "benzo[1,2-c:3,4-c′]bis([1,2,5]oxadiazole)".
- Bridged fused names with two bridges (P-25.4.3): "1,4-epoxy-5,8-methanonaphthalene", "1,4:6,9-dimethanooxanthrene", "6,13-ethano-6,13-methanodibenzo[b,g][1,6]diazecine". The fused system keeps as many atoms and as few heteroatoms as it can: "1,4-epoxynaphthalene", not "1,3-etheno[2]benzofuran". Bridge atoms are numbered by P-25.4.5.
- Rings of more than ten members are components of fusion names (P-25.2.2.1.2): "1H-3-benzazacycloundecine", "9H-dibenzo[g,p][1,3,6,9,12,15,18]heptaoxacycloicosine", "[1,4,7,10]tetraoxacyclohexadecino[13,12-b:14,15-b′]dipyridine". Crown ethers with benzo rings get fusion names: "2,3,5,6,8,9,11,12-octahydro-1,4,7,10,13-benzopentaoxacyclopentadecine".
- Chains with silicon, germanium, tin or lead next to another heteroatom are named by skeletal replacement where four heterounits are present (P-21.2.3.2): "7,10-dioxa-2-thia-4-silaundecane", "2-oxa-7-thia-3,6-disilaoctane", "3-oxa-6-thia-1,2,7,8-tetrasilaoctane".
- Von Baeyer cages: of numberings alike in every other way, the one with the lower locants in the order the descriptor cites them: "pentacyclo[3.3.0.0²,⁴.0³,⁷.0⁶,⁸]octane".
- Anthracene and the like serve as attached components ("anthra[2,3-d][1,3]oxazole").
- The reader takes descriptors with a fusion locant in the compound locant ("[1(14a)E]").

## 0.0.159

- The base of a fusion name follows more of the rules of P-25.3: of two components alike in rings and heteroatoms, the one with more rings in a horizontal row is the base ("quinolino[4,3-b]acridine", "benzo[pqr]tetraphene"), and hydrocarbons rank as in the list of P-25.8.2.
- Hydrocarbons of four and five rings can be the base: "benzo[m]tetraphene", "benzo[a]tetracene", "benzo[e]pyrene", "dibenzo[b,h]biphenylene", "benzo[k]fluoranthene". Fused systems of up to nine rings get fusion names.
- The base is placed so that no second-order prefixes are needed and like components can be cited together: "cyclopenta[h]indeno[2,1-f]naphtho[2,3-a]azulene", "dinaphtho[1,2-c:2′,1′-m]picene". Letters are compared as a set first: "furo[3,2-h]pyrrolo[3,4-a]carbazole".
- A repeated component has the locants of its second citation primed: "5H-furo[3,2-g]dipyrano[2,3-b:3′,4′,5′-de]quinoline". The indacenes are attached components: "as-indaceno[2,3-b]-s-indaceno[1,2-e]pyridine".
- Fixed: a peri-fused system could be numbered two ways depending on how it was drawn.
- Fixed: some bridged rings with phosphorus took seconds to name in 0.0.158.
- The reader takes multiplied prefixes with letters alone ("dibenzo[b,h]biphenylene") and the larger hydrocarbons as bases.

## 0.0.158

- Fusion names for ring systems with phosphorus, arsenic, silicon or germanium, which had von Baeyer names before: "2H-1,3,2-benzodioxaphosphole", "1H-1-benzosilole", "5,5-dimethyl-5H-dibenzo[b,d]silole", "5H-[1,3]dioxolo[4,5-d][1,2]oxaphosphole", "2H-5λ⁵-phosphinino[3,2-b]pyran". Read back as well.

## 0.0.157

- Spiro systems with ring-system components and a heteroatom at the spiro centre (P-24.8): silicon ("2-sila-2,3′-spirobi[bicyclo[3.2.1]octane]"), and sulfur or phosphorus with a λ mark on the lower of the atom's two locants ("2λ⁴,2′-spirobi[[1,3,2]benzodioxathiole]", "1′H,3′H-1λ⁴,1″λ⁴-dispiro[thiane-1,2′-benzo[1,2-c:4,5-c′]dithiophene-6′,1″-thiolane]"). Read back with the mark on either locant.
- Components of a spiro name are ordered by their Roman letters before the italic fusion letters: "cyclopentane" comes before "cyclopenta[b]pyran" (P-24.6).

## 0.0.156

- Ring assemblies (P-28) joined by a double bond: "1,1′-bi(cyclopentylidene)", "9,9′-bifluorenylidene", "2,2′-bi(1,3-dithiolylidene)", with the descriptor of the junction where two configurations are possible.
- Indicated hydrogen of a ring assembly stands in front of the whole name: "6H,6′H-2,2′-bipyran", "1H,1′H-2,2′-biindole", "2H-1,2′-bipyridine"; none where the junction leaves none ("1,1′-bipyrrole", "3a,3′a-biindene").
- Assemblies of rings named by replacement take the "a" prefixes in front of the hydrocarbon assembly, with unlike heteroatoms too: "3,3′-dioxa-1,1′-bi(cyclotetradecane)", "5-aza-5′-phospha-2,2′-bi(bicyclo[2.2.2]octane)".
- All of these are read back.
- The xylenes are named "1,2-xylene", "1,3-xylene" and "1,4-xylene" when unsubstituted (P-22.1.3).

## 0.0.155

- Retained parent hydrides (P-2): "toluene" (unsubstituted only), "adamantane" and "cubane" with their derivatives ("adamantan-1-ol"), "1,2-oxazolidine" and "1,2-thiazolidine".
- The phosphorus and arsenic analogues of the nitrogen ring systems are named and read (Table 2.9): phosphindole, isophosphindole, phosphindolizine, phosphinoline, isophosphinoline, phosphinolizine, acridophosphine, phosphanthridine and their arsenic counterparts.
- Three-membered rings: "irene" unless nitrogen is the only heteroatom ("oxazirene"), and no locants for the heteroatoms ("3H-diazirine", "diaziridine"); the older spellings are read.
- Chains of 61 to 100 carbons are named and read ("heptacontane", "hectane").

## 0.0.154

- Anhydrides (P-65.7): sulfinic anhydrides are named ("benzenesulfinic ethanesulfonic anhydride"), as are "acetic cyanic anhydride" and anhydrides of compounds drawn with a charged nitro group.
- With an oxygen and a sulfur link in one compound the oxygen link is the anhydride and the other is a prefix: "acetic 5-(acetylsulfanyl)-5-oxopentanoic anhydride".
- Thioperoxyanhydrides and mixed peroxyanhydrides: "acetic thioperoxyanhydride", "S-acetic O-propanoic thioperoxyanhydride", "acetic propanoic peroxyanhydride".
- Dianhydrides: "diacetic butanedioic dianhydride", "acetic methanedisulfonic propanoic dianhydride", "diacetic butanedioic bis(thioanhydride)", "diacetic butanebis(thioic) dianhydride".
- A free carboxylic or sulfonic acid group is senior to an anhydride link: "4-(acetyloxy)-4-oxobutanoic acid", before "acetic butanedioic anhydride".
- The reader takes "acetic boric monoanhydride" and suffixes on methane without locants ("methanedisulfonic acid").

## 0.0.153

- Di-, tri- and polycarbonic acids with replaced oxygens are named and read (P-65.2.3.1): "2-thiodicarbonic acid", "1-imidodicarbonic acid", "2-peroxydicarbonic acid", "1,2,3,4,5-pentaimidotricarbonic acid", "pentathiodicarbonic acid", "chlorodicarbonic acid", "1-amido-2-thiodicarbonic acid", "1-hydrazido-2,4-diimidotricarbonic acid". A lone sulfur at an end carbon is placed by a letter, "1,3-dithiodicarbonic S¹,S³-acid"; a name without the letter is read with the hydrogen on sulfur.

## 0.0.152

- On a ring, the groups of imidic, hydrazonic and peroxy acids are named with the prefixes of P-65.1.3 and P-65.1.4.2: "4-(C-hydroxycarbonimidoyl)benzoic acid", "4-(C,N-dihydroxycarbonimidoyl)benzoic acid", "4-[(Ξ)-C-hydroxycarbonohydrazonoyl]benzoic acid", "2-carbonoperoxoylbenzoic acid". At the end of a chain the plain prefixes stay ("4-hydroxy-4-iminobutanoic acid"). The reader takes these and "(hydroperoxycarbonyl)".
- Thio and seleno acids on a ring nitrogen are named as the ring's suffix: "piperidine-1-carbodithioic acid", "piperidine-1-carbothioic O-acid", "piperidine-1-carboselenoic Se-acid"; the halide follows, "piperidine-1-carbothioyl fluoride".
- Imidic, hydrazonic and peroxy acids with sulfur, selenium or tellurium in place of an oxygen are named and read (P-65.1.5.1, P-65.1.5.3): "butanehydrazonoselenoic acid", "N-hydroxycyclohexanecarboximidoselenoic acid", "N-hydroxyethanimidothioic acid", "naphthalene-2-carboperoxothioic acid".

## 0.0.151

- A typed ester name that does not say which atom carries the organyl group, such as
  "methyl ethanethioate", is drawn as both esters with "and/or" between them
  (O-methyl and S-methyl ethanethioate). Such esters do not interconvert, so the name
  stands for either. It was not read before. The same for selenium and tellurium
  ("methyl ethaneselenoate") and for the sulfonic kind ("methyl methanesulfonothioate",
  which was read as the O-ester alone).
- The acids are different: their two forms interconvert, so a name without the letter
  ("ethanethioic acid") is drawn in one form, the hydrogen on the heavier atom.

## 0.0.150

- Esters of a polybasic thio, seleno or telluro acid whose groups sit on unlike atoms
  take a letter for each group (P-65.6.3.3.7): "O,S-dimethyl butanebis(thioate)",
  "O-ethyl S-methyl butanebis(thioate)", "O,Se-dimethyl butanebis(selenoate)" (was
  "S-methyl 4-methoxy-4-sulfanylidenebutanethioate"). Where the two ends of the acid
  differ and the groups are alike, or the acids are of different kinds, one ester is
  named and the other is a prefix, as before.

## 0.0.149

- Selenium and tellurium acid groups beside a senior group are named as prefixes
  (P-65.1.5.2): "4-oxo-4-selanylbutanoic acid", "4-(selanylcarbonyl)benzoic acid".
  These compounds had no name.
- Several such groups in one compound: "butanebis(selenoic Se-acid)",
  "benzene-1,4-dicarboselenoic Se-acid", "hexanebis(diselenoic acid)". Where the groups
  are unlike, the senior one is the suffix: "4-oxo-4-selanylbutaneselenoic O-acid".
- A ring's –C(=S)SH and –C(=Se)SeH groups take the preferred prefixes "dithiocarboxy" and
  "diselenocarboxy" (P-65.2.1.6): "4-(dithiocarboxy)benzoic acid" (was
  "4-(sulfanylcarbonothioyl)benzoic acid").
- A substituted chalcogen group on a carbonyl prefix is enclosed:
  "4-[(methylsulfanyl)carbonyl]benzoic acid" (was "4-(methylsulfanylcarbonyl)benzoic acid").
- The prefixes "thiocarboxy", "dithiocarboxy", "selenocarboxy" and their kind are read.
- Every acid group of a thio, seleno or telluro acid esterified (P-65.6.3.3):
  "S,S-dimethyl ethanebis(thioate)", "Se,Se-dimethyl butanebis(selenoate)", "dimethyl
  butanebis(dithioate)", "S,S-dimethyl benzene-1,4-dicarbothioate" (was "S-methyl
  4-(methylsulfanyl)-4-oxobutanethioate" and the like).
- A thio acid name without its letter is read, the hydrogen on the sulfur:
  "ethanethioic acid", "benzene-1,2-dicarbothioic acid"; "hexanebis(thioic acid)" was
  read with it on the oxygen. "2-(thiocarboxy)benzene-1-carbothioic S-acid" is read.

## 0.0.148

- Carbon acids with selenium or tellurium in place of oxygen are named and read
  (P-65.1.5.1): "ethaneselenoic Se-acid", "benzenecarboselenoic Se-acid",
  "ethaneselenothioic S-acid", "ethane(diselenoic acid)", "ethanetelluroic Te-acid".
  They had no name, or were named as alcohols ("1-selanylideneethan-1-ol").
- Their esters and amides: "Se-methyl ethaneselenoate", "O-ethyl hexaneselenoate",
  "ethaneselenoamide", "benzenecarboselenoamide".
- Their salts and anions: "sodium ethaneselenoate", "calcium bis(ethaneselenoate)",
  "sodium ethane(diselenoate)", "ethaneselenoate".
- A name without the acid's letter is read with the hydrogen on the heavier atom:
  "hexaneselenoic acid".
- A thio, seleno or telluro acid's anion beside a cation in one molecule takes the
  acid's suffix, whichever atom the charge is drawn on:
  "3-(trimethylazaniumyl)propanethioate", "1-methylpyridin-1-ium-2-carbothioate"
  (was "1-sulfanylidene-3-(trimethylazaniumyl)propan-1-olate").

## 0.0.147

- The selenium and tellurium acid groups and the replaced sulfur ones are named as prefixes
  below a senior group (IUPAC P-65.3.2): "3-selenonopropanoic acid",
  "2-(trithiosulfo)benzoic acid", "3-(sulfanylsulfonyl)propanoic acid",
  "3-(hydroperoxysulfonyl)propanoic acid", "3-(S-hydroxysulfonimidoyl)propanoic acid".
- Their anions, salts, esters and amides are named: "sodium methaneselenonate",
  "methanesulfonothioate", "methyl methaneselenonate", "S-methyl methanesulfonothioate",
  "O-methyl methanesulfonothioate", "ethaneselenonamide", "methanesulfonothioamide".
- A name of such an acid without the letter before "acid" is now read with the hydrogen on
  the heavier atom ("methanesulfonothioic acid" as the S-acid).
- "methanesulfinate" and other chain sulfinate anions are read; only the benzene ones were.
- Salts of thio acids with the charge on sulfur are named (P-65.6.2.1): "sodium
  ethanethioate", "potassium benzenecarbothioate", "calcium bis(ethanethioate)",
  "sodium methanesulfonothioate". They had no name before. The anion alone is
  "ethanethioate", whichever of its two atoms the charge is drawn on (was
  "1-sulfanylideneethan-1-olate").
- Esters of sulfinic acids are named as esters: "methyl methanesulfinate", "ethyl
  benzenesulfinate" (was "[(methanesulfinyl)oxy]methane"), and these names are read.

## 0.0.146

- Selenium and tellurium acids of the sulfonic and sulfinic kind are named (IUPAC P-65.3.1):
  "methaneselenonic acid", "benzenetellurinic acid". They had no name before.
- So are the acids made from them, and from sulfonic and sulfinic acids, by functional
  replacement: "methanesulfonoperoxoic acid", "methanesulfonothioic S-acid",
  "ethanesulfonothioic O-acid", "methanesulfinimidic acid", "ethanesulfonodiimidic acid",
  "benzenesulfonohydrazonic acid", "naphthalene-2-selenonohydrazonimidothioic acid".
- These names are read back.

## 0.0.145

- An anion named from another resonance form of its drawing no longer takes an E or Z from the
  layout: a double bond that the drawing shows as a single bond is of open configuration.
  Three amide anions had changed from (E) to (Z) when the drawing rules changed in 0.0.143.
- An azanide beside an azido, nitro or diazo group keeps its own name:
  "acetyl(2-azidoethyl)azanide", not "1-[(2-azidoethyl)imino]ethan-1-olate".

## 0.0.144

- Selenium and tellurium analogues of ketones are named by their suffixes (IUPAC P-64.6):
  "hexane-3-selone", "propane-2-tellone", "cyclohexaneselone", "imidazolidine-2-selone".
  Before, selenium was written as a prefix ("3-selanylidenehexane") and the tellurium
  compounds had no name.
- They rank below the thione: "4-selanylidenepentane-2-thione", "4-selanylidenepentan-2-one".
- A C=S or C=Se on a chain of chalcogens is named as a pseudoketone (P-68.4.2.4):
  "1-(methyldisulfanyl)ethane-1-thione", "1-{[(methylsulfanyl)oxy]selanyl}propane-1-selone".
- "selone" and "tellone" names are read.

## 0.0.143

Drawings follow the IUPAC recommendations of 2008 on structure diagrams ("Graphical
representation standards for chemical structure diagrams") in twelve more places. The first
group changes the drawings Formula makes itself, from SMILES or from a name:

- A drawing is turned the way the recommendations ask (GR-3.1, GR-3.2.1, GR-3.4.2, GR-3.4.3):
  chains and fused ring systems lie level, six-membered rings stand on a corner, the acid or
  other principal group is on the right and the ring system on the lower left, whichever end
  of the SMILES it was written from. Octane was drawn climbing at 60°, naphthalene tilted.
  A fused system has its smaller rings to the right and its extra rings to the upper right
  (steroids and purines come out in their usual orientation); a single hetero ring has its
  heteroatom at the foot.
- A C=O on a chain points up (GR-3.2.2), and a chain runs straight through its branch points.
- Rings of nine and more atoms are drawn puckered, like the outline of a row of fused rings,
  instead of as regular polygons (GR-3.3.2). Heteroatoms without groups point inward (the
  oxygens of 18-crown-6), groups stand on corners that point outward. A triple bond in a ring
  is straight. Large rings that are fused to other rings are drawn as before.
- Rings of four and eight atoms stand on a bond like the others (GR-3.4.2): cyclobutane is a
  square, not a diamond.
- An atom with four bonds is drawn by what is on it (GR-4.1.3): the two S=O of a sulfonyl
  group lie opposite each other; two end atoms on a chain atom stand 60° apart and the chain
  keeps its zig-zag; CF3 and tert-butyl have one bond straight on; four like groups make an
  upright cross. Before, every such atom was a cross at whatever angle the first bond had.
- A group on a ring-fusion atom stands outside the rings (GR-4.2.2); the methyl of
  4a-methyldecalin was drawn inside one.
- Two groups on one ring atom stand 60° apart (GR-4.2.3); on a six-membered ring a chain next
  to a single atom goes straight out with the atom beside it.
- The parts of a salt: the larger part on the left, of parts of like size the cation; two or
  more one-atom ions in a column beside the larger part (GR-7.2). Before, they stood in the
  order they were written.
- Ethane, ethene and ethyne are written "H3C–CH3", not drawn as a bare line (GR-2.1.2).

The second group changes how every drawing is shown, drawings made by hand and older files
included:

- The middle carbon of two double bonds in a line (allene, carbon dioxide) and a charged
  carbon at the end of a bond are written out (GR-2.1.2); "C=C=C" read as one long double bond.
- Hydrogens go above or below the symbol when bonds leave it to both sides (GR-2.1.7): the NH
  at the top or foot of a ring. The bond to "Cl", "Br" and other two-letter symbols at the end
  of a bond points at the letter next to it, not between the letters (GR-2.1.5).
- A radical dot follows the symbol and its hydrogens, raised, with the charge after it
  (GR-5.3, GR-5.5): "CH3•". Two unpaired electrons are "2•"; two dots side by side would read
  as a lone pair. On a carbon that is not written the dot stays where it was.
- Hydrogen chloride and water on their own are "HCl" and "H2O", not "ClH" and "OH2".
- The second line of a double bond is not shortened at an end that has nothing on its side
  (GR-1.10). A double or triple bond stops short of a charge written on its side of the symbol.

Not changed: Clean Up, which still spreads four bonds evenly; a one-atom ion is not yet put
next to the atom it belongs to; identical parts of a salt are still drawn each.

## 0.0.142

- Thioaldehydes and their selenium and tellurium analogues are named by their own suffixes
  (IUPAC P-66.6.3): "ethanethial", "pentanedithial", "hexaneselenal", "pentanetellural",
  "benzenecarbothialdehyde", "cyclohexanecarboselenaldehyde". Before, they were written as
  "1-sulfanylidenepropane" or "(methanethioyl)benzene".
- These groups rank below the aldehyde and above ketones, alcohols and amines:
  "3-oxobutanethial", "3-hydroxypropanethial", but "3-sulfanylidenepropanal".
- The names are read back, with the older forms "thioacetaldehyde", "thiobenzaldehyde",
  "thioformyl", "selenoformyl", "selenoxo" and "telluroxo".

## 0.0.141

- R–S–OH, R–O–SH and their selenium and tellurium kin are named (P-63.4.2):
  "methane-SO-thioperoxol", "propane-1-OS-thioperoxol", "methane-SSe-selenothioperoxol",
  "benzene-1,4-bis(SO-thioperoxol)", and the anions, "methane-SO-thioperoxolate". R–S–OH had
  no name before.
- Below a senior group they are prefixes: "(hydroxysulfanyl)acetic acid",
  "3-(sulfanyloxy)propanenitrile" (was "3-[(sulfanyl)oxy]propanenitrile"),
  "4-[(hydroxyselanyl)methyl]benzoic acid".
- Read as well: "methanesulfenic acid", "benzeneselenenic acid", and the prefixes
  "SO-thiohydroperoxy", "OSe-selenohydroperoxy".
- Fixed: a compound with –S–SH and –Se–SeH, or –O–OH and –S–SH, was named as if the two groups
  were the same ("ethane-1,2-bis(dithioperoxol)"). It has no name now; putting two kinds of
  these groups in their order is not done yet.

## 0.0.140

- A sulfine, R₂C=S=O, states the configuration of its C=S bond: the group is bent at the
  sulfur, so the oxygen stands on one side or the other. "[(Z)-propylidene]-λ⁴-sulfanone",
  "[(E)-butan-2-ylidene]-λ⁴-sulfanone"; "[(Ξ)-propylidene]-λ⁴-sulfanone" where nothing is
  stated. Drawn bent it is E or Z as drawn; drawn in one line, or written in SMILES without
  marks, it is of open configuration.
- Read as well: the charge-separated drawing C=S⁺–O⁻ with its SMILES marks, and the older
  names "(Z)-propanethial S-oxide", "propanethial oxide", "(E)-butane-2-thione S-oxide".
- Thioaldehyde names are read: "propanethial", "hexanedithial".
- Fixed: the reader could not turn over a double bond whose first atom in the file was the
  other end, so some stated E and Z were left open.

## 0.0.139

- The C=N bond of an N–H imine, an amidine, a guanidine, an imidic acid and its ester is no
  longer marked as of open configuration: "ethanimine", "ethanimidamide",
  "N′-hydroxybenzenecarboximidamide", "methyl ethanimidate", "2-iminopropanoic acid". The two
  forms change places at room temperature, and the Blue Book gives that bond no descriptor. This
  takes back that part of 0.0.137.
- The compound's other descriptors stay: "(2S)-2-hydroxypropanimidamide",
  "(2Ξ)-but-2-enimidamide". A configuration that is drawn on such a bond is still cited:
  "(Z)-N′-methylethanimidamide".
- Unchanged: oximes, N-substituted imines, hydrazones and H–N=N keep the capital xi where the
  configuration is open: "(Ξ)-N-hydroxyethanimine", "(Ξ)-N-methylethanimine",
  "(Ξ)-ethanehydrazonamide", "(Ξ)-methyldiazene".

## 0.0.138

Double bonds in rings of eight and more members (Blue Book P-93.5.1.4.1).

- A name or SMILES that does not state the configuration gives a bond of open configuration:
  "cyclooctene" is drawn with a wavy ring bond and named "(Ξ)-cyclooctene". Until now it came
  out as Z, from the way the ring happened to be laid out.
- A stated configuration is read and drawn, trans too: "(E)-cyclooctene",
  "(1Z,3E)-cyclodeca-1,3-diene", "(6E)-1-oxacycloundec-6-ene". SMILES marks on a ring double
  bond are read ("C1CCC/C=C/CCC1" is "(E)-cyclononene") and written again on export.
- A ring drawn by hand is named as it is drawn, E or Z.
- A ring that is a substituent cites its double bond inside its own marks:
  "2-{[(4Z)-cyclooct-4-en-1-yl]oxy}ethan-1-ol".
- A fused ring system with added hydrogens cites the double bond of its large ring:
  "(12E)-2-fluoro-6,7-dihydro-5H-dibenzo[c,g]azonin-5-one",
  "(6Z)-2,3,4,5-tetrahydro-1H-2-benzazonin-1-one". A fully unsaturated one ("21H,22H-porphyrin")
  has none.

## 0.0.137

A stereodescriptor is now left out only where a double bond cannot have two configurations
(Blue Book P-91.2.2). Four cases that Formula used to leave without one:

- A nitrogen that carries only a hydrogen besides its double bond: the hydrogen and the lone pair
  differ (P-93.4.2.1.3), so the bond is of open configuration unless the hydrogen is drawn.
  "(Ξ)-ethanimine", "(2Ξ)-butan-2-imine", "(Ξ)-methyldiazene", "2-[(Ξ)-imino]propanoic acid".
  "propan-2-imine" and "methanimine" have none, and neither have the anion "ethaniminide" and the
  radical "propan-1-iminyl".
- Amidines, amidoximes, imidic and hydrazonic acids and their esters and halides:
  "(Ξ)-ethanimidamide", "(Ξ)-N′-hydroxybenzenecarboximidamide", "methyl (Ξ)-ethanimidate",
  "(Ξ)-cyclohexanecarboximidoyl chloride". A drawn configuration is cited as E or Z.
- Cumulenes with an odd number of double bonds (P-93.4.2.3): "(2Z)-hexa-2,3,4-triene",
  "(2E,6E)-octa-2,3,4,6-tetraene", read and drawn too. The descriptor has the locant of the atom
  the double bonds start at. Carbon chains only.
- Rings of eight and more members in spiro and von Baeyer systems and in rings with heteroatoms
  (P-93.5.2.3, P-93.5.3.3): "(2Z,8Z)-spiro[4.7]dodeca-2,8-diene", "(2Z)-bicyclo[9.2.2]pentadec-2-ene",
  "(6Z)-1-oxacycloundec-6-ene". Where one ring bond is cited, the system's other ring double bonds
  are cited with it. Systems up to bicyclo[3.3.3]undecane have none.

Not changed: "carbamimidoyl", "carbamimidamido" and the "-imidamido" prefixes, guanidines and
formazans are still written without a descriptor, and SMILES export does not write the
configuration of a cumulene.

## 0.0.136

- An N=N double bond whose configuration the drawing leaves open takes the capital xi again,
  as every double bond that can have two configurations does (Blue Book P-91.2.1.2.1,
  P-93.4.2.1.3): "(Ξ)-diphenyldiazene", "4-[(Ξ)-phenyldiazenyl]phenol",
  "(1Ξ)-1,3-diphenyltriaz-1-ene", "(Ξ)-diphenyldiazene oxide". This takes back the change of
  0.0.129. A name written without a descriptor is still read, as a bond of open configuration.

## 0.0.135

- Fused ring systems with a ring that is not six-membered are numbered from their drawing, as
  the Blue Book asks (P-25.3.2.3, P-25.3.3.1.1). Formula used to choose the direction of
  numbering by the lowest heteroatom locants alone; the orientation of the drawing comes
  first. Each ring takes one of the permitted shapes, the drawing with the most rings in a
  horizontal row is taken, then the one with the most rings at the upper right, and the
  numbering starts in the uppermost ring, the one furthest right. Systems of four rings and
  more with five-, seven- or eight-membered rings are affected: "11H-benzo[a]carbazole" was
  "5H-benzo[a]carbazole", "10H-furo[3′,2′:4,5]indeno[2,1-b]pyridine" was "4H-…",
  "6,6a-dihydroisoindolo[2,1-a]quinolin-11(5H)-one" was "…-6(10bH)-one", "as-indacen-3-yl" was
  "as-indacen-1-yl". The reader numbers such systems the same way, so a name with locants
  written by the rules now gives the structure it was written for.

## 0.0.134

- Chains of unlike chalcogen atoms (Blue Book P-68.4.2):
  - a chalcogen atom with hydrogen at the end of a chain of other chalcogens is the suffix of
    that chain: "methyldisulfanol", "methyldioxidanethiol", "methyltrisulfaneselenol",
    "methyldisulfaneperoxol", "[(methylsulfanyl)oxy]sulfanol". "CH₃–S–S–S–OH" was
    "hydroxy(methyl)trisulfane" before;
  - "dimethyldithioxane", "methyl(phenyl)dithioxane", "dimethyldiselenoxane" for S–O–S and its
    selenium and tellurium analogues;
  - prefixes that run through unlike atoms: "[(methylperoxy)sulfanyl]methane",
    "[(methoxysulfanyl)selanyl]benzene", "(methoxyselanyl)benzene";
  - an acyl group on a chain of chalcogens is named as a ketone:
    "1-(acetyltetrasulfanyl)propan-1-one", "1-[(methylsulfanyl)peroxy]propan-1-one",
    "phenyl(tetrasulfanyl)methanone" (was "benzoyltetrasulfane").
- R–S–SH and its selenium and tellurium analogues are suffixes (P-63.4.2.1):
  "ethanedithioperoxol", "benzenediselenoperoxol", "benzene-1,4-bis(dithioperoxol)", in place
  of "(disulfanyl)ethane". The reader takes them.
- "CH₃–O–S–CH₃" is "(methoxysulfanyl)methane" (alphanumerical order decides between the two
  equal parents), where it was "[(methylsulfanyl)oxy]methane".

## 0.0.133

- Fusion names with prefixes of the second and third order (Blue Book P-25.3.4): a component
  fused onto an attached component is cited with primed locants,
  "pyrazolo[4′,3′:6,7]oxepino[4,5-b]indole",
  "pyrano[2′′,3′′:6′,7′]thiepino[4′,5′:4,5]furo[3,2-c]pyrazole". Such systems had von Baeyer
  names before.
- A carbocycle fused onto an attached component cites that component's locants alone, and
  two of a kind are cited together: "8H-cyclopenta[3,4]naphtho[1,2-d][1,3]oxazole",
  "dibenzo[4,5:6,7]cycloocta[1,2-c]furan". The reader takes these forms too.
- A benzo heterocycle is not the base component where a further ring is fused onto its benzene
  ring: "naphtho[2′,1′:3,4]phenanthro[1,2-b]thiophene".
- A component that can be attached in more than one way is tried each way, and the name with
  the lowest locants is kept.

## 0.0.132

- Amidines and their relatives (Blue Book P-66.4):
  - amidoximes and their ethers are named as amidines, "N′-hydroxy-N-methylethanimidamide",
    with a drawn configuration cited, "(Z)-N′-hydroxybenzenecarboximidamide";
  - the sulfur amidines, "methanesulfinimidamide", "ethanesulfonodiimidamide",
    "benzenesulfinohydrazonamide", and their prefixes, "(S-aminosulfinimidoyl)",
    "(ethanesulfonodiimidamido)";
  - the hydrazide prefixes, "4-acetohydrazidobenzoic acid", "(hydrazinecarbohydrazido)acetic
    acid", "methyl (ethanimidohydrazido)acetate", and "3-(ethanehydrazonamido)propanoic acid";
  - "hydrazinecarboximidohydrazide", "N-carbamimidoylurea", "N-ethanimidoylethanimidamide";
  - amidines of two kinds on one parent: the senior one takes the suffix,
    "2-hydrazinyl-2-iminoethanehydrazonamide".
- "N-acetylacetamide" and "N,N-diacetylacetamide" in place of a multiplicative name.
- An amide, hydrazide, thioamide or amidine name keeps the locant of a group on its chain:
  "2-chloroacetamide" ("chloroacetic acid" stays as it is).
- A substituted benzene ring cites the locant of a "carbo…" suffix:
  "4-chlorobenzene-1-carbothioamide", "4-cyanobenzene-1-carboximidamide".

## 0.0.131

- C₆H₅–NH– is "anilino": "3-anilinobenzoic acid", "anilino(oxo)acetic acid",
  "3,3-dianilinopropanoic acid", "(4-chloroanilino)acetic acid", "3-(N-methylanilino)phenol".
  "(Phenylamino)" is still read; "(phenylcarbamoyl)" and "phenylcarbamic acid" stay as they are.
- After another prefix, a multiplied hydrocarbon group is written "di(methyl)", "tri(phenyl)":
  "hydroxydi(phenyl)acetic acid", "tert-butyldi(methyl)phosphane", "chlorotri(methyl)phosphanium",
  "benzoyldi(methyl)sulfanium", "(4-methylphenyl)tri(phenyl)phosphanium".

## 0.0.130

- A group with no substituents of its own is multiplied with "di", "tri" and "tetra", in
  parentheses where it carries locants, as the Blue Book writes it: "1,4-di(propan-2-yl)cyclohexane",
  "tri(propan-2-yl)phosphane", "di(naphthalen-2-yl)", "di(1H-imidazol-1-yl)methanethione",
  "di(propan-2-yl) diazenedicarboxylate", "N,N-di(cyclohexanecarbonyl)cyclohexanecarboxamide".
  A substituted group keeps "bis" and "tris": "1,4-bis(2-chloroethyl)cyclohexane",
  "bis[(2S)-butan-2-yl] butanedioate". "Bis(propan-2-yl)" is still read.

## 0.0.129

- An N=N double bond whose configuration the drawing leaves open is named without a descriptor,
  as the Blue Book writes its azo compounds and triazenes: "diphenyldiazene",
  "4-(phenyldiazenyl)phenol", "1,3-diphenyltriaz-1-ene", "diphenyldiazene oxide". A stated one
  keeps its letter, "(E)-diphenyldiazene", and "(Ξ)-diphenyldiazene" is still read. C=N bonds
  are unchanged: "(2Ξ)-N-hydroxybutan-2-imine".
- Corrected: "(E)-diphenyldiazene oxide" and "(Z)-diphenyldiazene oxide" are now drawn with
  the configuration the name states.

## 0.0.128

Nitrogen, phosphorus and arsenic compounds by the Blue Book's P-68.3.

- A hydroxy, alkoxy or sulfanyl group on an amine's nitrogen is a prefix on the amine:
  "N-hydroxymethanamine", "N-methoxymethanamine", "N-ethoxyaniline", "N-sulfanylmethanamine".
  Hydroxylamine stays the parent for groups on the oxygen alone ("O-methylhydroxylamine"). The
  older names ("N,O-dimethylhydroxylamine") are still read.
- Thiosemicarbazides are named on the hydrazine: "hydrazinecarbothioamide",
  "N-phenylhydrazinecarbothioamide", "2-(propan-2-ylidene)hydrazine-1-carbothioamide".
- A sulfur or selenium doubly bonded to phosphorus, arsenic, silicon and their neighbours takes
  the suffix, as oxygen already did: "phenylarsanethione", "triphenyl-λ⁵-phosphanethione",
  "trimethyl-λ⁵-phosphaneselone", "dimethylsilanethione". "Triphenylphosphane sulfide" and
  "triphenylphosphine sulfide" are still read.
- A phosphorus group with carbon groups only stands on the phosphinic form:
  "(dimethylphosphinoyl)", "(diphenylphosphinoyl)", "(dimethylphosphinothioyl)". With a hydroxy
  or alkoxy group it stays "(dimethoxyphosphoryl)". "(Diphenylphosphoryl)" is still read.
- A substituted hydrazinyl group cites its own locant: "(2-phenylhydrazin-1-yl)",
  "3-(2-carbamoylhydrazin-1-yl)propanoic acid".
- "pentamethoxy-λ⁵-phosphane"; "3,4-bis(diazenyl)benzoic acid"; "4-(triaz-2-en-1-yl)benzoic acid".
- Corrected: "(4-stibanylphenyl)arsane" and "stibanylacetic acid" no longer carry a λ¹ mark, and
  "(di-tert-butylphosphanyl)" has its hyphen.

## 0.0.127

Amides by the Blue Book's P-66.1.

- An open-chain imide is the N-acyl derivative of its senior amide: "N-acetylbenzamide",
  "N-formylformamide", "N-acetyl-N-cyclopentylacetamide", "N-(furan-2-carbonyl)furan-2-carboxamide".
  The amide of a ring's acid comes before a chain's, then the larger one.
- An acyl or sulfonyl urea is named on the amide or sulfonamide, which is senior:
  "N-carbamoylbenzamide", "N-carbamoylbenzenesulfonamide", "N-(butylcarbamoyl)-4-methylbenzene-1-
  sulfonamide". The older forms ("benzoylurea") are still read.
- A urea with one compound group is written with its locant: "N-(butan-2-yl)selenourea",
  "N-(propan-2-ylidene)urea"; "methylurea" and "phenylurea" stay as they are.
- Cyanamide: "cyanamide", "diethylcyanamide", "(propan-2-yl)cyanamide".
- Esters of carbamimidic and carbamimidothioic acid: "ethyl N-phenylcarbamimidate", "ethyl
  N,N-dimethylcarbamimidothioate".
- Prefixes: "oxamoyl" ("2-oxamoylpyridine-3-carboxylic acid") and the amido prefix with a group
  on its nitrogen ("2-(N-methylpropanamido)benzene-1-sulfonic acid").

## 0.0.126

The class names of 0.0.124 and 0.0.125 now carry their stereodescriptors.

- Acid halides and pseudohalides, esters of diols, of imidic and thio acids, of acids with
  multiplicative names, and thiocyanates are named by class when the structure has a
  configuration too: "(2S)-2-chloropropanoyl chloride", "(2E)-but-2-enedioyl dichloride",
  "(2R,3S)-butane-2,3-diyl diacetate", "(1S,2S)-cyclohexane-1,2-diyl diacetate", "ethane-1,2-diyl
  bis[(2S)-2-chloropropanoate]", "(2S)-butan-2-yl ethanimidate", "O-[(2S)-butan-2-yl]
  propanethioate", "(2S)-butan-2-yl thiocyanate", "bis[(2S)-butan-2-yl] 3,3′-oxydibenzoate".
  The letters are those of the whole compound, not of the acid or the group taken alone.
- Reading a name draws the configuration of units the name multiplies: "bis[(2S)-butan-2-yl]
  butanedioate" and "calcium bis[(2S)-2-hydroxypropanoate]" were read without it before.
- A name that does not read with its descriptors in place is read without them, and the
  descriptors are drawn afterwards.
- Naming is faster for structures with many stereocentres and several ester groups (acetylated
  sugars): a check added in 0.0.125 worked out the configuration again at every step.
- An imidoyl halide or imidate with a group on its nitrogen still keeps the name by prefixes,
  which cites the bond's E or Z.

## 0.0.125

Salts and esters by the Blue Book's P-65.6.

- A metal salt with several anions of one organic acid says how many: "calcium diacetate",
  "copper diacetate", "germanium tetraacetate", "antimony tris(3-carboxypropanoate)", "calcium
  bis(trifluoroacetate)". The metal then carries no charge number. The form without a count
  ("calcium acetate", "copper(II) acetate") is still read, and is offered as the usual name.
  Inorganic anions, alkoxides and oxalates are named as before, and so are names in the other
  languages.
- The thio suffixes of a chain are set off as the book has them: "hexane(dithioic acid)",
  "hexanebis(dithioic acid)", "butanebis(thioic O-acid)", "sodium propane(dithioate)". The
  older spellings ("hexanedithioic acid") are read as well.
- Esters of a diol or polyol with one acid are named from the group of the alcohol:
  "ethane-1,2-diyl diacetate", "propane-1,2,3-triyl triacetate", "propane-1,3-diyl
  bis(chloroacetate)", "ethane-1,1-diyl dibutanoate", "1,4-phenylene diacetate", "methylene
  diacetate".
- Esters of imidic, imidothioic, thioic and dithioic acids: "methyl ethanimidate", "methyl
  benzenecarboximidothioate", "O-ethyl propanethioate", "methyl propane(dithioate)".
- Esters of an acid with a multiplicative name: "dimethyl 3,3′-oxydibenzoate", "ethyl methyl
  3,3′-oxydibenzoate".
- Esters on silicon, germanium, tin and lead, and on a ring boron or phosphorus: "trimethylsilyl
  acetate", "borinan-1-yl acetate", "phosphinan-1-yl benzoate".
- Thiocyanates, cyanates and selenocyanates of a hydrocarbon group: "propan-2-yl thiocyanate",
  "phenyl cyanate".
- All of these names are read back. Where a structure has a configuration to cite (R/S, E/Z),
  the new ester names are not used yet and the name by prefixes, which carries the
  descriptors, is kept.

## 0.0.124

- Acid halides and pseudohalides are named the way the Blue Book prefers (P-65.5): the acyl
  group and then the class words in alphabetical order. Azides, isocyanates, isothiocyanates
  and isocyanides of acids now get such names ("acetyl isocyanate", "benzoyl azide",
  "methanesulfonyl isocyanate"), and so do halides of two kinds ("butanedioyl bromide
  chloride"), the halides of imidic acids ("cyclohexanecarboximidoyl chloride") and of carbonic
  acid and its relatives ("carbonyl dichloride", "carbonyl bromide chloride", "carbonothioyl
  dichloride", "carbonocyanidoyl chloride", "carbamoyl isocyanate", "carbamoyl cyanide",
  "carbonimidoyl dicyanide").
- The retained acyl names are used in them: "formyl bromide", "oxalyl dichloride", "oxalyl
  dicyanide", "oxamoyl bromide".
- All of these names are read back. The reader also takes the older names of a group and a
  class: "methyl isocyanate", "benzyl cyanide", "ethyl chloride", "phenyl isothiocyanate",
  "tert-butyl isocyanide", "allyl bromide".
- Methyl isocyanate and methyl isothiocyanate are named "isocyanatomethane" and
  "isothiocyanatomethane" (they were "(methylimino)(oxo)methane" and the like).

## 0.0.123

- The drawing of bridged rings of 0.0.122 now applies to every structure of an input that
  holds several (a salt, a mixture, several SMILES joined by dots). In 0.0.122 only the first
  bridged structure got it, and the others could come out distorted.

## 0.0.122

- Bridged ring systems read from SMILES or made from a name are drawn the way the IUPAC
  recommendations on structure diagrams (2008, GR-3.3.4) prefer. A six-membered ring stays a
  regular hexagon and the remaining bridge is drawn inside it: norbornane and camphor as a
  hexagon with the one-carbon bridge inside, bicyclo[2.2.2]octane as a hexagon with the third
  bridge inside. Where there is a choice, the bridge that carries no substituents goes inside.
- A bridge is never drawn in one line with its two bridgeheads, and the two methyl groups of
  a bridge such as camphor's come out of the ring side by side, clear of its atoms.
- Names and configuration are unchanged by this.

## 0.0.121

- The two bridgeheads of a small bridged ring system both get their R or S. In camphor or a
  norbornane the ring fixes one bridgehead once the other is given, so a SMILES that marks only
  one of them now gives the same structure and the same name as one that marks both:
  "(1R,4R)-1,7,7-trimethylbicyclo[2.2.1]heptan-2-one".
- Bridged rings from SMILES are drawn properly: the last bridge goes on an arc between its two
  bridgeheads, the one-atom bridge of a norbornane inside the six-membered ring. Before, one
  bond was stretched across the ring, and a wedge at that bridgehead could not be read.
- R and S are right where two branches look alike at first and differ in the atoms further
  out: the sets of atoms on them are compared highest first. About 270 names of published
  compounds changed to the letters their authors give.
- A wedge drawn between two plain bonds at an atom with a hydrogen that is not drawn is read
  as surely as a wedge drawn apart from them.
- Every one of 7,888 published structures with a stated configuration now comes back the same
  after being written as SMILES and read again.

## 0.0.120

- R, S, E and Z no longer depend on the order in which the atoms of a structure happen to be
  stored. Where two groups differ only far from the centre or the double bond (a methylphenyl
  against a methoxyphenyl group, say), the atoms of each sphere are now compared in the order
  the sequence rules give them. One compound written as SMILES in different ways could get
  different letters before; a few double bonds with two like groups on one end also got a
  descriptor they do not need.
- A SMILES that states E or Z for a double bond is drawn with that configuration even where
  the layout, making room, had pulled a substituent into line with the bond; such a bond used
  to come out as unspecified.
- Of 7,888 published structures with a stated configuration, 7,887 now come back the same
  after being written as SMILES and read again (7,855 of 7,862 before).

## 0.0.119

- The wavy bond of a double bond of unspecified configuration goes on the smaller group where
  either end would do: on the methyl of but-2-enoic acid, not on the bond to its carboxyl group,
  and on the methyl of prop-1-enylbenzene, not on the bond to the ring. Names are unchanged.

## 0.0.118

- SMILES that leaves the program states the configuration of its stereocentres too, with "@"
  and "@@": L-alanine goes out as `C[C@H](N)C(=O)O`-style SMILES and comes back (2S). Before,
  the wedges were lost on the way out.
- Which of the two marks a centre gets is settled by reading: the mark written is the one that
  Formula's own SMILES reader turns back into the letter the drawing has, and a centre that the
  reader could not give its letter back goes out without a mark rather than with a wrong one.
- A centre without a wedge, and the SMILES used inside the program, are written as before.
- Of the 7,862 check-set structures that state a configuration, 7,855 read back from their
  written SMILES with the same letters, centres and double bonds together.

## 0.0.117

- SMILES that leaves the program (Copy As SMILES, the SMILES of the Analysis window, a saved
  .smi file) states the configuration of its double bonds with "/" and "\": a drawn
  (2E)-but-2-ene goes out as "C/C=C/C" and comes back as it was. Before, it went out as "CC=CC"
  and, since 0.0.116, came back with a wavy bond.
- A double bond drawn as unspecified is written without marks, which is what their absence means.
- Where the marks could not say what the drawing shows - an unspecified double bond between two
  stated ones in a conjugated chain, whose shared single bonds would make it look stated - the
  SMILES is written without marks rather than with a false statement.
- Of the 3,358 check-set structures with an E or Z double bond, 3,352 read back from their written
  SMILES with the same letters. The six others are the reader's doing: a crowded layout that puts
  the double bond and its substituents in one line, or a double bond outside a ring that cannot be
  turned over.
- Not done: the "@" marks of stereocentres are still not written.

## 0.0.116

- A double bond that could be E or Z and is not said to be either is of unspecified
  configuration, in the drawing and in the name alike.
- In a drawing it is shown the way the IUPAC recommendations on drawing configuration have it
  (ST-4.4): a wavy bond next to the double bond, or the double bond and its two substituents drawn
  in one line. Both give the same name.
- In a name it is the capital xi of P-91.2.1.2.1: "(2Ξ)-but-2-ene", "(2E,4Ξ)-hexa-2,4-diene",
  "(Ξ)-N-hydroxyethanimine", "(1Ξ)-1-chlorocyclododec-1-ene".
- A SMILES with no "/" or "\" on a double bond that needs them states nothing about it, so the
  bond is drawn with a wavy bond instead of the E or Z the layout happened to give. The wavy bond
  goes on the end with one substituent, on both substituents of an end with two, and not on a
  bond that leads to a stereocentre or to a double bond whose configuration is stated.
- Name to Structure does the same for a name that leaves out a descriptor it needs: "but-2-ene"
  is drawn with a wavy bond, "(2E)-but-2-ene" as E. The xi is read as well.
- Nothing changes where no descriptor is needed: ethene, a double bond with two like groups on
  one end, a cumulated double bond, a double bond in a ring of seven members or fewer.
- Retained names that are one isomer by definition keep it: fumaric acid, maleic acid.
- Name to Structure now draws the descriptors of a salt and of an ester's alcohol word, which
  it used to leave to the layout: "sodium (2E)-but-2-enoate", "(4Z)-hex-4-en-1-yl benzoate".
- A cumulated double bond (an azide, an isocyanate, an allene) is never given E or Z, however it
  happens to be drawn.
- On the check set's rows that carry descriptors, 8,176 read back with the same descriptors
  (7,897 in 0.0.115), 211 in conflict with the drawing (305) and 744 with none (1,023).
- Not done: reading the "either" mark of a double bond from a molfile or a ChemDraw file,
  writing "/" marks into SMILES, the E and Z of a sulfine (C=S=O), and one descriptor that
  stands for two like groups ("bis[(9Z)-octadec-9-en-1-yl]").

## 0.0.115

- The double bond of an imine suffix carries its configuration in the name, cited with the locant
  of its carbon (P-93.5.1.4.2): "(E)-N-hydroxyethanimine", "(2Z)-N-methoxybutan-2-imine",
  "(2E,3Z)-N²,N³-dihydroxypentane-2,3-diimine", "(1Z)-N-hydroxy-2-methylcyclohexan-1-imine".
  Before, an oxime, an oxime ether or an imine named with the suffix lost its E or Z, though the
  same group written as a prefix ("[(E)-hydroxyimino]") kept it.
- Name to Structure reads these back with the configuration drawn, the book's locant-free
  "(Z)-N-hydroxy(4-chlorophenyl)(phenyl)methanimine" among them.
- Amidines, imidic acids and their like are left without a descriptor, as before: their
  nitrogens change places too readily for a name to state one form.
- On the 9,326 check-set rows that carry descriptors, 7,897 now read back with the same
  descriptors (7,834 in 0.0.114) and 305 in conflict with the drawing (368).

## 0.0.114

- Name to Structure draws the descriptors of a name's substituent prefixes as well as its
  parent's: "(2S)-2-[(2R)-2-aminopropanamido]propanoic acid" comes back with S on the parent and
  R in the amide, and its diastereomer the other way round. 0.0.113 drew the parent's alone.
- A prefix is numbered on its own, so no numbering of the parent reaches its atoms. Formula finds
  them by naming: where the name of the unmarked structure is the name given, descriptors apart,
  each descriptor stands in the same place in both, so marking one centre or double bond and
  naming the structure again shows which descriptor of the name that site is.
- The marks are kept only if the marked structure names itself with the same descriptors in the
  same places; otherwise the parent's descriptors stand as in 0.0.113.
- A prefix descriptor without a locant is taken too: "chloro[(Z)-hydroxyimino]methyl".
- Measured on the 9,326 rows of the check set that carry descriptors: 7,834 now read back with
  the same descriptors (5,275 in 0.0.113, 3,323 before it), 1,023 lose them all (2,407; 4,393),
  101 come back with fewer (530; 260) and 368 in conflict with the drawing (1,114; 1,350).
- Names without prefix descriptors read as fast as before; one with them costs a naming for each
  centre still to be placed.

## 0.0.113

- Name to Structure draws the configuration a name states (P-91), where it used to read the
  constitution and drop the letters: "(2S)-2-aminopropanoic acid" now comes back with its centre
  wedged, and "(Z)-but-2-ene" as the cis isomer rather than the zigzag the layout draws.
- A descriptor with a locant is matched through the numbering of that very structure; one without
  a locant — "(S)-", "(Z)-", and the older "cis-" and "trans-" — belongs to the only centre or
  double bond there is. "(RS)" and its like still draw nothing, since they name a mixture.
- A centre is drawn by wedging or hashing one of its bonds, a double bond by laying it out cis or
  trans; the descriptor is computed back from the drawing, and a mark that does not give the
  letter the name asked for is not kept.
- The marked structure is named again, and the marks are kept only where that name states the same
  letters on the same locants, so a name numbered the other way round is read without its
  configuration rather than with the wrong one.
- Measured on the 39,204 named rows of the check set, of which 9,326 carry descriptors: 5,275 now
  read back with the same descriptors (3,323 before), 2,407 lose them (4,393), and 1,114 come back
  in conflict with the drawing (1,350).
- Still left: a descriptor inside a substituent prefix ("(2S)-2-[(2S)-2-aminopropanamido]propanoic
  acid" has one in its amide), which each prefix numbers on its own.

## 0.0.112

- A chain of four or more heterounits is named by skeletal replacement ("a") nomenclature, which
  IUPAC puts before substitutive and multiplicative names (P-15.4.3, P-51.4.1.1):
  "2,5,8,11-tetraoxadodecane", "8-thia-2,4,6-trisiladecane",
  "3,6,9,12-tetraoxatetradecane-1,14-dioic acid", "1-amino-13-oxa-3,6,9-triazahenicosan-11-ol".
  The prefixes stand in the element order of P-15.4.3.1 (oxa, thia, selena, tellura, aza,
  phospha, arsa, stiba, bisma, sila, germa, stanna, plumba, bora), each with its own locants, and
  an atom of a higher bonding number carries its λ mark with the locant
  ("2,5,8-trioxa-11λ⁴-thiadodecane").
- The numbering of such a chain is fixed by its heteroatoms, so no locant of the name is left out,
  the suffix's among them: "2,5,8,11-tetrathiatridecan-13-oic acid", not "…tridecanoic acid".
- The reader takes these names too, λ marks and all, and builds the chain they describe.
- Peptide-like chains that run through four or more nitrogens are now named this way, as IUPAC
  asks: "1-tert-butyl 13-methyl (3R,6S,9S,12S)-3-benzyl-…-2,5,8,11-tetraazatridecane-1,13-dioate".
- A chain of two or three heterounits, or a run of three or more like atoms, is left to
  substitutive nomenclature as before.

## 0.0.111

- The oxygen a chain heteroatom carries is named by the "one" suffix on the hydride that holds it,
  with the λ mark its bonding number asks for, as P-64.4.1 and P-68.4.3.2 have it:
  "phenylphosphanone" and "triphenyl-λ⁵-phosphanone" (not "phenylphosphane oxide"),
  "methyl-λ⁵-phosphanedione", "dimethyl-λ⁵-arsanone", "dimethylsilanone". The oxide of a
  thioketone takes the same suffix, its carbon an ylidene prefix: "propylidene-λ⁴-sulfanone"
  (P-64.4.2).
- Di- and polysulfoxides, polysulfones and their selenium and tellurium analogues are named on the
  chain hydride they are built on (P-68.4.3.2): "1,2-dimethyl-1λ⁴,2λ⁴-disulfane-1,2-dione",
  "1-ethyl-2-methyl-1λ⁶,2λ⁶-disulfane-1,1,2,2-tetrone",
  "1,2-diethyl-1λ⁶,2λ⁴-diselane-1,1,2-trione",
  "1,2-bis(4-oxocyclohexyl)-1λ⁶,2λ⁶-disulfane-1,1,2,2-tetrone", where Formula had no name for them
  at all. The oxygens take the lower locants, and where they are alike the group cited first
  alphabetically does.
- A single sulfur, selenium or tellurium keeps the sulfoxide and sulfone names P-63.6 retains
  ("(methanesulfinyl)methane", "(methaneseleninyl)methane"), and a hydroxy or alkoxy group on the
  centre still makes it an oxoacid or its ester ("diethyl hydrogen phosphate"). The reader takes
  the new names and the older class names alike ("triphenylphosphine oxide").

## 0.0.110

- A ring heteroatom's own doubly bonded oxygen is named by the "one" suffix on the ring, the atom
  marked λ⁴, λ⁵ or λ⁶, as P-64.4 and P-66.1.5.2 have it: "1H-1λ⁴-thiophen-1-one" (not
  "1-oxothiophene"), "1λ⁶-thiolane-1,1-dione", "1λ⁶,2-thiazinane-1,1-dione",
  "3-methyl-1,2λ⁶-oxathiane-2,2-dione", "1,3,2λ⁵-dioxaphosphepan-2-one",
  "1,3,2λ⁵-oxathiaphosphinane-2-thione". A ring sulfoxide, sulfone, sultam, sultim or phosphonate
  ring is covered. The older names, by the class term "oxide" or by an "oxo" prefix, are still read.
- Where a senior group takes the suffix, the oxygen stays an "oxo" prefix and the mark is written
  with it: "3-[(2-oxo-1,3,2λ⁵-dioxaphosphinan-2-yl)oxy]propanoic acid" (P-64.4).
- A ring whose skeletal atom has a nonstandard bonding number carries its mark when the ring is a
  substituent prefix as well: "1λ⁴-thian-3-yl", "(1,1-dioxo-1λ⁶-thiomorpholin-4-yl)".
- Reading: a mark inside a substituent's brackets or in another word of the name belongs to that
  part's own numbering, and only the ring it names can place it.

## 0.0.109

- Rings whose heteroatoms have nonstandard bonding numbers are named and read the way P-22.2.7
  has them: "1H-1λ⁴-thiophene", "3H-1λ⁴-thiophene", "1λ⁶-thiopyran", "1λ⁴,3-dithiole",
  "1λ⁴,3-thiazine", "1H-1λ⁴,3λ⁴-dithiepine", "1λ⁴,5-benzodithiepine".
  - A λ atom can carry a ring double bond that its element's standard bonding number would not
    allow, so the indicated hydrogen of such a ring is counted with the λ atom among the atoms
    the mancude ring pairs up: 1λ⁴-thiophene has one saturated position where thiophene has
    none, and the λ⁶ thiopyran has a double bond at every position and needs none.
  - In a ring the mark always carries the locant of its atom, also where the ring holds the one
    heteroatom and the name writes no locant for it: "1λ⁴-thiane", not "λ⁴-thiane" (P-14.1.3).
    Both forms are read.
- A halogen can be a skeletal atom of a ring, which it is only with a nonstandard bonding
  number: "1λ³-iodinane", "1H-1λ⁵-iodole", "1H-1λ³-chlorole", "1λ³-bromirane", and in a fusion
  name "1H-1λ³-benziodole", "3H-3λ³,2,4-benziodadioxepine", "5H-5λ³-dibenzo[b,d]iodole", which
  was named as a von Baeyer system before. The replacement prefixes of Table 2.4 now hold the
  halogens, which are cited before oxygen.
- A λ sulfur with no double bond of its own is a saturated skeletal atom, so its ring cites
  indicated hydrogen for it: "5H-5λ⁴-thianthrene" (P-64.4).

## 0.0.108

- Ring assemblies are named and read: two alike ring systems joined by one single bond are the
  parent hydride, "bi" before the component's own name, each component numbered its own way with
  the second one primed and the junction taking the lowest locants it can (P-28.2.1) —
  1,1′-biphenyl, 2,2′-bipyridine, 2,2′-binaphthalene, 1,1′-bi(cyclopropane), 1,1′-bipiperidine,
  1,1′-bi(bicyclo[1.1.1]pentane). A suffix after the assembly's locants encloses the name,
  [1,1′-biphenyl]-4,4′-diamine and ([1,1′-biphenyl]-4-yl)methanol, while prefixes leave it as it
  is, 4-methoxy-1,1′-biphenyl. Paraquat is now 1,1′-dimethyl-4,4′-bipyridine-1,1′-diium.
- Such a diamine's N-prefixes carry the locant of the nitrogen's own ring position, written and
  read: N⁴-methyl[1,1′-biphenyl]-4,4′-diamine, N⁴,N⁴′-dimethyl[1,1′-binaphthalene]-2,2′-diamine.
- Stereodescriptors are cited as the book cites them. Where the numbering is otherwise free, Z
  comes before E and R before S at the lower locants (P-31.1.4.3.4): (2R,4S)-2,4-difluoropentane,
  (2Z,5E)-hepta-2,5-dienedioic acid, (2Z,4S,8R,9E)-undeca-2,9-diene-4,8-diol. A single
  descriptor on a parent with one centre or one double bond is written without its locant
  (P-91.2): (Z)-cyclooctene, (S)-cyclobutyl(cyclopropyl)methanol, (Z)-diphenyldiazene. An
  eight-membered ring with several double bonds takes no descriptor at all, its geometry being
  fixed by the ring: cycloocta-1,3,5,7-tetraene.
- Isotopic descriptors are in parentheses, as a drawn structure calls for: a drawing shows an
  isotopically substituted compound, whose descriptor is parenthesised (P-82.2.1, P-16.5.1.7),
  where the square brackets Formula wrote belong to labelled compounds, which stand for a mixture
  with the unmodified compound that no drawing says (P-83, P-16.5.2.5). So (¹⁴C)methane,
  (2-¹³C)butane, 1,1,1-trichloro(2-¹³C)ethane, (⁶⁴Cu)copper(II) chloride. The descriptor keeps
  its parentheses at any level and counts as that level for the marks around it
  (P-16.5.4.1.4): 4-(⁸¹Br)bromo-3-[2-(⁸¹Br)bromopropyl]hexanoic acid. A prefix is no more
  compound for carrying one, so (²H₃)methoxy and (⁸¹Br)bromo need no enclosure of their own, and
  a labelled prefix still sorts under the unmodified one's letter, before it (P-82.2.2.1).
- A hydrogen label carries a count only where more than one hydrogen can sit at that position or
  where several atoms carry the nuclide (P-82.2.1): (2-²H₁)butane and (3,4,5,6-³H₄)phenol, but
  (3-³H)phenol, where the ring carbon holds a single hydrogen.
- The reader takes the older square-bracket descriptors as well, and names nested one level
  lower around them: [2-¹³C]butane, 4-[¹⁸F]fluorobenzoic acid, [⁶⁴Cu]copper(II) chloride.

## 0.0.107

- Russian: the anion of an alcohol is read with the "-олат" ending as well as the "-олят" one
  Formula writes ("пропан-2-олат натрия"), both being correct.

## 0.0.106

- Two anionic centres in one structure are named, where only one was before: the "diide" suffix
  is written and read with a charge on each place — propane-1,3-diide, ethane-1,2-diide,
  (2E)-but-2-ene-1,4-diide, cyclohexa-3,5-diene-1,2-diide — and with none at all where the parent
  has just as many places with one hydrogen each, as the book's own ethynediide has it
  (P-72.2.2.1, P-73.1).
- Such centres are senior to the unsaturation for the low locants (P-31.1.4.2.4), so the parent
  is now numbered from them: cyclohexa-3,5-diene-1,2-diyl, where Formula wrote
  "cyclohexa-1,3-diene-5,6-diyl", and (3Z,5Z,7Z)-cycloocta-3,5,7-triene-1,2-diide. This holds for
  the free valences and the ylium centres as much as the anions.
- A drawing with two delocalized centres — the conjugation dashed, two charges on it — is named
  through its localized form, with the locants kept: P-76 drops them for one centre only. The
  dashed cyclooctatetraene dianion had no name at all before.
- A dashed drawing whose central atom bonds more than four times is named too, it taking as many
  double bonds as carry it to the highest bonding number its dashed bonds reach: a sulfonate
  drawn with three dashed S–O bonds and its charge spread over them is methanesulfonate, and so
  with a sulfinate and a phosphonate.
- A name that carries a stereo descriptor of its own reads where its locants are the name's and
  not the plain hydride's ("(3Z,5Z,7Z)-cycloocta-3,5,7-triene-1,2-diide").
- Russian: the alkoxides the Blue Book keeps have Russian names again — метоксид, этоксид,
  пропоксид, бутоксид, трет-бутоксид, феноксид — the English preferred names of 0.0.105 having
  left them without one.

## 0.0.105

- Salts, as P-77 names them. An acid salt of a polybasic organic acid is named substitutively,
  the acid group that keeps its hydrogen being cited as a prefix: potassium 3-carboxypropanoate
  and potassium 6-carboxyhexanoate, where Formula wrote "potassium hydrogen butanedioate" and
  "potassium hydrogen heptanedioate" (P-77.3.2, P-65.6.2.3.1). So are the monosalts of the
  polyols — potassium 2-hydroxyethan-1-olate for the monopotassium salt of ethane-1,2-diol
  (P-77.2.2). The acid salts of the organic derivatives of the inorganic oxoacids keep the word
  "hydrogen", that being their own preferred form: sodium hydrogen carbonate stays as it was
  (P-65.6.2.3.2).
- The retained names of the simple alkoxides are written as well as read, being the preferred
  ones: sodium methoxide, sodium ethoxide, sodium propoxide, sodium butoxide, potassium
  tert-butoxide and sodium phenoxide, where Formula wrote "sodium methanolate" and the like.
  Isopropoxide is not among them, propan-2-olate being preferred there (P-72.2.2.2.2).
- A substituted benzene cites the locant of a thiol, selenol or tellurol suffix, the "1" being
  left out of a monosubstituted ring only: 4-methylbenzene-1-thiol and sodium
  4-methylbenzene-1-thiolate, where Formula wrote "4-methylbenzenethiol" (P-14.3.4.2, P-77.2.1).
- The traditional ways of naming a salt are read, though they are not written (P-77.1.3): the
  unaltered name of a base before the anion's ("aniline sulfate", "bis(methanamine) sulfate"),
  the word "salt" after the acid's own name ("butanedioic acid monopotassium salt", "acetic acid
  sodium salt"), and "mono" written for one ("ethane-1,2-diamine monohydrochloride").

## 0.0.104

- Whether a radical or ionic centre is delocalized is read from the drawing. Drawn with the
  conjugation dashed, so that the centre belongs to no one place of the ring or chain, it takes
  its suffix with no locants at all, no indicated hydrogen and no double-bond descriptor
  (P-76): cyclopentadienyl, cyclopentadienide, cyclopentadienylium, cycloheptatrienylium,
  cycloheptatrienide, pentadienyl, pentadienide and, over two rings, benzo[7]annulenylium.
  Drawn out instead, with the double bonds and the centre each in a place of their own, the
  same compound is a localized structure and keeps the locants the sections on the radicals and
  the ions give it: cyclopenta-2,4-dien-1-ide, cyclohepta-2,4,6-trien-1-ylium,
  1H-benzo[7]annulen-1-ylium. The two drawings are two things to say, and Formula now says
  each of them.
- A name written without locants is drawn the way it means: its conjugation dashed, the centre
  on no one place. Such names are read whatever their parent, the fused ones among them.
- Any conjugation drawn dashed is read that way, not rings alone: a carboxylate, a carbonate or
  a nitro group drawn with the charge spread over its oxygens is named — acetate, benzoate,
  carbonate, nitromethane — and its formula counts the hydrogen of the localized form, where
  dashed bonds taken for the single bonds they are drawn as would put one hydrogen too many on
  every place. A dashed benzene ring is benzene.
- A drawing that no localized form fits is left unnamed instead of being given the name of the
  saturated compound its dashed bonds would otherwise be read as.
- Two latent faults of the namer, found by the tests of this release: a name with an "N′′"
  locant (the imidohydrazides, "N′′-ethylbenzenecarboximidohydrazide") made the numbering
  overflow its locant key, and three tests left a texture delta of the drawing library
  unhandled.

## 0.0.103

- A radical or ionic centre in an otherwise conjugated structure named with no locants at all,
  as P-76 has it, whether the structure was drawn delocalized or drawn out: cyclopentadienyl,
  cyclopentadienide, cyclopentadienylium, cycloheptatrienylium, cycloheptatrienide, pentadienyl
  and pentadienide, where the names were cyclopenta-2,4-dien-1-yl, (2E)-penta-2,4-dien-1-yl and
  so on. 0.0.104 makes the drawing decide, which is what the rule rests on.
- Such names are read whatever their parent: benzo[7]annulenylium, indenide and the rest are
  taken back to the ion the book draws, the fused ones among them.

## 0.0.102

- Zwitterions, named and read with both centres in the name (P-74). Where one parent carries
  them, the anionic suffix follows the cationic one and takes the lower locants:
  1,2,2,2-tetramethylhydrazin-2-ium-1-ide, 1,2,2-trimethylhydrazin-2-ium-1-ide and, in a ring,
  1-methylpyridin-1-ium-2-ide.
- The ylides, where the two centres lie on different parents: the anion is the parent and the
  onium centre a prefix of its own — 2-(trimethylphosphaniumyl)propan-2-ide,
  3-(dimethylsulfaniumyl)pentan-3-ide, 3-(dimethyloxidaniumyl)pentan-3-ide and the betaine
  (dimethylsulfaniumyl)acetate (P-74.1.3, P-74.2.1.1). The prefixes of every onium element are
  read as well, the older "phosphoniumyl" and "sulfoniumyl" spellings among them.
- An anionic group on a chain that carries a cation is named beside it, as it already was on a
  ring, and the book's own spelling of such a name is read
  (1,1,1-trimethylhydrazin-1-ium-2-sulfonate).
- Radical ions (P-75). The ionic centre is named first and the radical centre after it, with the
  final "e" of the ion's name elided: methyliumyl, trimethylboranuidyl, methanaminidyl,
  acetylazanidyl, propyloxidaniumyl, acetyl(methyl)oxidaniumyl, and with both locants written
  where the places differ, ethan-2-id-1-yl and ethan-1-id-2-yl.
- A cation that cannot share the radical's own parent is written as a prefix on it, the radical
  centre being senior (P-75.4): (1-methylpyridin-1-ium-2-yl)methyl and
  1,5-bis(3-ethyl-1,3-benzothiazol-3-ium-2-yl)penta-1,4-dien-3-yl.

## 0.0.101

- The anions a hydride ion makes, named and read with the "uide" suffix of P-72.3, where before
  only the boranuide ions had one: tetramethylphosphanuide, difluoro(phenyl)sulfanuide,
  diphenyliodanuide, methylsilanuide and methylarsanuide. The suffix says that the atom holds one
  bond more than its element's standard number, so the drawing keeps the charge it was given.
- The same suffix now goes on a ring's own name with no ring cation beside it:
  1,1-dimethylborinan-1-uide, 1-phosphabicyclo[2.2.2]octan-1-uide.
- A ring boron anion in a von Baeyer or spiro name takes that suffix as well, the preferred form
  of P-72.4: 1-borabicyclo[3.2.0]heptan-1-uide and 2,2-dimethyl-2-boraspiro[4.5]decan-2-uide,
  where the names were 1-boranuidabicyclo[3.2.0]heptane and
  2,2-dimethyl-2-boranuidaspiro[4.5]decane. The "boranuida" prefix, which the book no longer
  recognises, is still read, and so are the λ names of the book's second method
  (tetramethyl-λ⁵-phosphanide, difluoro(phenyl)-λ⁴-sulfanide, diphenyl-λ³-iodanide).
- A drawing that states two hydrogens more than an anion would carry is read as such an ion:
  "[PH4-]" is the phosphanuide ion, where the count was dropped before.

## 0.0.100

- The onium ions of the heteroatom chains, named and read on the chain's own parent hydride
  (P-73.1.1.2): 1,2,3-trimethyltrisulfan-2-ium, 1,1,1,2,2-pentamethylhydrazin-1-ium,
  1,1,2,2-tetramethyldiazene-1,2-diium, 2,2-dichloro-1,1,1-trimethyldiphosphan-1-ium and
  2-benzoyldioxidan-1-ium. The hydron adds a bond to the atom that takes it, so the chain holds
  more groups than it would neutral, and the locants of those groups are written out, the two
  atoms of a dioxidane no longer being alike. The book's shorter spellings, which leave out the
  locants its own examples do not need ("pentamethylhydrazinium",
  "tetramethyldiazene-1,2-diium"), are read as well.
- The chains of phosphorus, arsenic and antimony are now parents in their own right, both ways:
  1,1,2,2-tetramethyldiphosphane, which was named [(dimethylphosphanyl)(methyl)phosphanyl]methane
  before, and diphosphane and triphosphane, which the reader did not take at all.
- A hydron on a hydrazine is named on that parent: 1-methyl-2-phenylhydrazin-1-ium chloride,
  where the name was methyl(phenylamino)azanium chloride.

## 0.0.99

- A diyl, diide or other such name whose parent must carry the free valences now comes out with
  the right parent: 1-phenyldodecane-1,12-diyl, where the hydride on its own would be named
  dodecylbenzene (P-41, P-71.7). The halides of the sulfinic acids and of the selenium and
  tellurium acids are named too (benzenesulfinyl chloride, benzene-1,4-disulfinyl dichloride),
  which the radicals benzenesulfinyl and benzene-1,4-disulfinyl are named through.
- The ions of a single atom are named and read after their parent hydride (P-72.2.2.2, P-73.1.1):
  phosphanide, sulfanide, azanide, oxidanide, azanediide, azanium, phosphanium, oxidanium,
  sulfanium, oxidanylium. HO⁺ was "hydroxylium", which is no name of the book's, and PH₂⁻, PH₄⁺,
  NH₄⁺ and H₃O⁺ had none at all. "Oxidanium" was read as HO⁺ in place of H₃O⁺.
- An ion on the group a suffix stands for is named on that suffix (P-72.2.2.2.2, P-72.2.2.2.3,
  P-73.2.3): methanaminide, benzenaminide, ethanaminediide, ethaniminide, benzenethiolate,
  benzeneselenolate, phenolate, propan-2-olate, and the cations methanaminylium, acetamidylium,
  1H-pyrrole-2-carboxamidylium. Several such groups multiply the suffix as the book does:
  ethane-1,2-bis(aminide), benzene-1,2-bis(thiolate).
- Ionic centres in different parts of a structure are named on the central group, as the radical
  assemblies are (P-72.5.1, P-73.5.1): (ethane-1,2-diyl)bis(oxylium),
  (pyridine-2,6-diyl)bis(sulfanylium), (1,4-phenylene)bis(phosphanide),
  (1,4-phenylene)bis(phosphanium).
- The divalent benzene group is written "1,4-phenylene" in a multiplied name, the preferred
  prefix, and not "benzene-1,4-diyl" (P-15.3.1.2.1.1); both spellings are read.

## 0.0.98

- Radicals of characteristic groups are named and read (P-71.3). A radical at the oxygen of a
  hydroxy group, an acid or a peroxide takes "oxyl" or "peroxyl" from that group's own prefix:
  methoxyl, butoxyl, phenoxyl, butanoyloxyl, (chloroacetyl)oxyl, hexanoylperoxyl, and the
  contraction aminoxyl, bis(chloromethyl)aminoxyl. Chalcogen analogues take the preselected
  parent radicals, methylselanyl and tert-butyldisulfanyl among them, and HOO• is dioxidanyl.
- A radical at the nitrogen of an amine, imine or amide is named by adding "yl" or "ylidene" to
  that suffix (P-71.3.2): methanaminyl, benzenaminyl, formamidyl, pyridine-2-carboxamidyl,
  propan-1-iminyl, benzenaminylidene, acetamidylidene.
- Several radical centres are multiplied as the book does: on acyl groups by the acyl group's own
  name (benzene-1,4-dicarbonyl), on amide and imine groups by the suffix (butanebis(amidyl),
  benzene-1,2-bis(carboxamidyl), methanebis(iminyl)), and otherwise on the central group
  ((ethane-1,2-diyl)bis(aminyl), (cyclopropane-1,2-diyl)dimethyl,
  (cyclobutane-1,3-diyl)bis(peroxyl), (naphthalene-2,6-diyl)bis(disulfanyl)).
- A radical is no longer named from its formula as though it were an inorganic compound, which
  made •N=C=N• "carbon dinitride" in place of methanebis(iminyl).
- A group name whose first enclosing mark closes again in the middle is no longer cut short when
  it stands on its own, so "(chloroacetyl)oxy" keeps its marks.

## 0.0.97

- Fused ring systems are numbered from a drawing of the system, as the rules ask. The orientation
  rules (P-25.3.2.3.3) are about a picture: the rings go on the hexagonal lattice, every turn of
  the lattice is tried, and the one with the most rings in a horizontal row, then the most above
  and to the right of it, then the fewest at the lower left, is the one numbered — clockwise from
  the atom most counter-clockwise in the uppermost ring. Benzanthrone is now
  7H-benzo[de]anthracen-7-one and its amine 7-oxo-7H-benzo[de]anthracen-3-yl, as the literature
  writes them, and so are benzo[a]acridine (7,12-dihydro), benzo[c]acridine (7-substituted),
  picene and twenty-odd others in the test set.
- Pyrene's two inner carbons are 3a¹ and 5a¹, the locants the rules give them, in place of the
  10b and 10c of the older practice; a name written the old way is still read.

## 0.0.96

- Naming is faster again, and the worst case by a long way. While weighing one name against
  another the namer kept asking the same questions: for one structure of the test set it asked
  the reader about the same 28 pieces of name 295,000 times, and it worked out the name of the
  same substituent over and over. Both answers are now remembered while a structure is being
  named. That structure went from 189 seconds to 1.8, the test suite from 17 seconds to 9, and
  the whole corpus check is more than three times faster than it was this morning.

## 0.0.95

- Naming is much faster, and no structure can hold the program up any more. Matching a drawn ring
  system to a template used to try every atom for every position of the template; it now follows
  the bonds, works on figures read from the drawing once instead of asking it again for every
  atom tried, and gives up after a bounded number of steps. One structure of the test set went
  from 20.8 seconds to 1 millisecond, and the fusion-name search is bounded in the same way — by
  steps taken, not by time, so the same drawing is always named the same way on any machine.
- A system of six-membered carbocycles with no retained name of its own now takes a fusion name,
  where it used to fall through to a von Baeyer name: "2,3-dihydro-1H-phenalene",
  "7H-benzo[de]anthracen-7-one", "1,4-methanobenzo[l]phenanthrene". That search was what cost the
  minute and a half, so it waited for the work above.
- Phenalene, which the book retains and Formula did not know, is named and read.

## 0.0.94

- The carbocycles the Blue Book builds by rule rather than by a picture are now known, all of
  them: the acenes (tetracene, pentacene, hexacene, heptacene — rings in a straight row), the
  aphenes (tetraphene, pentaphene, hexaphene, heptaphene — two rows meeting at one ring), the
  helicenes (hexahelicene, heptahelicene, octahelicene), heptalene and tetraphenylene. Formula
  builds their skeletons from the rule itself, so they are right by construction rather than
  copied in one at a time.
- "Naphthacene" is read as well as written off: the book has replaced it with "tetracene", which
  is what Formula now writes.

## 0.0.93

- An all-carbon ring system can now be named on a pair of its rings as well:
  "1H-cyclopenta[b]naphthalene" and its family had been falling through to von Baeyer names, and
  the book's own "cyclopenta[a]indene" and "4,7-methanocyclopenta[a]indene" could not be read.

## 0.0.92

- An all-carbon ring system with a ring of seven atoms or more is now named on that ring as an
  annulene, as the Blue Book has it: "5H-dibenzo[a,d][7]annulene",
  "10,11-dihydro-9H-dibenzo[a,c][7]annulene", "dicyclohepta[a,e][8]annulene". The retained names
  still win where the book keeps one, so phenanthrene and fluorene are untouched.
- A ring system with a triple bond in a ring keeps its von Baeyer name: no fusion name can
  express one, and hydro prefixes cannot put it back.

## 0.0.91

- A ring of eight, nine or ten atoms can now be a component of a fusion name, not only a ring of
  its own: "dibenzo[b,g][1,6]diazecine", "dibenzo[c,g]azonine", "dibenzo[d,g][1,3]diazocine".
- A fusion descriptor may hold any letter: names with "[c,g]" or "[d,g]" were not even looked at
  before, so Formula wrote them without being able to read them back.
- A bridge prefix no longer eats into the parent's name: the "azo" of
  "2,6-ethanoazocino[4,5-b]indol-4-one" belongs to the azocine ring, not to an azo bridge.

## 0.0.90

- A mancude ring of seven atoms or more is now an annulene in a fusion name, as the Blue Book has
  it: "5H-benzo[7]annulene" for what was a bicyclic von Baeyer name, "benzo[8]annulene",
  "1H-cyclopenta[8]annulene". A single attached component needs no fusion descriptor there, since
  every bond of an annulene is like every other, and Formula reads such names as well as writes
  them — "6,9-epoxy-1,4-methanobenzo[8]annulene" among them.
- Benzo names of the bigger heterorings are read: an eight-membered ring ends in "ocine" or
  "ocin", a nine in "onine", a ten in "ecine", so "2,5-benzodioxocine" and "2-benzazonine" are no
  longer mistaken for six-membered rings.

## 0.0.89

- The double bonds of a mancude ring system are now placed the way the book draws them: as many
  of its rings as benzenes as can be managed, and then the most delocalised arrangement, which
  puts a double bond on the fusion bond of a naphthalene or an oxanthrene. The names
  "1,4-epoxy-5,8-methanonaphthalene", "1,4:6,9-dimethanooxanthrene",
  "1,4-ethano-5,8-methanoanthracene" and "1,4-(epoxymethano)-5,8-methanonaphthalene" now read as
  the structures they stand for.
- Two Kekulé forms of one ring system are held to be one compound in more places: the rings of a
  bridged system are seen even where they are not among its smallest, and an atom that could
  carry no double bond at all — a bridgehead nitrogen, a ring oxygen — no longer stops a ring
  from counting as conjugated.

## 0.0.88

- Bridged fused systems are now named with hydro prefixes as well:
  "1,2,3,4,4a,9,9a,10-octahydro-9,10-ethanoanthracene", "1,4-dihydro-1,4-ethanoanthracene",
  "1,2,3,7,8,8a-hexahydro-4H-3a,7-methanoazulene-4,9-dione" — the Blue Book's own names.
- Where a bicyclo[2.2.2] part let the bridge and a path of the ring change places, Formula could
  lay the ring system over the drawing the wrong way round and write the saturation in the wrong
  positions; the bridge is now held to the saturation the name gives it, which makes
  "2H,7H-4a,7-ethano[1]benzopyran" come out as the book has it.

## 0.0.87

- A bridged fused system whose parent is drawn with some positions saturated is now named with
  indicated hydrogen: "1H-3a,7-ethanoazulene", "1H-3a,6-epoxyazulene",
  "2H-6,8a-methanofuro[2,3-b]oxepine" — the Blue Book's own names for them.
- A ring atom with four skeletal bonds is no longer counted as a position that wants hydrogen,
  so the hydrogen of a bridged system is placed where the drawing actually has it.
- Hydro and indicated-hydrogen locants may carry the superscript of an interior atom
  ("2a,2a¹,3,4,5,5a,6,7a-octahydro-2H-furo[2,3,4-cd][2]benzofuran"), so names Formula writes for
  peri-fused systems read back.

## 0.0.86

- Peri-fused ring systems (P-25.3.1.3): a fusion name whose descriptor spans several bonds of the
  base at once, its letters written together — "naphtho[2,1,8-def]quinoline",
  "quinolizino[4,5,6-bc]quinazoline", "1H,5H-pyrido[3,2,1-ij]quinoline-6,8-dione",
  "cyclopropa[de]anthracene". Formula reads these and writes them for systems it used to give a
  von Baeyer name.
- Bridged fused ring systems (P-25.4): a fused ring system with a bridge across it, cited by the
  locants it spans — "1,4-epoxynaphthalene", "9,10-ethanoanthracene", "9H-9,10-ethanoacridine",
  "1,4:6,9-dimethanooxanthrene", "1,5-methanoindole". The reader takes the bridge prefixes of
  P-25.4.2, simple and composite, with the "epi" forms and the older ones ("epoxy", "epimino",
  "epithio") beside the preselected names ("azano", "sulfano"); the namer picks the fused system
  to be bridged by the book's own criteria (P-25.4.3.4.2): as many rings and skeletal atoms as
  can be, and as many of the parent's double bonds, so that "1,4-ethanonaphthalene" is preferred
  to "2,3-dihydro-1,4-ethenonaphthalene". Formula writes such a name only where the fused system
  it bridges is drawn in its own mancude form; a partly saturated one keeps the von Baeyer name
  it had, because the hydro prefixes of a bridged system are not placed right yet. The reader
  takes both.
- The polycyclic carbocycles whose names the book retains (P-25.1.1) are named and read:
  perylene, coronene, ovalene, pyranthrene, rubicene, picene, pleiadene, fluoranthene,
  triphenylene, biphenylene, pentacene, hexahelicene, trinaphthylene, octalene, s- and
  as-indacene, acenaphthylene, aceanthrylene and acephenanthrylene.
- Interior atoms of a fused ring system are numbered as the 2013 recommendations have it: an
  interior carbon takes the locant of the nearest atom on the periphery with a superscript for
  the distance (P-25.3.3.3.1, pyrene's 3a¹ rather than the 10b of CAS), and an interior
  heteroatom carries on the number sequence (P-25.3.3.2.1).

## 0.0.85

- Fusion nomenclature for ring systems of four rings and more (P-25.3), where Formula used to
  fall back on von Baeyer names. A new module works out the rings, the periphery and the
  numbering of any catafused system — the rings sharing one bond each, every atom on the
  periphery — and both the namer and the reader are built on it.
- Names such as "naphtho[2,1-f]quinoline", "benzo[a]acridine" and
  "isoindolo[2,1-b]isoquinolin-5(7H)-one" are written for the structures that carry them: the
  most senior named component is the base, the rest are cited as attached components on its
  lettered bonds. A name is only used when the reader gives back the same system, so anything
  this module cannot name the book's way keeps the name it had.
- The reader takes fusion names of systems Formula holds no table for, building the system from
  the name's own descriptors: "naphtho[2,1-a]azulene", "quinolino[4,3-b]acridine", and the
  names where each component sits on the one named to its right, such as
  "10H-furo[3′,2′:5,6]pyrido[3,4-a]carbazole".
- The numbering of a fused system follows the rules rather than a table: the walk starts in a
  ring with one fusion bond, heteroatoms take the lowest locants, and fusion atoms carry the
  locant before them with "a", "b". It reproduces the locants of every fused system Formula
  knows but the seven whose numbering the book retains (purine, anthracene, acridine, xanthene,
  thioxanthene, carbazole, cyclopenta[a]phenanthrene).

## 0.0.84

- The hydrazonic acids, R–C(=N–NH₂)–OH, have their own names (P-65.1.3.2.2):
  "ethanehydrazonic acid", "methanehydrazonic acid", "benzenecarbohydrazonic acid",
  "cyclohexanecarbohydrazonic acid". Formula used to name them as alcohols with a
  hydrazinylidene prefix.
- An imidic acid whose nitrogen carries a hydroxy, sulfanyl or amino group is named as one, with
  the group cited at the N: "N-hydroxyethanimidic acid", "N-hydroxybenzenecarboximidic acid",
  "N-sulfanylcyclopentanecarboximidic acid". A carbon group there keeps the older name, which
  the reader can take back.
- The reader takes all of these, the N-group's word running straight into the parent's.

## 0.0.83

- A ring oxygen, sulfur, selenium or tellurium that carries the hydrogen a drawing leaves on it
  is a cation of its ring (P-73.1.1.2), named at its locant: "1,4-dioxan-1-ium",
  "1,4-dioxane-1,4-diium", "thiolan-1-ium". Formula counted only the bonds drawn, so these ions
  had no name at all; a ring nitrogen already worked this way.
- The reader puts that hydrogen back. "1,4-dioxane-1,4-diium" used to read as a ring with two
  bare charged oxygens, which is a different species; a centre that carries a group or a ring
  double bond ("1-methylthiolan-1-ium", "pyrylium") is unchanged.

## 0.0.82

- A cation at a spiro atom is named as the book names it (P-73.4): the atom carries no bond
  outside the ring system, so the parent hydride is the λ⁵ one and the name ends in "-ylium",
  "1,3-dihydro-2λ⁵-spiro[isoindole-2,1′-pyrrolidin]-2-ylium". A ring cation with a bond outside
  the ring still comes of adding a group, and keeps "-ium"
  ("1-methyl-1-azabicyclo[2.2.1]heptan-1-ium").
- An onium centre that carries a double bond to carbon is named on any element, not only
  nitrogen (P-73.1.2.1): "ethylideneoxidanium", "ethyl(propan-2-ylidene)oxidanium",
  "(1-hydroxyethylidene)oxidanium", "ethylidenesulfanium", "benzylideneoxidanium".
- A protonated nitrile takes the nitrile's own name with "-ium" after it: "benzonitrilium",
  "acetonitrilium", "cyclohexanecarbonitrilium".
- A group name on a carbon double-bonded to the onium centre is built as the book builds it:
  "propan-2-ylidene", not "1-methylethylidene".
- An ion whose second charge no onium name could show — the doubly protonated acid
  "(1-oxidaniumylethylidene)oxidanium" — is left unnamed instead of named as if it carried one.
- The reader takes all of these.

## 0.0.81

- Cations a bond short of their parent are named "-ylium" wherever the group has a name
  (P-73.2.2), not only on carbon: "methoxylium", "tert-butylperoxylium",
  "(ethylsulfanyl)oxylium", "(ethanethioyl)oxylium", "(2-chloroacetyl)oxylium". A cation two
  bonds short takes "bis(ylium)" on the parent hydride's own name: "ethane-1,2-bis(ylium)",
  "propane-2,2-bis(ylium)", and those sites take the low locants.
- A ring cation that comes of losing a hydride ion — its atom carries no bond outside the ring
  and more bonds than its element takes — is named "-ylium" with its λ mark (P-73.3):
  "1λ⁴-benzopyran-1-ylium", "5λ⁵-quinolizin-5-ylium", "3H-1λ⁴-thiophen-1-ylium",
  "1H-4λ⁵-indolizin-4-ylium", "5λ⁴-phenothiazin-5-ylium". A ring cation that comes of adding a
  proton or a further group keeps "-ium" ("1-methylpyridin-1-ium",
  "1,3-dihydrospiro[isoindole-2,1′-pyrrolidin]-2-ium"), and so does a ring that holds an anion
  as well ("…-6-ium-7-ide").
- The retained names of those cations are the preferred ones (Table 7.5): "pyrylium",
  "thiopyrylium", "selenopyrylium", "4-methyl-2,6-diphenylpyrylium".
- A drawing can say that a charged atom carries no hydrogens, which SMILES brackets state:
  "C[O+]" is the methoxylium ion. Formula used to read it as a diradical and name nothing.
- The reader takes all of these.

## 0.0.80

- Onium ions are named from their parent hydride throughout, which is what the IUPAC preferred
  names use (P-73.1.1): "tetramethylphosphanium" and "chlorotri(methyl)phosphanium" rather than
  "…phosphonium", "(carboxymethyl)trimethylarsanium", and the same for antimony, bismuth,
  selenium, tellurium and the halogens. The older "-onium" names are still read.
- An onium ion that keeps hydrogens of its own is named too, where Formula used to give no name
  at all: "dimethylsulfanium" (Me₂SH⁺), "methyloxidanium", "acetyloxidanium",
  "trimethylselanium", "dimethylfluoranium", "acetyl(methyl)chloranium".
- A quaternary ammonium ion is named from its amine, as the preferred names do (P-73.1.2.2):
  "N,N,N-trimethylmethanaminium" for what used to be "tetramethylammonium",
  "N,N,N-trimethylanilinium", "N,N,N-trimethylhexadecan-1-aminium". Where an anion is there to
  give the name, nothing changes: a salt or an ester still cites the cation as a prefix
  ("3-(trimethylazaniumyl)propyl sulfate").

## 0.0.79

- A ring or chain skeleton whose own atom is hypervalent now carries that atom's λ mark
  (P-14.1.3): "λ⁴-thiane", "6λ⁵-phosphaspiro[4.5]decane", "3λ⁴-thiabicyclo[3.2.1]octane",
  "1-oxa-4λ⁶,12λ⁴-dithiacyclotetradecane", "5-(4-methoxyphenyl)-5λ⁴-thianthrene". The mark goes
  after the locant of the atom it belongs to, and before the name where there is only one place
  it could mean.
- Between two numberings of such a skeleton, the λ atoms take the low locants, and the higher
  bonding number comes first: "2λ⁶,4λ⁴-dithiaspiro[5.5]undecane", not "2λ⁴,4λ⁶-".
- Bonds the name already states are not marked twice: an oxide is still "1,1-dioxothiolane", and
  a ring name that carries its own mark ("1λ³,2-benziodoxol-3(1H)-one") keeps it as it is.
- The reader takes these names, with or without the locant, and puts back the hydrogens the
  marks stand for.

## 0.0.78

- A drawing can now say how many hydrogens an atom carries where they take it past its usual
  bonding number, and the structure keeps that count: "[SH5]" read from SMILES is a sulfur with
  five hydrogens, not the sulfanyl group Formula used to make of it. The ordinary counts still
  follow the bonds, as they always have.
- Such an atom is named with its λ mark (P-14.1.3): "methyl-λ⁶-sulfane",
  "triphenyl-λ⁵-phosphane", "4-(λ⁵-phosphanyl)benzoic acid", "3-(λ⁶-sulfanyl)propanoic acid".
  Formula used to write "methanethiol" and "triphenylphosphane" for these — the names of other
  compounds.
- The reader takes the marks, on a parent hydride and on a group, and fills in the hydrogens they
  stand for. It also gives a secondary or primary phosphane sulfide or selenide its hydrogens,
  as it already did for the oxides.

## 0.0.77

- A diacid whose two acid groups carry different alcohol groups is now named with both groups as
  words, even when another ester elsewhere in the molecule has to be a prefix:
  "2-(acetyloxy)ethyl methyl butanedioate",
  "2-(acetyloxy)ethyl 2-(propanoyloxy)ethyl butanedioate" (P-65.6.3.3.4.2). Formula used to give
  up as soon as the molecule held an ester that did not belong to the acid, and turned the name
  inside out: "methyl 4-[2-(acetyloxy)ethoxy]-4-oxobutanoate".
- Such a name is kept only when it reads back as the same compound, so a group whose place the
  name would not say keeps the older form.

## 0.0.76

- An acid group of an oxoacid that is not the principal one is now cited as a prefix built from
  the acid's own name, with "-oyl" in place of "-ic acid" (P-67.1.4.4):
  "(2-phosphorodichloridothioylethyl)phosphonic dibromide",
  "(2-phosphorodibromidoylethyl)phosphonic dichloride". Formula used to name those groups
  "(dichlorophosphoryl)" and give the whole compound a hydride name.
- A molecule with more than one acid centre now gets an acid name: the senior centre, the one
  with the most oxygens on it, takes the suffix and the others are cited as prefixes. Formula
  used to give up on an acid name as soon as there were two centres.
- The oxoacids that carry no carbon at all are named at last ("phosphorodichloridic acid",
  "phosphoramidochloridic acid", "phosphorodichloridothioic acid"). The general namer needs a
  carbon for its parent hydride, so those acids used to come out as a formula.
- The reader takes the new prefixes, on their own and inside a chain or ring name.

## 0.0.75

- An acid group of a chalcogen acid is now written as a prefix the way the book does, the acid's
  own name with "-oyl" for "-oic" (P-65.1.5.1, P-66.6.3): "4-(ethanethioyl)benzoic acid",
  "4-(methaneselenoyl)cyclohexane-1-carboxylic acid", "N-(propanethioyl)acetamide",
  "(dimethylcarbamoselenoyl)", "cyclohexanecarbothioyl", "hydrazinecarbothioyl". Formula used to
  name these groups as substituted hydrides ("1-sulfanylideneethyl").
- A group joined to such a carbon through a chalcogen makes it a "carbonothioyl":
  "4-(hydroxycarbonothioyl)pyridine-2-carboxylic acid",
  "2-[(methylsulfanyl)carbonothioyl]benzenecarboximidic acid". On an oxygen the group is
  enclosed, as a composite prefix should be: "({[(sulfanylcarbonyl)oxy]carbonothioyl}oxy)".
- The halides of those acids are named from the acid as well (P-65.5.1): "ethanethioyl chloride",
  "cyclohexanecarbothioyl chloride".
- An acyl group of a chalcogen acid on a nitrogen is cited as a prefix, as the book does
  ("N-(ethanethioyl)ethanethioamide", "3-(carbamothioylamino)propanoic acid"), and no longer
  contracted to an "-amido" prefix, which could not be read back.
- The reader takes all of these.

## 0.0.74

- A salt's cation now carries a multiplying prefix, as the preferred IUPAC name does:
  "disodium sulfate", "trilithium phosphate", "bis(N,N-diethylethanaminium) ethylphosphonate".
  The everyday form without it ("sodium sulfate") is kept as the compound's other name, and the
  reader takes both. The anion is not counted, since its number follows from the cation's charge
  ("iron(III) chloride"), and a cation whose name already gives the charge takes no prefix
  ("titanium(III) oxide").
- Names in the other languages are unchanged: they write no prefix on the cation, so they are
  built from the bare name ("сульфат натрия", "Natriumsulfat", "硫酸钠").
- The reader takes a multiplied cation in more places than before: with a long organic anion
  whose own name already carries a charge ("disodium 3-(4-oxidophenyl)propanoate"), and with an
  organic cation ("bis(tetramethylammonium) hexafluorosilicate", which did not read at all).

## 0.0.73

- Salts of the oxoacids of elements other than carbon, phosphorus and sulfur take their anion
  from the acid itself (P-67.1.3.1): "potassium dimethylarsinate", "sodium methylarsonate",
  "sodium methylphosphonite". Where a carboxylic acid group is there as well it stays the senior
  acid and names the compound.
- The OH groups of the acids of boron and of the pnictogens in their lower state, which carry no
  double bond ("methylphosphonous acid"), count as acid places, so their salts and the hydrogen
  salts of boric acid are named.

## 0.0.72

- A halogen on an oxygen has a prefix of its own, so such structures are named at all:
  "(fluorooxy)benzene", "1,1,1-trifluoro-2-(fluorooxy)ethane", "(chlorooxy)methane".
- Formula now writes, and not only reads, the esters of the oxoacids of the halogens
  (P-67.1.4.1.1): "phenyl hypofluorite", "3-oxobutyl bromate", "ethyl periodate". The ester name
  is the preferred one, so it wins over the plain "(halogenooxy)" prefix.

## 0.0.71

- The reader takes the esters of the oxoacids of the halogens (P-67.1.4.1.1): "phenyl
  hypofluorite", "3-oxobutyl bromate", "methyl hypochlorite", "ethyl periodate". The word says
  which acid it is and how many oxygens the halogen carries. Formula does not yet write these
  names: a group on an oxygen of a halogen has no prefix of its own, so such a structure still
  has no name at all.

## 0.0.70

- Mixed anhydrides of an organic and an inorganic acid are named and read (P-65.7.1.2.1):
  "acetic dimethylarsinic anhydride", "acetic dimethylborinic anhydride", "benzoic hypoiodous
  anhydride". Each half is named as the acid it is, as for the anhydrides of two organic acids.
  With an acid group of its own left over, the acyl group on the oxygen stays a substituent and
  the compound keeps the acid's name ("(propanoyloxy)boronic acid").
- The retained acyl names of these acids' halides, where every place carries the same group
  (P-67.1.2.1, P-67.1.2.4.1): "phosphoryl triisocyanate", "sulfuryl diisocyanate",
  "N-methylsulfamoyl chloride". A mixture of groups is still named on the acid, one of them as an
  infix ("sulfurisocyanatidic fluoride").

## 0.0.69

- Sulfur's own oxoacids, their amides, halides and imides are named and read (P-67.1.1,
  P-67.1.2): two double bonds on the centre make "sulfuric", one "sulfurous", and what replaced
  an oxygen is cited as an infix — "N,N-dimethylsulfuric diamide", "N-methylsulfurimidous
  dichloride", "pentamethylsulfurimidous diamide", "sulfurisocyanatidic fluoride",
  "N,N,N′,N′-tetramethyl-N′′-phenylsulfurimidic diamide". A carbon group on the sulfur makes it a
  sulfonic or sulfinic acid, which is named as a chain or ring as before.
- The italic letters of these acids' prefixes go in alphabetical order: "B,N-dimethylboronamidic
  acid", not "N,B-".
- An amidic acid keeps the locants of its amide ("N,N-dimethylphosphoramidic acid"); only when
  every acid group is an amide are they dropped ("hexamethylphosphoric triamide", P-16.3.3).

## 0.0.68

- The esters of the oxoacids of phosphorus, arsenic, antimony and boron are named and read
  (P-65.6.3.2, P-67.1.4.1.1): the group on each of the acid's own chalcogens is a word of its
  own and the ending says the class, "-ic acid" giving "-ate" and "-ous acid" "-ite" — "methyl
  diphenylphosphinite", "methyl phenylphosphonochloridate", "dimethyl
  N,N-dimethylphosphoramidate", "methyl bis(1-hydroxybutan-2-yl)borinate".
- Where the centre carries more than one kind of chalcogen, each group is cited with the atom it
  sits on, which is what the italic marks are for: "S-ethyl O-methyl phenylphosphonothioate",
  "S-methyl dimethylarsinothioate", "O,O-diethyl Se-phenyl phosphorothioselenoate". With only one
  kind no mark is needed ("ethyl diethylphosphinodithioate").
- The esters, amides and hydrazides of nitrous and nitric acid are named and read
  (P-67.1.4.1.1, P-66.1): "pentyl nitrite", "S-methyl thionitrate", "dipropylnitrous amide",
  "(chloromethyl)(methyl)nitramide", "N′-hexylidenenitrous hydrazide". The acids themselves,
  their salts and the nitro group as a substituent are unchanged.
- Two structures that were named as substituted hydrides now get the ester name the book gives
  them: "triethyl N-phenylphosphorimidate" and "O,O-diethyl Se-phenyl phosphorothioselenoate".

## 0.0.67

- The amidrazones of P-66.4.2 are named: a hydrazone of the amide ("ethanehydrazonamide",
  "benzenecarbohydrazonamide"), a hydrazide of the imidic acid ("benzenecarboximidohydrazide"),
  and both at once ("thiophene-3-carbohydrazonohydrazide"). The N marks run over the nitrogens
  that can carry a group, the amide or hydrazide nitrogen first and the imino side last:
  "N′′-ethyl-N-methyl-N′-phenylbenzenecarboximidohydrazide".
- The imidoyl groups, which stand to the imidic acids as the acyl groups do to the carboxylic
  ones, are cited as prefixes (P-66.4.1.2.2): "3-(hydrazinecarboximidoyl)benzoic acid",
  "3-carbamohydrazonoylbenzoic acid", "4-(N′-ethyl-N,N-dimethylcarbamimidoyl)benzoic acid". On a
  nitrogen they become the amide the group comes from: "4-ethanimidamidobenzoic acid",
  "3-methanimidamidopropanoic acid".
- The reader takes all of these, the ring forms among them ("pyridine-2-carboximidamido",
  "4-(trifluoromethyl)benzene-1-carboximidoyl"), and N marks with more than one prime.

## 0.0.66

- Three rings in a row are named by the fusion rules in more of the cases P-25.3 covers. A ring
  attached to two alike rings is named on both of them (P-25.3.2.4): "benzo[1,2-b:4,5-c′]difuran",
  "furo[3,2-b:4,5-b′]difuran", "2H,10H-dipyrano[4,3-b:2′,3′-d]pyridine". A ring attached to the
  next one, which is attached to the base, is cited with the locants of both (P-25.3.3.1.2):
  "cyclopenta[4,5]pyrrolo[2,3-c]pyridine", "furo[3′,4′:5,6]pyrazino[2,3-c]pyridazine",
  "benzo[3,4]cyclohepta[1,2-d][1,2,3]triazole". Systems that used to fall back to a von Baeyer
  name now have their fusion name.
- The base component is chosen by the heteroatoms it holds, so "dipyrido[1,2-a:2′,1′-c]pyrazine"
  keeps its pyrazine, which holds more nitrogen than either pyridine, while two furans outrank the
  benzene ring between them.
- Where two unlike prefixes are attached, the lower letter goes to the one cited first:
  "furo[3,4-b]thieno[2,3-e]pyrazine".
- Three more fused parents are known: 2,1-benzoxazole, 2,1-benzothiazole and 2-benzothiophene,
  with "[2,1]benzoxazolo", "[2,1]benzothiazolo" and "[2]benzothieno" as prefixes, giving names
  such as "thieno[3,2-f][2,1]benzothiazole".
- The reader takes a fusion name that cites another component as the base, or its locants in
  another order, as the system its descriptors describe, so both "dipyrido[2,3-b:2′,3′-e][1,4]-
  thiazine" and "[1,4]thiazino[2,3-b:5,6-b′]dipyridine" draw the same rings.

## 0.0.65

- The imines of the mononuclear hydrides of phosphorus, arsenic, silicon, sulfur and their like
  are named on those parents (P-68.3.2.3.1, P-68.4.3): "N-methylphosphanimine",
  "1,1-dimethyl-N-phenylsilanimine", "As,As,As-trimethyl-λ⁵-arsanimine",
  "N-ethyl-P,P,P-triphenyl-λ⁵-phosphanimine", "S,S-diethyl-N-phenyl-λ⁴-sulfanimine",
  "ethyl(methyl)-λ⁴-sulfanediimine", "dimethyl(phenyl)-λ⁶-sulfanetriimine". A centre with more
  bonds than its standard number says so with λ, and its own groups then take its italic letter
  in place of the locant 1.
- Carbodiimides are named as the imines of methane (P-62.3.1.4): "methanediimine",
  "dicyclohexylmethanediimine".
- Hydroxylamine keeps its name, its two atoms taking the italic locants N and O
  (P-68.3.1.1.1): "O-methylhydroxylamine", "O-phenylhydroxylamine",
  "N,O-dimethylhydroxylamine", where Formula wrote "(aminooxy)methane" before.
- Azoxy compounds are named as the oxides of their diazenes (P-68.3.1.3.3.1):
  "diphenyldiazene oxide", "(1-chloronaphthalen-2-yl)(phenyl)diazene 2-oxide", in place of the
  "-ONN-azoxy" prefixes of other practice, which the reader still takes.
- Formazan keeps its name, numbered along its chain (P-68.3.1.3.5): "3,5-diphenylformazan",
  "1,3-diphenylformazan".
- A multiplicative name is now only given where the units hang on like atoms of the central
  group (P-15.3.1.1), so a formazan carrying two rings is named as the substituted formazan it is.
- The reader takes all of these names, and the forms of them that leave out a locant nothing
  turns on.

## 0.0.64

- Imines are now named with the suffix "-imine" (P-66.4.1): "pentan-2-imine", "methanimine",
  "N-methylethanimine", "thiolan-2-imine", "naphthalen-2(1H)-imine",
  "N,1-bis(4-chlorophenyl)methanimine". Formula wrote them as "2-iminopentane" before.
- An oxime is the imine of its ketone with the oxygen written as a group on the nitrogen
  (P-68.3.1.1.2): "N-hydroxypentan-2-imine", "N-ethoxypropan-1-imine",
  "N²,N³-dihydroxybutane-2,3-diimine", "N-hydroxycyclohexanimine". Imines come last in the
  seniority order of P-41, so any other characteristic group still names the parent and leaves
  them as "(hydroxyimino)" prefixes.
- The reader takes the new suffix on chains and on rings, with its N-prefixes.
- A group on a hydrazine prefix no longer carries a locant it does not need, as the
  recommendations write them (P-68.3.1.2.2): "(phenylhydrazinylidene)",
  "(propan-2-ylidene)hydrazinyl". With two groups on one nitrogen the locants stay
  ("2,2-dimethylhydrazinylidene").

## 0.0.63

- The acid halides and the amides of those oxoacids now have their class names (P-65.6,
  P-67.1.2.5): "phenylphosphonic dichloride", "diethylphosphinothioic chloride",
  "diphenylphosphinous chloride", "dimethylphosphinous azide", "phosphonic diisocyanate",
  "diphenylstibinous isocyanate", and with two kinds of halogen on the centre,
  "phenylphosphonous bromide chloride".
- The amides with them: "hexamethylphosphoric triamide", "N,N,P,P-tetramethylphosphinic amide",
  "N,N′-dimethyl-P-phenylphosphonic diamide",
  "N,N-diethyl-N′,N′-dimethyl-As-phenylarsonothioic diamide". The groups on the centre are told
  from the groups on a nitrogen by the centre's own italic letter, and the nitrogens take N, N′
  and N″ in the order their groups are cited; nitrogens carrying nothing but one and the same
  group need no locants at all.
- A halide or an amide beside an acid group of its own is cited as an infix instead, as the
  recommendations have it: "N,N-dimethylphosphoramidic dichloride",
  "P-ethyl-N,N-dimethylphosphonamidic chloride", "phenylphosphonochloridic acid".
- Fixed: an acid of phosphorus, arsenic, antimony or boron whose acid groups had all been
  replaced by halogens was given an acid's name, which claimed a hydrogen it has not got
  ("phenylphosphonodichloridic acid" for what is "phenylphosphonic dichloride").
- The acids of arsenic, antimony and bismuth may now carry –SH groups and nitrogens of their own,
  which Formula refused to name at all before ("diphenylarsinothious acid").

## 0.0.62

- The oxoacids of phosphorus, arsenic, antimony and boron now have the names the
  recommendations keep for them (P-67.1): "methylphosphonic acid", "diethylphosphinic acid",
  "phenylboronic acid", "phenylstibonous acid", "diphenylarsinous acid". How many acid groups the
  centre carries says which name — three "phosphoric", two "phosphonic", one "phosphinic" — and
  a double bond on the centre makes it "-ic", none "-ous".
- Their replacement forms come with them: "methylphosphonothioic acid",
  "diethylphosphinodithioic acid", "dimethylphosphinoselenoic acid", "phenylphosphonochloridic
  acid", "methylphosphonocyanatidic acid", "phenylphosphononitridic acid",
  "ethylboronochloridic acid".
- As(=O)(OH)₂, Sb(=O)(OH)₂ and B(OH)₂ are written as the prefixes "arsono", "stibono" and
  "borono" where a senior acid takes the name: "arsonoacetic acid", "4-boronobenzoic acid",
  "(4-arsonobutyl)phosphonic acid".
- The reader takes all of these back, and acyl groups on the oxygens of boron and phosphorus
  acids with them: "(propanoyloxy)boronic acid".

## 0.0.61 — 2026-12-18

### Name to Structure and Structure to Name

- Carbonic acid with its oxygens replaced, by the functional replacement infixes (P-65.2.1):
  "carbonochloridic acid", "carbonochloridimidic acid", "carbonoperoxoic acid",
  "carbonodiperoxoic acid", "carbonimidic acid", "carbonimidothioic acid",
  "carbonohydrazonic acid", "carbonotrithioic acid", "carbonazidic acid",
  "carbonocyanidic acid", "carbonisothiocyanatidic acid", "carbamimidic acid",
  "carbamimidothioic acid", "carbamoperoxoic acid", and the amides of these acids
  ("carbonochloridic amide", "carbonohydrazonic diamide"). Before, each was named by prefixes
  ("chlorooxomethanol", "imino(sulfanyl)methanol").
- The retained names stay where the recommendations keep them: carbonic acid, carbamic acid,
  urea, guanidine, thiourea and selenourea.
- Where a name would not say which oxygen a lone chalcogen replaced, it is not used: the
  recommendations write "carbonothioic O-acid" or "S-acid" for those, which Formula has not got.
- Name to Structure reads all of the above.

## 0.0.60 — 2026-12-18

### Name to Structure and Structure to Name

- Carbonic acid keeps its retained name, with its esters, its anions and the chains of it
  (P-65.2.1.1, P-65.2.2, P-67.1.3.1): "carbonic acid", "dimethyl carbonate", "diethyl carbonate",
  "ethyl methyl carbonate", "methyl phenyl carbonate", "methyl hydrogen carbonate",
  "hydrogen carbonate", "dicarbonic acid", "tricarbonic acid", "tetracarbonic acid",
  "dimethyl dicarbonate" and so Boc anhydride as "di-tert-butyl dicarbonate". Before, these were
  named by prefixes ("hydroxyformic acid", "dimethoxy(oxo)methane"). A cyclic one keeps its ring
  name, an amide nitrogen still makes a carbamate, and an acyl group on an oxygen still makes an
  anhydride. Past four carbons the chain is named as an oxa chain, as the recommendations have it.
- An acyl cyanide is named as an acid halide is, the C≡N group standing where the halogen would
  (P-66.6.3): "acetyl cyanide", "heptanoyl cyanide", "3-chloropropanoyl cyanide",
  "methanesulfonyl cyanide", "benzoyl cyanide", "cyclohexanecarbonyl cyanide",
  "ethanedioyl dicyanide". A nitrile that is not on an acid group keeps its own suffix.
- A multiplying prefix takes a hyphen before an italicised one: "di-tert-butyl", not "ditert-butyl".
- Name to Structure reads all of the above.

## 0.0.59 — 2026-12-18

### Name to Structure and Structure to Name

- An acyl group on an amine nitrogen is now named as the amide it comes from, its "-amide"
  becoming "-amido" (P-66.1.1.4.2.1): "4-formamidobenzoic acid", "4-benzamidobenzoic acid",
  "4-propanamidobenzoic acid", "(cyclohexanecarboxamido)acetic acid",
  "2-(methanesulfonamido)benzoic acid". Before, only "acetamido" was written this way and
  everything else became "(formylamino)", "(benzoylamino)" and the like. The prefixes built on a
  parent hydride are enclosed, as the recommendations write them; the plain ones are not.
- Name to Structure reads all of these, with their own substituents and locants
  ("4-(2-phenylacetamido)benzoic acid", "2-benzamido-2-phenylacetic acid").
- A carbamoyl or sulfamoyl group keeps its own name, since it already names an amide
  ("(phenylcarbamoyl)amino", not "phenylcarbamamido").

## 0.0.58 — 2026-12-18

- A chain of like heteroatoms is now a parent hydride of its own, as IUPAC has it (P-68.3.1,
  P-68.4.1), and it is senior to a chain or a ring of carbon (P-44.1.2.2). Nitrogen chains:
  "phenylhydrazine", "1,1-dimethylhydrazine", "1,2-dimethyltetraazane", "diphenyldiazene",
  "1,3-diphenyltriaz-1-ene". Chalcogen chains of three or more: "dimethyltrisulfane",
  "methyltrisulfane", "dimethyltrioxidane", "methyl(phenyl)triselane". Before, the carbon was
  the parent and the chain a prefix ("hydrazinylbenzene", "(methyltrisulfanyl)methane").
- Two chalcogens stay a prefix where they carry nothing of their own, as the Blue Book names
  them ("(methyldisulfanyl)methane", P-63.3.1); they become the parent when a suffix group sits
  on the chain ("2-(2-chlorocyclohexyl)-N-methyl-N-phenyldisulfane-1-carboxamide").
- A group whose carbon lies outside such a chain is named by its "carbo" suffix, as it is on a
  ring: "hydrazinecarboxamide", "N,1-dimethylhydrazine-1-carboxamide", "diazenecarbonitrile",
  "diazenecarbohydrazide", "methyl hydrazinecarboxylate", "N-phenylhydrazinecarboxamide".
- A carbon chain does the same where it must: two acid groups fit its ends, and a third is
  written as a "carbo" suffix (P-65.1.1, P-66.1.1). "Propane-1,2,3-tricarboxylic acid",
  "2-hydroxypropane-1,2,3-tricarboxylic acid" (citric acid), "propane-1,2,3-tricarboxamide",
  "ethane-1,1,2-tricarboxylic acid". Before, one group became a "carboxy" or "carbamoyl"
  prefix ("3-carboxy-3-hydroxypentanedioic acid").
- The parent still holds as much of the principal groups as it can, so a chain that can carry
  them all keeps them: "butanedioic acid", not "ethane-1,2-dicarboxylic acid".
- An amidine's nitrogens carry groups of their own (P-66.4.1.2.1.2): the imino nitrogen is
  marked "N′" and the amino one "N". "N′-methylethanimidamide",
  "N′-ethyl-N-methylbenzenecarboximidamide", "N′-methyl-N,N-diphenylbenzenecarboximidamide".
  Before, such a compound was named by prefixes (`{[(Z)-ethylimino](methylamino)methyl}benzene`).
- Several hydrazides are named at once while none of them carries a group of its own:
  "butanedihydrazide", "benzene-1,4-dicarbohydrazide", "ethane-1,1,1-tricarbohydrazide".
- Name to Structure reads all of the above.

## 0.0.57 — 2026-12-18

- Esters of a polybasic acid, with every acid group esterified, are named the way IUPAC names
  them (P-65.6.3.2.1): each alkyl group is a word of its own before the name of the acid, alike
  ones multiplied. "Dimethyl butanedioate", "diethyl propanedioate", "ethyl methyl
  butanedioate", "dimethyl benzene-1,4-dicarboxylate", "bis(2-ethylhexyl)
  benzene-1,2-dicarboxylate", "dimethyl benzene-1,3-disulfonate". Before, one ester was the
  parent and the rest were prefixes ("methyl 4-ethoxy-4-oxobutanoate").
- When the alkyl groups differ and the acid groups are not alike, each alkyl word carries the
  locant of its own acid group: "1-benzyl 2-tert-butyl 4-hydroxypyrrolidine-1,2-dicarboxylate",
  "6-ethyl 1,5-dimethyl 2-azabicyclo[3.1.0]hexane-1,5,6-tricarboxylate".
- Anhydrides of substituted acids take "bis" (P-65.7.1.2.2): "bis(chloroacetic) anhydride",
  "bis(6-aminohexanoic) anhydride". Triflic anhydride is "bis(trifluoromethanesulfonic)
  anhydride" by that rule, where it was "trifluoromethanesulfonic anhydride" before.
- Anhydrides with a bridge that is not oxygen, and with thioacid halves, are named
  (P-65.7.1.2, P-65.7.7): "propanethioic anhydride", "benzoic thioanhydride", "acetic
  selenoanhydride", "acetic propanoic thioanhydride", "ethanethioic propanethioic
  thioanhydride", "acetic peroxyanhydride", "acetic dithioperoxyanhydride". A diacyl peroxide
  is now named as the peroxyanhydride it is ("benzoic peroxyanhydride" for what was "dibenzoyl
  peroxide"); the old names still read.
- Name to Structure reads all of the above.

## 0.0.56 — 2026-12-18

- Cations that are a bond short are named with "-ylium" (P-73.2), as the group of the same
  shape with "ium" after it: "methylium", "propan-2-ylium", "triphenylmethylium",
  "cyclohepta-2,4,6-trien-1-ylium". An onium ion with a bond too many keeps its own name
  ("trimethylsulfanium", "tetramethylammonium").
- Hydroperoxides take "-peroxol" and peroxy acids "-peroxoic acid" (P-63.4, P-65.1.6), instead
  of a hydroperoxy prefix: "ethaneperoxol", "2-methylpropane-2-peroxol" (tert-butyl
  hydroperoxide), "ethaneperoxoic acid" (peracetic acid), "benzenecarboperoxoic acid",
  "ethane-1,2-diperoxol". An alcohol in the same molecule still outranks them (P-41), so
  HOCH₂CH₂OOH stays "2-hydroperoxyethan-1-ol".
- Imidic acids are named by their own suffixes (P-65.1.3.1): "ethanimidic acid",
  "benzenecarboximidic acid", "benzene-1,2-dicarboximidic acid", "propanimidothioic acid",
  where Formula used to write "1-iminoethan-1-ol".
- Esters of the thio acids are named after them (P-65.6.3.3), with the sulfur cited:
  "S-ethyl ethanethioate", "S-methyl benzenecarbothioate", "S-dodecyl 2-methylpropanethioate".
  Before, those came out as "1-(ethylsulfanyl)-1-oxoethane".
- Name to Structure reads all of the above, and the names of the three families keep whatever
  stereodescriptors they carry.

## 0.0.55 — 2026-12-18

- Radicals are named (P-71.1): a structure with a free valence gets the name of the group of
  the same shape — "propyl", "propan-2-yl", "benzoyl", "cyclohexyl", "naphthalen-2-yl",
  "2-hydroxyethyl" — and two dots on one atom give an "-ylidene": "methylidene",
  "cyclohexylidene", "diphenylmethylidene". An atom on its own is named after its hydride:
  "oxidanyl" for HO•, "chloranyl", "azanyl", "oxidanylidene". More than one free valence
  carries locants: "ethane-1,2-diyl", "propane-1,3-diyl", "benzene-1,3-diyl". Name to
  Structure reads all of them, and a name that is merely a substitutive prefix ("chloro",
  "hydroxy") is not offered as a radical's name.
- Carbanions and the other anions of a parent hydride are named (P-72.2): "methanide",
  "benzenide", "propan-2-ide", "dimethylphosphanide", "cyclopenta-2,4-dien-1-ide". The anion
  centre takes the lowest locant and the parent is numbered from it, as a free valence is.
- Fixed a crash when reading a name whose locants carry primes, such as
  "trimethyl[2-(9,9′-spirobi[fluoren]-4′-yl)ethynyl]silane": a prime is three bytes, and the
  spiro reader cut one in half. Such names now read, which also named 53 more structures of
  the check sets and 11 more of the Blue Book's examples.

## 0.0.54 — 2026-12-18

- The hydride PH₃ and its derivatives are now named "phosphane", the preferred IUPAC name
  (P-21.1.1, Table 21.1), where Formula wrote the older "phosphine": "triphenylphosphane",
  "methylphosphane", "(propan-2-yl)phosphane", "triphenylphosphane oxide", "dimethylphosphane
  sulfide", "triethylphosphane selenide", and "dichloridobis(triphenylphosphane)palladium(II)"
  for the ligand. "PH3" typed as a formula gives "phosphane" too.
- Name to Structure reads both spellings, so "triphenylphosphine" and "triphenylphosphane" give
  the same drawing, as do the oxides, sulfides and selenides. Nothing that used to be read
  stopped being read.
- Names of the rings keep their own spelling, which the rules do not change: "phosphinine",
  "phosphindole", "phosphinoline"; so do "phosphinic acid" and the "phosphinoyl" prefix.
- The chalcogen analogues of the carboxylic acid are named as such (P-65.1.5.1):
  "benzenecarbothioic S-acid" for C(=O)SH, "benzenecarbothioic O-acid" for C(=S)OH and
  "benzenecarbodithioic acid" for C(=S)SH, with the chain forms "ethanethioic S-acid",
  "ethanethioic O-acid", "ethanedithioic acid" and more than one group on a parent
  ("benzene-1,4-dicarbothioic S-acid"). Before, both C(=S)OH and C(=O)SH were called a
  methanol with a sulfanylidene prefix — one name for two different compounds. Their anions
  follow ("benzenecarbodithioate"), and Name to Structure reads all of them.
- Anhydrides are named after their acids (P-65.7.1): "acetic anhydride", "hexanoic
  anhydride", "benzoic anhydride", and the mixed ones with both acids in alphanumerical order
  ("acetic benzoic anhydride", "2-bromopropanoic methanesulfonic anhydride"). Before, only the
  sulfonic ones had such a name and the rest came out as "1,1′-oxybis(1-oxoethane)". A cyclic
  anhydride keeps its ring name, which is its preferred one ("2-benzofuran-1,3-dione",
  "oxolane-2,5-dione"), and Name to Structure reads the names in use for those too
  ("phthalic anhydride", "succinic anhydride", "maleic anhydride"). A half-ester of carbonic
  acid is no acid of its own, so Boc anhydride keeps its ester name.
- The suffixes that name a group through a ring nitrogen now include the thioamide, the
  hydrazide and the amidine, as the amide already did: "piperidine-1-carbothioamide",
  "piperidine-1-carbohydrazide", "piperidine-1-carboximidamide",
  "N-benzylthiomorpholine-4-carbothioamide" (P-66.1.2.1, P-66.3.1, P-66.4.1), where Formula
  wrote "1-carbamothioylpiperidine" or "hydrazinyl(piperidin-1-yl)methanone".

## 0.0.53 — 2026-12-17

- Names now follow the IUPAC Recommendations 2013 ("Blue Book") where Formula used an older or
  its own convention. First change: locants are left out where the rules leave them out
  (P-14.3.4.5, P-14.3.4.6) — "chloroacetic acid", "difluoroacetic acid", "chloroacetamide",
  "hydroxy(phenyl)acetaldehyde", "chloropropanedioic acid". Locants stay where a different
  compound could be meant ("2,2,3,3,3-pentafluoropropan-1-ol", "1-chloropropan-2-one").
- Name to Structure reads both forms, so "chloroacetic acid" and "2-chloroacetic acid" give the
  same drawing. Every name Formula gave before still reads back.
- Multiplicative names (P-15.3): identical parent structures joined by a symmetrical central
  group now get the name IUPAC prefers — "1,1′-oxydibenzene" (before, "phenoxybenzene"),
  "2,2′-oxydi(ethan-1-amine)", "4,4′-sulfanediyldibenzoic acid", "2,2′,2″-nitrilotriacetic acid",
  "1,1′-peroxydibenzene", "1,1′-methylenebis(disilane)", "4,4′-oxydi(benzene-1-sulfonic acid)".
  Where the central atom is itself the senior parent the name is unchanged, so "ethoxyethane"
  and "triphenylphosphine" stay as they were. Name to Structure reads these names.
- Central groups of several atoms (P-15.3.1.2.1) and composite ones (P-15.3.1.2.2.2): a ring or
  chain carrying the units is named as its polyvalent prefix — "(benzene-1,3,5-triyl)tris(silane)",
  "4,4′,4″-(ethane-1,1,2-triyl)tribenzoic acid", "1,1′-(ethane-1,2-diyl)dibenzene" — and a core
  with the same group repeated out to each unit gets the two-part central name:
  "2,2′-[oxybis(ethane-2,1-diyloxy)]diacetic acid", "4,4′-[ethane-1,2-diylbis(oxy)]dibenzoic acid",
  "4,4′-[(2-methylpropane-1,3-diyl)bis(oxy)]diphenol", "[oxydi(tetradecane-14,1-diyl)]bis(silane)".
  These are the central groups of the DOTA-like chelating agents. Name to Structure reads them,
  including names whose unit Formula cannot yet name on its own, such as
  "[azanediylbis(methylene)]bis(phosphonic acid)".
- The naming rules the app reads as data are now in one file (src/iupac_rules.txt), each table
  citing its Blue Book section: multiplying prefixes, alkane stems, replacement prefixes, ring
  assembly numerals, the seniority of parent hydrides and of compound classes (P-41).

## 0.0.52 — 2026-12-17

- Radioisotopes on metals and one-atom ions are now named and read back instead of being left out
  of the name: "[⁶⁴Cu]copper(II) chloride", "[¹⁷⁷Lu]lutetium chloride", "sodium [¹³¹I]iodide",
  "potassium [¹⁸F]fluoride", "sodium per[⁹⁹Tc]technetate", "tetraammine[⁶⁴Cu]copper(II)", in all
  eight languages ("хлорид [⁶⁴Cu]меди(II)"). Before, the label was silently dropped.
- More isotope labels: fully deuterated compounds and NMR solvents ("(²H₆)(methanesulfinyl)methane",
  "(²H₄)methanol", "(²H₂)water"), ¹⁵N/¹³C in a principal group ("[¹⁵N]acetamide"), ²H on rings
  with a principal group ("3,4-dimethoxy(6-²H₁)benzaldehyde") and on groups ("[(4-²H₁)phenyl]…").
- Newly named: ring phosphonium ions ("1-butyl-1-methylphospholan-1-ium iodide",
  "…-1,2-oxaphosphol-2-ium"), R₂PH₂⁺ and halogen-, amino- or oxy-substituted phosphonium ions,
  arsonium salts, oxidanium ions, diazonium salts with S, sulfonic anhydrides
  ("trifluoromethanesulfonic anhydride"), diacyl peroxides ("dibenzoyl peroxide"), N-hydroxy and
  N-silyl sulfonamides, sulfoxides drawn S⁺–O⁻, sulfonamides with N=PR₃ ("N-(triphenyl-
  λ⁵-phosphanylidene)…sulfonamide"), arylphosphonofluoridodithioates, dibutyl(oxo)stannane,
  salts of ionic ferrocenes, and inorganic anions drawn alone ("hexafluorophosphate", "phosphate").
- Phosphate esters with an ammonium group are named as the cation, which is senior.
- Sulfonimidamides and sulfonimidates: "4-fluoro-N-methyl-N′-(triphenylmethyl)benzene-1-sulfonimidamide",
  "1H-benzotriazol-1-yl N-(triphenylmethyl)quinoline-6-sulfonimidate"; N-acyl ones stay amides.
- β-Diketonate complexes: "bis(pentane-2,4-dionato-κ²O)copper(II)" (Cu(acac)₂), also with a
  labelled metal ("bis(pentane-2,4-dionato-κ²O)[⁶⁴Cu]copper(II)").
- In names placed on the canvas, the donor atoms after κ are italic, as IUPAC prints them
  (κ²*O*, κ³*N*¹,*N*⁴,*N*⁷).
- Also newly named: carbanion salts ("potassium tricyanomethanide"), sulfite diesters, silyl
  esters of sulfuric and phosphonic acids, silyl diazenes, N-sulfanyl sulfonimides.

## 0.0.51 — 2026-12-17

- Structure to Name: wrong or non-IUPAC names found by the check of new structures are fixed, and
  the names now read back:
  - pentavalent P, As, Sb and Bi get λ⁵: "pentaphenyl-λ⁵-phosphane", "difluorotri(phenyl)-λ⁵-bismuthane";
  - phosphines with one carbon group: "(propan-2-yl)phosphine" (before, "2-phosphanylpropane"),
    "(propan-2-yl)phosphine oxide"; H₂P(=O)– is "phosphinoyl", not "phosphoryl";
  - arsonic and arsinic acids: "phenylarsonic acid" (before, "phenyl-λ⁵-arsanetriol");
  - sulfinic acids and their salts: "sodium 4-methylbenzene-1-sulfinate";
  - N-acyl sulfoximines and sulfilimines are named as amides: "N-[methyl(oxo)(phenyl)-λ⁶-sulfanylidene]acetamide";
  - missing brackets added: "[cyano(sulfanylidene)methyl]", "{[(…)sulfanyl]oxy}", "[(triphenylmethyl)peroxy]";
  - salts with two kinds of anion or cation say how many ions there are: "bis(1H-imidazol-3-ium) …".
- Name to Structure reads ¹³C, ¹¹C, ¹⁸F and other labels: "methoxy[¹³C]methane", "[1-¹³C]acetate",
  "2-[¹⁸F]fluoroethan-1-ol"; and a ring B⁻ ("boranuida") gets its hydrogen.
- The new words are translated into all eight languages.

## 0.0.50 — 2026-12-17

- Structure to Name was checked on 39,403 structures from recent articles: 98.7 % now get a name
  that reads back to the same structure (before, 97.9 %). Newly named: phosphoramidites and P(III)
  chlorides, phosphonium betaines, phosphorofluoridodithioates, sulfonimidoyl fluorides, SF₄ groups,
  sulfoximines on nitrogen, esters of N–OH compounds, acyl peroxides, N-fluoro amides, thiocarbamoyl
  fluorides, cyclic halonium salts ("dibenzo[b,d]iodol-5-ium"), butyllithium and Grignard reagents
  ("bromo(cyclopentylmethyl)magnesium"), salts with up to ten HCl ("hexahydrochloride") and more
  ²H labels.
- Acid halides now have their IUPAC names: "acetyl chloride", "butanedioyl dichloride",
  "pyridine-2-carbonyl chloride", "4-bromobenzene-1-sulfonyl chloride" (before, "1-chloro-1-oxoethane"
  and "(chlorocarbonyl)pyridine"-style names), in all eight languages.
- A wrong name is fixed: "dicyanomethyl … phosphonate", which is another compound, is now
  "bis(cyanomethyl) …".
- Two crashes are fixed: naming a ring ²H next to a group, and reading names that contain λ⁵.
- Name to Structure reads more published spellings: p-tolyl, tosyl, substituted benzyl and allyl,
  vinyl, styryl, biphenyl, ChemDraw's benzo[d]… ring names, "(methylthio)", urea locants 1 and 3,
  trivial acid names and oximes, and esters printed without the space ("methyl-4-…benzoate"). Of
  the authors' own names of the 39,338 structures, 62 % are now read as the right structure (before,
  46 %). "N-benzyl" on a diamine is no longer put on both nitrogens.
- Names in the other languages: salts of organic cations, esters of phosphorus acids and the missing
  fusion prefixes (pyrano, chromeno, dioxolo, tetrazolo …) are now translated instead of left in
  English. No translated name of the checked structures now reads back as another compound
  (before, five in Russian and one in German).

- NMR prediction has learnt from 14,107 compounds with ¹⁹F, ³¹P or ¹⁵N data (before, 13,468). New
  sources: CC BY 4.0 preprints from ChemRxiv, and compounds whose printed name could not be read,
  with the structure taken from the drawing beside the data in the supporting information (used only
  when its molecular formula equals the printed one).
- ¹⁹F: the mean error on articles kept out of the learning falls slightly (for example 4.17 to
  4.09 ppm); on the lefshift set it falls from 2.77 to 2.71 ppm, with 86 instead of 96 shifts more
  than 10 ppm off.
- ³¹P: simple phosphine oxides are kept at their known shifts (Ph₃P=O 29, MePh₂P=O 29.6,
  Ph₂P(O)H 21.5 in CDCl₃). A long series of α-amino phosphine oxides had otherwise moved them 5 to
  13 ppm too high. On articles kept out of the learning, the ³¹P error is about the same as before
  (mean 5.6–6.8 ppm).
- 7,446 articles are credited in NMR-DATA-SOURCES.txt.

## 0.0.49 — 2026-12-17

- In Russian, Name ↔ Structure no longer says names must be typed in English: it gives Russian examples (кофеин, 2-метилбутан, циклогексан), as Russian names have been read for a while.
- ¹⁹F: better predictions for fluorine on rings that Formula does not treat as aromatic.
  5-Fluorouracils and 5-fluorocytosines are now predicted near −167 ppm (before, about −115),
  and 6-fluoroimidazo[1,2-a]pyridines and fluoro enamines near −130 (before, −100).
- ¹⁹F: the oxygen of a fused furan ring now shields an aryl fluorine beside it
  (7-fluorobenzofurans near −137 ppm instead of −115), and a pyridine-type nitrogen of a fused ring
  does the same, to a smaller degree (8-fluoroquinolines, 4-fluorobenzimidazoles).
- Checked against the 2,043 measured fragments of the lefshift set (Novartis, MIT licence), which
  were not used for learning: the mean ¹⁹F error falls from 2.96 to 2.77 ppm, and the number of
  shifts more than 10 ppm off falls from 106 to 96.

## 0.0.48 — 2026-12-16

- ¹⁹F, ³¹P and ¹⁵N predictions learn from published spectra, as ¹H and ¹³C already did: 10,719 ¹⁹F, 2,761 ³¹P and 281 ¹⁵N compounds from CC BY articles and their supporting information. On articles kept out of the learning the mean error falls from 5.9 to 3.8 ppm for ¹⁹F, from 7.8 to 6.2 ppm for ³¹P and from 25.7 to 18.9 ppm for ¹⁵N.
- Better ¹⁹F rules: CF₂ groups by their neighbours, CHF and C–F, CF₂Br and CF₂Cl, gem-difluoroalkenes, fluorine on five-membered heteroaromatic rings, fluorosulfates, sulfamoyl and sulfonyl fluorides, SF₄, Si–F and N–F reagents.
- Better ³¹P rules: alkynyl and vinyl groups, phosphinates, P=S with vinyl groups, P=O in five-membered rings, furyl and thienyl phosphines, and phosphoramidates (a new group name, in all languages).
- ¹⁵N-labelled atoms get the learnt corrections too.
- Fixed: shift ranges printed as "−120.64–120.77" were read with the wrong sign when learning, and two ¹³C values of TBS methyl groups were stored as positive.
- The list of credited articles (NMR-DATA-SOURCES.txt) now has 7,427 articles.

## 0.0.47 — 2026-12-15

- New screenshots on the project page, taken with this version.
- `--edit-sequence N` opens the Nth text block's sequence in the Biopolymer tab at start (for screenshots and checks).

## 0.0.46 — 2026-12-15

- Fixed: a Russian name typed into Name to Structure lost its stereodescriptors' case ("(E)", "(1S,3aR)") and could not be read; only the Russian letters are now taken in lower case.
- Russian names that end in a ring name are read with its English "e" ("…-1,3-тиазол" → "…-1,3-thiazole"), and the "e" of prefixes such as "methylidene" is left alone.
- Porphyrins drawn with their double bonds and N–H placed differently count as the same compound when a name is read back.
- All 28,681 Russian names of the test set now read back to the structure they name.

## 0.0.45 — 2026-12-15

- Russian names are read back in nearly all cases (28,677 of the 28,681 test names): names with "оксидо" ("1-оксидопиридин-1-ий", "…метил(оксидо)азанийилиден…"), "триэтиларсаноксид", esters of groups in brackets ("[(9Z)-…-3-ил]бензоат"), and names where English keeps or drops a final "e" that Russian doesn't show ("…-1,9-диен-4,6-диин-3-ил", "…-1,3-дитиол-4-карбоксилат").

## 0.0.44 — 2026-12-15

- Russian: every compound name of the test set is now in Russian. Adducts are written with the class word first and the compound in the genitive ("гидрохлорид пиридин-2-амина", "гидрохлорид 4-аминобутановой кислоты", "дигидрат гидрохлорида …"); esters of phosphorus and sulfur acids as carboxylic esters are ("(4-ацетилфенил)-диэтилфосфат", "бис(дифенилметил)фосфат калия", "пропилсульфат натрия", "этил-гидро-фенилфосфонат").
- Russian names are read in more forms: adducts in both orders ("гидрохлорид X" and "X гидрохлорид"), salts of metals and of ammonium, azanium and other "-ий" ions ("хлорид натрия", "хлорид триэтилазания", "хлорид анилиния", "3-метилбутаноат натрия"), and the esters above.
- English "triethylazanium chloride" and other azanium salts with carbon groups only are read.

## 0.0.43 — 2026-12-15

- Russian compound names: 644 of the 852 names that were left in English are now in Russian. New: fused-ring prefixes (пирано, [1]бензопирано, диоксоло, оксазино, триазино, тетразоло, тиадиазоло, оксадиазоло, азепино…, built from the ring name), хроман, изохроман, тиохроман, сульфино, "…фосфиноксид"/"…фосфинсульфид"/"…арсанселенид" on any groups, salts of organic cations with "-олят" anions, "гидросульфат …", cage borate salts, and anions named with "оксидо" or "сульфонато". Names typed in Russian in these forms are read too, except salts.
- Spiro names are read with a component written without its final "e" ("spiro[…pyrrol-1,3′-indole]").

## 0.0.42 — 2026-12-15

- Drawings of several pieces that are named together (a complex with ferrocenyl ligands drawn with its irons apart, "zinc chloride—ethanol (1/1)") now get that name in the Name ↔ Structure and Analysis tabs, not "(no name found)" for each piece.

## 0.0.41 — 2026-12-15

- Cyclic sulfoximines with S=N in the ring ("6-fluoro-1-oxo-1-(propan-2-yl)-1λ⁶,2-benzothiazine").
- Iodine(III) in von Baeyer ring names ("11λ³-ioda-8-azatetracyclo[…]", cited first among replacement prefixes).
- Deuterium on side groups ("[methoxy(²H₁)methyl]benzene", "4-[(²H₃)methoxy]benzoic acid").
- Metal complexes whose ligands carry ferrocenyl groups ("chlorido[1-(ferrocenylmethyl)-3-methyl-1,3-dihydro-2*H*-imidazol-2-ylidene]gold(I)").
- A name that can only be made in the English order is shown in English in another language rather than left out.
- Russian: new word иода.
- Checked against the 28,791 compounds from published NMR spectra: 99.98 % named and read back (28,784); the 7 left are drawings with errors.

## 0.0.40 — 2026-12-15

- Ring O⁺ and Se⁺ cations: pyrylium and selenopyrylium salts ("4-methyl-2,6-diphenylpyran-1-ium", "…selenopyran-1-ium"), oxonium rings ("1-methyloxolan-1-ium"), and the dyes built on them.
- Cumulated =C=N– groups ("…[(2-carbamothioylhydrazinylidene)methylidene]…").
- Iminium dyes that also carry an azide (Si-rhodamine azides): the azide's N⁺ no longer counts as a second cation.
- Checked against the 28,791 compounds from published NMR spectra: 99.96 % named and read back (28,780).

## 0.0.39 — 2026-12-15

- Ring N⁻ anions whose group holds a ring cation ("3-(4-azido-2-oxido-1,2,5-oxadiazol-2-ium-3-yl)-1*H*-1,2,4-triazol-1-ide", and its energetic salts), and zwitterions in von Baeyer-named ring systems ("…-pentaen-6-ium-7-ide").
- Benziodazolones ("1-(acetyloxy)-2-methyl-1,2-dihydro-1λ³,2-benziodazol-3-one"), sulfenate esters and O–S–S–O compounds ("[(methylsulfanyl)oxy]methane", "1-[(ethoxydisulfanyl)oxy]ethane"), "(sulfinylamino)" and "(seleninylamino)" groups, and an NH₃⁺ on a ring N ("1-azaniumylpiperidine").
- Russian: benziodoxole and benziodazole names are now in Russian ("1-гидрокси-1λ³,2-бензиодоксол-3(1*H*)-он").
- Checked against the 28,791 compounds from published NMR spectra: 99.95 % named and read back (28,777).

## 0.0.38 — 2026-12-15

- The Analysis tab shows the IUPAC name, the trivial name and the salt name with their italic letters too.

## 0.0.37 — 2026-12-15

- Fixed: a name that starts with an italic letter ("*N*,*N*-…", "*tert*-…") came back entirely in italics when a CDX or CDXML file was opened again; now only those letters are italic.
- Fixed: prefixes that start with a heteroatom locant are put in alphabetical order by the group's own name ("3-(butylamino)-4-phenoxy-5-(*N*-phenylazepane-1-sulfonimidoyl)benzoic acid"); three names changed.
- New: spiro N⁺ salts with a von Baeyer component (binaphthyl azepinium salts), protonated hydrazines and hydrazones ("methyl(phenylamino)azanium chloride"), silylidene groups (C=SiH₂), sulfonimidoyl groups on a ring N ("*N*-phenylazepane-1-sulfonimidoyl"), and salts of phosphoric monoesters that keep one H ("sodium methyl hydrogen phosphate") are read back.
- Large molecules with many like groups are compared faster when a name is read back.
- Russian: new word силилиден.
- Checked against the 28,791 compounds from published NMR spectra: 99.9 % named and read back (28,769).

## 0.0.36 — 2026-12-15

- Italic letters are also found at the start of a line, when several names are shown one under another.

## 0.0.35 — 2026-12-15

- The other letters IUPAC prints in italics are italic too: heteroatom locants ("*N*,*N*-dimethylaniline", "*N*′-", "*S*-acid"), stereodescriptors ("(2*R*,3*S*)-", "(*E*)-"), "*tert*-", "*sec*-", "*cis*-", "*trans*-" (and "*трет*-", "*втор*-", "*цис*-", "*транс*-"), fusion letters ("pyrazolo[1,5-*a*]pyrimidine") and "*NNO*-azoxy".

## 0.0.34 — 2026-12-15

- The "H" of indicated hydrogen is set in italics in compound names ("2*H*-pyran", "quinolin-2(1*H*)-one"), in the Name ↔ Structure tab and in names inserted into the drawing; it stays italic in saved CDX/CDXML files and in PDF and SVG pictures.

## 0.0.33 — 2026-12-15

- Ring N⁻ anions of azoles ("1H-1,2,4-triazol-1-ide", "sodium 5-phenyl-2H-tetrazol-2-ide"), also beside a ring cation ("…-5-ium-4-ide").
- Ferrocenes with a group on each ring ("1-(1′-acetylferrocen-1-yl)ethan-1-one").
- Triple bonds in bridged and other von Baeyer ring names ("bicyclo[2.2.2]oct-7-yne", "…-hexaen-9-yne"); spiro systems whose spiro atom is an N⁺ shared by two named rings ("1,3-dihydrospiro[isoindole-2,1′-pyrrolidin]-2-ium bromide").
- Deuterium and tritium drawn on the parent chain or ring ("trichloro(²H₁)methane", "2-tridecyl(2-²H₁)oxirane").
- Thioic S-acids ("benzenecarbothioic S-acid"), oxo groups on ring selenium, silyl groups on ring silicon and germanium, and a metal salt drawn beside a neutral molecule ("zinc chloride—ethanol (1/1)").
- Fixed: a phenolate salt with a second OH elsewhere was called "hydrogen …-olate"; that OH is no acid hydrogen of the name. The two drawings of azulene (double bonds shifted) count as one compound when a name is read back, and boron difluoride dipyrromethene groups keep their "5H-4λ⁴,5λ⁴-" in prefixes.
- Russian: new words ид (for ring anions), тиовая and карботиовая S-кислота; salts of N⁻ and B⁻ anions are now named in Russian too ("5-фенил-2H-тетразол-2-ид натрия").
- Checked against the 28,791 compounds from published NMR spectra: 99.9 % named and read back.

## 0.0.32 — 2026-12-15

- Zwitterions with both charges on one ring: "1-methylpyridin-1-ium-3-carboxylate", "…-3-ium-5-olate" (sydnones); a zwitterion drawn in another charge-separated form gets the name of the form that has one, and such forms count as the same compound when a name is read back.
- Azoxy compounds ("4-(phenyl-NNO-azoxy)benzoic acid"), diazonium salts ("4-methylbenzene-1-diazonium chloride"), azanide and boranuide anions ("sodium bis(methanesulfonyl)azanide", "potassium trifluoro(phenyl)boranuide"), cage borates ("…-2,6,7-trioxa-1-boranuidabicyclo[2.2.2]octane") and boron difluoride chelates ("…-1,3,2-oxazaborinin-3-ium-2-uide").
- Metal complexes with carbene ligands drawn C=M ("chlorido(1,3-dimethyl-1,3-dihydro-2H-imidazol-2-ylidene)gold(I)") and with carbon groups bound by one bond ("chlorido(phenyl)mercury(II)"); a complex drawn beside another molecule is named as parts.
- Sulfate esters ("propyl hydrogen sulfate"), H-phosphonates ("propan-2-yl hydrogen phosphonate"), O⁻ on phosphorus and sulfur groups as "oxido", "phosphonato" and "sulfonato", triiodide salts, hydroxyazanium and alkoxyazanium salts.
- N,N-bis(sulfonyl)amines are named as sulfonamides ("N-(methanesulfonyl)methanesulfonamide"); also (phosphanyl)oxy groups, (sulfanyl)selanyl groups, azidoamino groups, sulfamoyl groups with N=C, and alkyl groups longer than 20 carbons.
- Russian: new words диазоний, азанид, борануид, борануида, уид, сульфонато, фосфонато, трииодид.
- Checked against the 28,791 compounds from published NMR spectra: 99.8 % named and read back.

## 0.0.31 — 2026-12-15

- Ring systems without a main group are chosen by IUPAC seniority (P-44.2): a ring with nitrogen first, then other heteroatoms, then more rings ("1-benzyl-5-iodo-4-propyl-1H-1,2,3-triazole").
- Porphyrins are named as porphyrins ("5,10,15,20-tetraphenyl-21H,23H-porphyrin").
- Branched silicon and germanium chains ("2,2-bis(trimethylsilyl)trisilane" and the like), Si–Ge bonds, silyl groups on nitrogen ("N-(trimethylsilyl)aniline") and silyloxy groups on nitrogen.
- Selenium(IV), tellurium(IV) and iodine(III) compounds: "trichloro(phenyl)-λ⁴-tellane", "dichloro(phenyl)-λ³-iodane" and their groups.
- Iminium salts ("[amino(ethylsulfanyl)methylidene]azanium bromide"), ring sulfonium salts ("1-pentylthiolan-1-ium iodide", "phenothiazin-5-ium chloride"), alkoxyphosphonium salts, thiolate salts (xanthates, dithiocarbamates).
- Phosphites ("triethyl phosphite"), iminophosphoranes ("N-(triethoxy-λ⁵-phosphanylidene)aniline"), P–Se esters, ring phosphorus groups joined through oxygen.
- Amidoximes, N-chloroamines, sulfonyl hydrazides, sulfilimines, sulfoxonium ylides, N-sulfonyl imines, esters of N-hydroxy rings, two amines on one carbon ("N-ethyl-N′-methylethane-1,1-diamine"), fused rings with N⁺ at a fusion atom ("quinolizin-5-ium").
- Hydrogen atoms drawn out are left out of the name; ions drawn with a neutral molecule are named as parts ("A—B (1/1)").
- Russian: salts of organic cations name the anion first and the cation in the genitive ("хлорид тетраметиламмония", "иодид 1-пентилтиолан-1-ия"), as for metal salts; new words: теллан, селан, иодан, иоданил, порфирин, азаний, фосфит, сульфинимидоил.
- Checked against the 28,791 compounds from published NMR spectra: 99.6 % named and read back.

## 0.0.30 — 2026-12-15

- Russian names write "дикоза-" for 22-carbon chains ("дикозан"); "докоза-" is still read.
- Phosphorus groups on nitrogen: phosphoramidates ("{[phenoxy(…)phosphoryl]amino}") and "[bis(diphenylphosphanyl)amino]".
- A group that starts with a multiplier is enclosed when multiplied or cited first: "bis(diphenylphosphanyl)", "(diphenylphosphanyl)(phenyl)".
- Compounds without carbon get their usual name as the name ("phosphoric acid").
- Checked against the 28,791 compounds from published NMR spectra: 99.1 % named and read back.

## 0.0.29 — 2026-12-15

- Amine oxides always get the functional class name, also when another group is the main one: "3-[(dimethylamino)methyl]phenol N-oxide" ("-N-оксид" in Russian).
- Arachidonic, eicosapentaenoic and docosahexaenoic acid are read as names but no longer given for a drawn structure, which gets its IUPAC name only.
- Hypervalent iodine rings: "1-hydroxy-1λ³,2-benziodoxol-3(1H)-one" and its relatives.
- Ring nitrogens joined by N=C ("[(4H-1,2,4-triazol-4-yl)imino]"), sulfoximines with a group on N ("[N-(trifluoroacetyl)methanesulfonimidoyl]"), borane adducts ("borane—methanamine (1/1)").
- Ferrocenes drawn with the ring charge on another carbon now count as the same structure when a name is checked.
- Checked against the 28,791 compounds from published NMR spectra: 99.0 % named and read back.

## 0.0.28 — 2026-12-15

- Name to Structure reads names typed in Russian. Older spellings are read too, though never written: "эйкозан", "генэйкозан", "фосфоний" for "фосфаний", "иодоний" for "иоданий".
- New usual names: arachidonic, eicosapentaenoic and docosahexaenoic acid (all Z), in every language.
- Amine oxides: "N,N-dimethyl-1-phenylmethanamine N-oxide", or "[dimethyl(oxido)azaniumyl]" as a group; in every language.
- Sulfenamides: "N-(phenylsulfanyl)acetamide", "{[(2-nitrophenyl)sulfanyl]amino}".
- Checked against the 28,791 compounds from published NMR spectra: 98.8 % named and read back.

## 0.0.27 — 2026-12-15

Structure to name, checked again against the compounds from published NMR spectra. The 29 drawn with impossible valences (neutral four-bonded boron or nitrogen, carbon with more than four bonds) are left out of the check and get no name on purpose. Of the other 28,791, 98.7 % now get a name that reads back to the same structure (98.1 % in 0.0.26).

- Ring cations can be groups: "(pyridin-1-ium-1-yl)", so zwitterions with a sulfonate and molecules with two cation rings are named; a cation ring is the parent before neutral groups, an anion before a cation.
- Named and read: guanidinium ions, sulfanium, iodanium and P–H phosphanium ions, quaternary ammonium groups next to an anion ("(trimethylazaniumyl)"), sulfinamides, amides on a ring nitrogen ("N-(morpholin-4-yl)…"), N-halogen compounds, phosphonic acids, their esters and salts, the "phosphono" prefix, phosphine and arsane sulfides and selenides, isoselenocyanates.
- Rings and chains of up to 60 atoms (before: rings up to 30, chains up to 20); spiro compounds whose components are bridged or fused systems with no fusion name, named with von Baeyer components.
- Reading: stereodescriptors with primed or lettered locants ("(7′R,8′aR)"), compound locants and long "ene" lists in spiro names.
- Neutral nitrogen with four bonds (unless one is to oxygen) now gives no name, as boron and carbon already did.
- The new name parts are translated in all eight languages.
- Still without a name: metal complexes, hypervalent iodine, boron complexes, dyes and other charged systems, branched silicon chains and some ring systems.

## 0.0.26 — 2026-12-15

Structure to name, checked against 28,820 compounds from published NMR spectra: 98 % now get a name that reads back to the same structure (about 94 % before).

- New classes named and read: sulfonate esters; protonated amines ("-aminium", "azaniumyl"), carboxylate, sulfonate and alkoxide anions ("-oate", "-olate"), zwitterions and N-oxides ("oxido"), with anions ranked before cations and cations before acids; guanidines, amidines ("-carboximidamide") and their prefixes; selenoureas; esters of phosphoric acid ("diethyl hydrogen phosphate") and their salts; phosphorus ylides and iminophosphoranes ("λ⁵-phosphanylidene"); peroxides and hydroperoxides; diazo compounds, isocyanides, nitrate esters, nitramines, nitrones, sulfoximines and thiosulfinates; silanols and molecules with several silicon centres.
- Rings: selenium and tellurium in rings with nitrogen ("benzoselenazole", "selenadiazole"); cyclic peroxides; spiro compounds whose components are fused systems; dispiro names with ″ locants are read; heterocyclic "-ylidene" groups, with added hydrogen where needed ("pyridin-4(1H)-ylidene").
- Prefixes: substituted sulfamoyl groups, sulfonyl hydrazides, N-hydroxy and N-alkoxy amino groups, oxime ethers, N-oxy rings, boronic acids, "carbamothioyl", "carbamimidoyl", "carbamimidamido".
- Fixed: a parent chosen without the main group (a "carboxy" or "sulfonyl…amino" name where an acid or sulfonamide name was due) now gives no name rather than a wrong one; "di-tert-butyl" had no hyphen; furan and pyran acyl groups were spelt with a final "e"; "piperazine-1,4-diium" lost its "e"; a few groups lost their brackets; ring numbers past 99 in very deeply nested names.
- Structures with impossible valences (carbon with more than four bonds, neutral boron with four) get no name.
- The new name parts are translated in all eight languages. Names of phosphoric esters are still given in English in the other languages.
- Still without a name: mostly metal complexes, hypervalent iodine, boron complexes, ring cations that carry other main groups, long silicon chains and some ring systems.

## 0.0.25 — 2026-12-15

- "citral" is drawn as the mixture it is, geranial and neral side by side; each is named on its own ("geranial", "neral").

## 0.0.24 — 2026-12-15

- Well-known compounds with a fixed double-bond geometry are drawn as that isomer from their name: maleic acid (Z) and fumaric acid (E), oleic and linoleic acid (Z), geraniol (E), retinol, retinal, retinoic acid and β-carotene (all E), tamoxifen (Z), cinnamic acid, cinnamaldehyde, anethole, capsaicin, curcumin and resveratrol (E). Before, "maleic acid" gave fumaric acid and "oleic acid" its E isomer.
- Their usual names go only with that isomer: a drawn Z cinnamic acid is named "(2Z)-3-phenylprop-2-enoic acid" without "(cinnamic acid)".

## 0.0.23 — 2026-12-14

- SMILES: "/" and "\\" around a double bond now decide how it is drawn, so an inserted (Z)-alkene is drawn cis and named Z. Before, the layout chose, and about a quarter of such double bonds came out the other way.

## 0.0.22 — 2026-12-14

- Ferrocenes drawn as Fe²⁺ with two cyclopentadienide rings are named: "ferrocenylmethanol", "1-ferrocenylethan-1-one", "ferrocenecarboxylic acid", "3-methylferrocene-1-carbaldehyde", also with several ferrocene units ("2-butyl-1,3-diferrocenylpropane-1,3-dione"); Name to Structure reads these names into that drawing.

## 0.0.21 — 2026-12-14

- Three rings fused in a row are named by fusion nomenclature when they have no name of their own: "9H-pyrimido[4,5-b]indole", "pyrazolo[1,5-a]quinoxaline", "7H-furo[3,2-g][1]benzopyran-7-one", "dibenzo[b,f]oxepine", "naphtho[2,3-b]thiophene", "[1]benzothieno[2,3-d]pyrimidine"; Name to Structure reads them.
- Of the compounds from published spectra, 84 % now get a name that reads back into the same structure.

## 0.0.20 — 2026-12-14

Structure to Name was tried on about 29,000 compounds from published spectra. Names Formula couldn't give, gave wrongly or couldn't read back were sorted by cause and fixed:

- Wrong names corrected: a group joined by a double bond (=CH–Ar) is "-ylidene", not "-yl" ("2-benzylidenecyclopentan-1-one"); more than ten like groups get their multiplier ("undecafluoro"); groups on one carbon are kept apart ("cyclohexyl(phenyl)methoxy"); hydrazines keep the groups on both nitrogens; S=N and P=N groups are no longer named as S or P groups.
- New classes: sulfonamides, sulfonic acids, thioamides, thiones, hydrazides, ureas and thioureas, carbamates, ring cations ("1-ethyl-3-methyl-1H-imidazol-3-ium") and their salts.
- Ring systems of two fused rings are named by fusion nomenclature ("pyrazolo[1,5-a]pyrimidine", "7H-pyrrolo[2,3-d]pyrimidine", "2,1,3-benzothiadiazole") when they have no name of their own; 2,6- and 2,7-naphthyridine are known.
- IUPAC forms: "phenoxy", "-sulfanylidene", "(hydroxyimino)", "pyridine-3-carbonyl", "N¹,N⁴-" for the nitrogens of diamines and diamides.
- Name to Structure reads all of these, stereodescriptors after the first word ("methyl (2S)-…"), "N,2-dimethyl…" and locants such as "6a".
- 79 % of the compounds now get a name that reads back into the same structure, up from 54 %.

## 0.0.19 — 2026-12-14

- Erasing a nitrogen, oxygen or other atom in a chain leaves a plain carbon: two bonds meeting, without "CH2" written.
- Clean Up takes away "CH3", "CH2" and "CH" written on carbons of the structure, so the chain is drawn as bonds only.
- Structure to Name names azides ("4-azidobenzoic acid") and says which nitrogen of a diamine carries a group: "N¹,N⁴-bis(3-aminopropyl)butane-1,4-diamine", "N¹-methyl-N²-phenylethane-1,2-diamine", where it wrote "N,N-" before.
- The Open and Save windows are in the computer's language, also when Formula's own language is set to another one.

## 0.0.18 — 2026-12-14

- NMR prediction: the increments behind the ¹H and ¹³C shifts are fitted to measured spectra from open-access articles (CC BY) instead of taken from textbook tables. On articles kept out of the fit, the mean error for ¹³C falls from 2.5 to 2.3 ppm; for ¹H it stays at 0.18 ppm.
- About 2,000 small molecules are new among the spectra the prediction has learnt from, now about 23,000 compounds. `NMR-DATA-SOURCES.txt` lists the added articles.

## 0.0.17 — 2026-12-14

- NMR prediction is more accurate. It has learnt from about 21,000 published compounds instead of 3,500. On articles kept out of the learning, the mean error is half of what it was for ¹H (0.18 instead of 0.36 ppm) and a third smaller for ¹³C (2.5 instead of 3.8 ppm).
- The largest gains are at very low and very high shifts: protons and carbons next to silicon, H-bonded OH and NH, carboxylic acids, C=S, C=Se, isothiocyanates, acylsilanes, quinones and CF3.
- OH and NH shifts follow the chosen solvent: an amide N–H is further downfield in DMSO-d₆ than in CDCl₃.
- The articles that the prediction has learnt from, with their authors and licences, are listed in `NMR-DATA-SOURCES.txt`, which comes with the program.

## 0.0.16 — 2026-12-13

- SD files open whether or not their structures have a title. Without one they were refused with "bad counts line", also when Formula had saved them.
- A CDXML or CML file that was cut off no longer closes Formula; it says that the file can't be read.
- Labels with a hot key (N3, SiH3, PH2, BH2, MgBr, Fmoc, H, D) keep their atoms in SMILES, Molfile, RXN, SD and CML files, where they became an unknown atom. Structure ▸ Expand Label draws the groups among them out.
- Fmoc counts in the formula and masses, also in labels such as NHFmoc, and is in File ▸ List Nicknames.
- CML files keep radicals, and labels such as R1.
- Help ▸ User Manual, Support and Privacy Policy open these pages in the web browser. The About box links to the last two.
- The Properties tab no longer lists three properties that Formula can't calculate (Henry's Law, CLogP and CMR).
- The licence texts of the libraries that Formula is built with come with the program, in `THIRD-PARTY-LICENSES.txt`.
- Mac: the Shortcuts Cheat Sheet no longer lists a shortcut that exists only on Windows.
- Mac App Store version: undocumented mouse pointers that came with the window library are replaced by Apple's public ones.

## 0.0.15 — 2026-12-13

- Compound names in German, French, Spanish and Brazilian Portuguese, as in Russian since 0.0.12: View ▸ Compound Names in This Language, or the same box in the Name ↔ Structure tab. "3-Methylbutansäure", "3-méthylbutanoate d’éthyle", "cloruro de hierro(III)", "ácido benzenossulfônico". Prefixes follow the alphabet of the language, which can change the numbering: 1-iodo-4-methylbenzene is "1-metil-4-yodobenceno" in Spanish. No native speaker has checked these names yet, and Formula says so when they are switched on.
- Compound names in Japanese and Korean, switched on in the same way: "3-メチルブタン酸エチル", "3-메틸뷰탄산 에틸", "硫酸銅(II)五水和物", "황산 구리(II) 오수화물". They write the sounds of the English names, so the prefixes keep the English order. No native speaker has checked them yet, and Formula says so when they are switched on.
- Compound names in Simplified Chinese: "3-甲基丁酸乙酯", "丁-2-醇", "五水合硫酸铜(II)", "四氨合铜(II)". The prefixes keep the English order here too. No native speaker has checked them yet, and Formula says so when they are switched on.
- PDF and EPS pictures show Chinese, Japanese and Korean text whatever the language of the interface. With the interface in English it was saved as question marks.
- The Russian names have been checked, so Formula no longer warns about them.
- Anionic complexes of molybdenum and tungsten are named "molybdate" and "tungstate".

## 0.0.14 — 2026-12-13

- Mac: closing a window in full screen no longer leaves a black or frozen screen. The window leaves full screen before it goes.
- Mac: File ▸ New with every window closed opens one window, not two.

## 0.0.13 — 2026-12-13

- Mac: the interface follows Apple's guidelines more closely.
  - The window follows the Mac's light or dark appearance, accent colour and system font. Formula ▸ Settings… (⌘,) can keep it light or dark, and has the language too. The page keeps the colours of the document.
  - "Do you want to save the changes?" is the Mac's own alert: it names the document, Return saves and Escape cancels. Cancel while quitting stops the questions for the other windows.
  - File ▸ Print… opens the Mac's print window, with paper size, orientation and scaling, instead of a PDF in another program.
  - The title bar shows the file's icon, and unsaved changes as a dot in the close button.
  - View ▸ Enter Full Screen (⌃⌘F).
- VoiceOver and other screen readers can read the tools, the pickers of shapes, arrows, colours, elements and templates, and what is in the drawing.
- A file that can't be opened or saved is reported in an alert, not only in the status bar.
- Explanations in grey are darker and no longer smaller than 11 pt.
- The English interface uses American spelling throughout (Color, Center, Gray).

## 0.0.12 — 2026-12-13

- Mac: groundwork for an App Store version, which has to run in Apple's sandbox. File ▸ Open Recent works there after a restart, also for a file that was renamed or moved, and the private macOS functions that came with the window library are no longer in the program. `installer/macos/app-store.entitlements` lists the permissions that version needs. `installer/macos/build-app-store.sh` makes its package.
- A file opened in one window no longer drops off Open Recent when another window opens or saves a file.
- Formula speaks German, Spanish, French, Brazilian Portuguese, Russian, Simplified Chinese, Japanese and Korean. It starts in English; View ▸ Language switches to another language and says so if no native speaker has checked the translation (the Russian one has been checked). View ▸ Switch to English UI, in English in every language, brings English back. The names of elements, templates and sugars are translated too. The names that Formula reads are still in English, and so is everything that leaves the program: reports, text put into drawings and saved spectra.
- Ready for more languages. Every text of the interface is in one list, `lang/formula.pot`, and a translation is one file beside it; `lang/README.md` explains how to make one.
- Chinese, Japanese and Korean use the computer's own fonts. On Linux they are offered if a font for them is installed, such as Noto Sans CJK.
- The single-letter hot keys also work with the Russian keyboard on.
- The Sequence panel is now called Biopolymer.
- Shapes are in one place, the Shape tab of the side panel: the kinds of shapes and the index of brackets have moved there from the toolbar. The Shapes and Brackets button opens the tab.
- Any colour can be picked: Colors ▸ Other… and the small wheel in the Shape tab open a window with a colour wheel, the hue, saturation and brightness, the red, green and blue values and the hex code. The Colors menu calls its colours by name only.
- The Name ↔ Structure tab has an Insert Name button, which adds the name as text under the structure. A salt is added under its own name instead of the names of its ions.
- CD₂Cl₂ is in the list of NMR solvents.
- Help ▸ NMR Shifts of Impurities links to the paper by Fulmer and others with the shifts of common impurities in deuterated solvents.
- Arrows with half a head have the same names whether straight or curved: upper or lower half head.
- Compound names in Russian. With the interface in Russian, View ▸ Compound Names in This Language, or the same box in the Name ↔ Structure tab, writes the names of drawn structures in Russian: "3-метилбутановая кислота", "этил-3-метилбутаноат", "хлорид железа(III)", and "кофеин" and other usual names. Prefixes follow the Russian alphabet, which can change the numbering: 3-ethyl-4-methylhexane is "3-метил-4-этилгексан". A name that can't be written in Russian stays English. Names are in English until this is switched on.
- Text in Russian, Greek and other alphabets is kept in CDX files, where it was saved as question marks. PDF and EPS pictures, and pictures copied to other programs, show it too.
- Benzene rings as groups are numbered by the alphabetical order of their prefixes when both directions are equally good: "3-hydroxy-5-phenylphenyl", not "5-hydroxy-3-phenylphenyl".
- Messages say "1 atom" and "2 atoms" instead of "1 atom(s)".

## 0.0.11 — 2026-12-11

- Salts and oxides by name, both ways. Typing "sodium nitrate", "vanadium (V) oxide", "vanadium pentoxide", "ferric chloride", "copper(II) sulfate pentahydrate" or "potassium dihydrogen phosphate" inserts the compound: a salt as its ions, an oxide or halide of a non-metal or of a metal in a high oxidation state as a molecule (O=V(=O)–O–V(=O)=O). This covers the oxides of every element that forms them, and the nitrates, nitrites, sulfates, sulfites, sulfides, halides, phosphates, borates, aluminates, carbonates and other salts of common acids with all metals and ammonium. A formula typed as text inserts the compound too. A drawing made of ions is named as one salt, and a drawn oxide or halide by its formula ("titanium(IV) oxide", "phosphorus pentachloride").
- Salts of organic acids and alcohols by name, both ways: "sodium benzoate", "calcium acetate", "disodium succinate", "potassium hydrogen phthalate", "sodium methoxide", "potassium tert-butoxide", "sodium phenolate". A drawn salt is named the same way, whether the metal is drawn as an ion or bonded to the oxygen.
- Predicted NMR spectra are drawn with real peak shapes: every line of a multiplet has a width, a broad O–H or N–H is low and wide, and areas follow the number of nuclei.
- The NMR tab has Save picture…, which saves the spectrum shown as a PNG, JPEG, TIFF, SVG, PDF or EPS file with its axis, shifts, nucleus, frequency and solvent.
- Mac: clicking Formula's Dock icon no longer opens a new document. It brings back a minimised window; File ▸ New opens a new one.
- Mac: Formula's icon in the Dock is now the same size as other apps' icons while the app is running.
- Shapes can be rotated. Dragging the round handle of a rectangle, rounded rectangle, ellipse or pair of brackets turned its corners but kept the shape upright, so it was resized instead; now the shape itself turns, as structures and lines do. The same goes for Rotate…, Rotate by and flipping. The selection box and its handles turn with a single selected shape, so a turned shape is resized along its own sides.
- The angle of rectangles and ellipses is read from and written to CDX and CDXML files the way the original stores it, and turned brackets are saved as two one-sided brackets. Turned shapes in existing files used to open upright.

## 0.0.10 — 2026-12-08

- Names for inorganic compounds, drawn or written as text: oxoacids (sulfuric, sulfurous, thionic, nitric, phosphoric, boric, halogen oxoacids and others), hydrides, oxides and halides. Formulae written as text are named too: acids ("H2SO4"), salts with the metal's charge where it varies ("FeCl3" → iron(III) chloride, "CuSO4·5H2O" → copper(II) sulfate pentahydrate), binary compounds ("N2O5" → dinitrogen pentaoxide) and alkanes ("C2H6" → ethane). A formula typed into the name box inserts the compound.
- ¹H NMR: protonated nitrogen (iminium, ammonium, pyridinium N–H, 8–15 ppm) and iminium C–H are predicted far downfield, as are H-bonded and acidic O–H: enols of 1,3-dicarbonyls (15.5 ppm), phenols with an ortho carbonyl, imine or nitro group (10.6–13.2 ppm), sulfonic and phosphoric acids, and oximes.
- Text is edited where it stands, in its dashed box on the canvas, in its own font, size, sub- and superscripts and alignment (no separate editing window). Click outside, press Esc or ⌘Enter to finish.
- A structure inserted from the name box, SMILES, templates or a file goes beside what is already drawn instead of on top of it.
- Mac: Formula appears in Finder's Open With for ChemDraw (CDX, CDXML, CTP), Molfile, SDfile, RXN, CML and SMILES files, and opens files chosen there or dropped on its Dock icon. ChemDraw stays the default app until you choose Formula with "Always Open With".
- Lines as shapes: the Shape tool's first button draws a straight line (Shift: 15° steps). A selected line has a handle at each end to move it.
- Selected shapes have handles at the middle of each side as well as at the corners, so they can be stretched in one direction; a corner resizes freely, and Shift keeps the proportions. A selection that includes structures, arrows or text still scales as a whole.
- A Shape tab in the side panel sets the colour, line width, line type (solid, long dashes, short dashes, long and short dashes, dotted) and line ends (straight or rounded) of the selected shapes and of new ones, and has Bring to Front and Send to Back. These are kept in CDX and CDXML files; ChemDraw shows any dashed type as dashed. Plain lines in ChemDraw files open as line shapes.
- The Mac app icon follows Apple's rules for macOS 26 icons: it is an Icon Composer file with a square, unmasked background and the azulene drawing as a vector layer, so macOS gives it its rounded shape, Liquid Glass and the dark, clear and tinted looks. Older macOS versions get an icon generated from the same file.

## 0.0.9 — 2026-12-02

- Names for open chains of silicon, germanium, tin and lead atoms, joined directly or through oxygen, sulfur, selenium or tellurium (siloxanes among them), both as parent compounds and as substituent groups. Cyclic siloxanes are named too.
- Names for disulfides, diselenides and ditellurides, and for selenoxides and selenones.
- Sulfoxides and sulfones are named with the 2013 prefixes formed from the acid name. The older form is still read in the Name ▸ Structure box.
- Rings with two kinds of heteroatoms cite their locants in the order the 2013 rules require.
- Heterocycles and benzo-fused heterocycles are named with their IUPAC 2013 preferred names, with locants in azole names and the 2013 names for saturated oxygen and sulfur rings. The older names are still read in the Name ▸ Structure box.
- Spiro systems of three or more rings joined only through spiro atoms are named with dispiro and trispiro descriptors, and spiro systems with a fused or bridged component are named from the names of their components. These names are read in the Name ▸ Structure box too.
- Metal complexes with one d-block metal are named by IUPAC additive nomenclature, with the κ convention for ligands bound through several atoms and the metal's oxidation number, and these names are read in the Name ▸ Structure box.
- Rings and chains bonded to a metal through several neighbouring carbons are named with the hapto symbol η: cyclopentadienyl, arene, alkene, diene and allyl ligands, also with groups on them. Such complexes are given the charge of an ion rather than an oxidation number, as is usual for organometallic compounds; the trivial name is shown where there is one. Draw a bond from the metal to each bound carbon; the ring or chain may keep its double bonds or be drawn with single bonds. These names are read in the Name ▸ Structure box too.
- Text: underline, subscript and superscript for selected characters (or whole captions), and left, centred, right or justified lines. The text settings appear in the toolbar whenever text is selected or edited, and show the size and style of that text.
- The dashed frame around selected text now fits the text.
- A nitrogen (or other donor atom) bonded to a metal, as in a chelate or a pyridine complex, is no longer given an extra hydrogen: the bond to the metal counts as a donor bond, drawn as a plain or dashed line.
- Object ▸ Group (⌘G) and Ungroup (⇧⌘G): grouped objects are selected and moved together. Groups are kept in CDX and CDXML files, and groups in files from other programs are read.
- On a Mac the menus are in the menu bar at the top of the screen, as in other Mac programs. About and Quit are in the Formula menu there.
- Arrow keys move the selection by 1 pt, or 10 pt with Shift.
- Structure ▸ Atom Label Size, and a box in the toolbar, change the label size of the selected atoms.
- The colour squares have left the toolbar (all colours are in the Colors menu), so tool options no longer overlap them; in a narrow window the options move to a second toolbar row.
- Branched groups follow the 2013 rules: the chain runs through the atom that carries the group, so "propan-2-yl", "butan-2-yl" and "2-methylpropyl" replace "isopropyl", "sec-butyl" and "isobutyl". "tert-butyl" is kept, as the rules allow. The older names are still read.
- Names: phosphines keep the traditional names "phosphine" and "phosphine oxide". Here Formula departs from the 2013 IUPAC recommendations, which prefer "phosphane" and λ⁵-phosphanone names and keep "phosphine" for general use only.

## 0.0.8 — 2026-11-25

Source package: `dist/Formula-0.0.8-source.zip` (see `BUILD.md`).

- Linux: windows carry the app ID, so the desktop shows Formula's icon under Wayland: the Flatpak's ID inside a Flatpak, "formula" otherwise.
- Linux: settings, recent files and recovery copies go to `$XDG_CONFIG_HOME/formula` when that is set (needed for the Flatpak), `~/.config/formula` otherwise.
- File ▸ Open and Open Recent put the file in a new window when the current window already has a document. Only an empty, untouched window is reused.
- Unsaved documents are numbered across windows: Untitled_1, Untitled_2…, in the window title and as the suggested name when saving.
- Mac: the menu bar has a Window menu (Minimize, Zoom, Bring All to Front, then the open windows). The Dock icon's menu lists Formula's open windows by name.
- New: Flatpak packaging in `installer/flatpak`.

## 0.0.7 — 2026-11-25 (updated build)

Source package: `dist/Formula-0.0.7-source.zip` (see `BUILD.md`), rebuilt with the window changes below.

- New windows are opened by the running program instead of starting a second copy, so the Mac Dock shows one Formula icon however many windows are open.
  - Closing the first window keeps the others open, and the program ends when the last window closes.
  - File ▸ Quit closes every window, asking about unsaved changes in each.
- Mac: closing the last window no longer ends the program, as with other Mac programs. The menu bar and Dock icon stay, a click on the Dock icon opens a new window, and Quit (⌘Q) ends it. Windows and Linux still end with the last window.

## 0.0.7 — 2026-11-24 (first build)

- File ▸ New, New from Stationery, the New button and ⌘N / Ctrl+N open the new document in a new window. The drawing you were working on stays open in its own window, saved or not, and an unchanged window gets a new one too.
  - Any number of windows can be open at once.
  - Each window keeps its own recovery copy. After a crash, only the drawings of windows that are no longer running are offered back.

- Templates: norbornane, the new norbornene and adamantane are drawn in perspective, traced from the person's drawings. A bond that passes behind another is broken where they cross. At a sharp corner the inner line of a ring double bond stops short instead of running past it.

- Names: the systematic (IUPAC) name is always given. A well-known compound shows both names, "2-(acetyloxy)benzoic acid (aspirin)", with separate *IUPAC name* and *Trivial name* rows in Analysis.
- Esters and saturated rings:
  - with several esters, the one with the smallest alcohol part is named as the ester and the rest become prefixes;
  - a fully saturated ring system is written "hexahydro" without locants.
- Bridged, caged and spiro ring systems are named and read back:
  - von Baeyer names: bicyclo[2.2.1]heptane, tricyclo[3.3.1.1³,⁷]decane (adamantane), pentacyclo[4.2.0.0²,⁵.0³,⁸.0⁴,⁷]octane (cubane);
  - with heteroatoms: 8-methyl-8-azabicyclo[3.2.1]octan-3-ol (tropine), 1,4-diazabicyclo[2.2.2]octane, the penicillin and scopolamine cores;
  - with ring double bonds: 2,6,6-trimethylbicyclo[3.1.1]hept-2-ene (α-pinene), 1,8-diazabicyclo[5.4.0]undec-7-ene (DBU);
  - spiro compounds: spiro[4.5]decane, 1-oxa-8-azaspiro[4.5]decane.
  The Name ▸ Structure box reads these names too, written with superscripts or as `1(3,7)`, `1^3,7` or `1~3,7~`.
- More named ring systems:
  - small rings: oxirane, aziridine, oxetane, azetidine;
  - seven-membered rings: azepane, azepin-2-one (caprolactam), 1,4-diazepane;
  - fused systems: benzodiazepine, naphthyridines, pteridine, benzodioxole, azulene;
  - three rings: anthracene, phenanthrene, acridine, xanthene, phenothiazine, phenoxazine, phenazine, carbazole, fluorene, dibenzofuran;
  - four rings: the steroid skeleton (cyclopenta[a]phenanthrene, numbered as steroids are), pyrene, chrysene, tetracene.
  Hydro prefixes go past ten ("tetradecahydro").
- Rotate 180° (⇧⌘H / ⇧⌘V, Ctrl+Shift+H/V) on part of a structure: a selected part joined to the rest by one bond turns 180° about that bond's axis. Wedges and hashes swap, so the stereochemistry is kept. A whole structure turns as before.
- Charge signs and isotope numbers can be moved with the selection tools: drag the +, − or mass number off a bond. Double-click it to put it back. The position is kept in .cdxml files and when scaling.
- Ring tools: press and hold on empty space, an atom or a bond and a preview ring follows the mouse; releasing adds it.
  - On an atom, the ring turns around the atom to face the mouse. Pulled further than the ring is wide, it hangs from the atom by a new bond (a phenyl group).
  - On a bond, it goes on the mouse's side.
  - Works for every ring size, and a plain click works as before.
- Sequence: DNA and RNA can be drawn as HELM monomers (Draw as Monomers). Sugars (R ribose or dR deoxyribose) are heptagons, phosphates (P) are diamonds and bases are trapezoids. The formula is the strand's, and the drawing saves in ChemDraw's monomer format.

## 0.0.6 — 2026-11-23

Source package: `dist/Formula-0.0.6-source.zip` (see `BUILD.md`).

- Windows and Linux show key combinations as they are typed there: Ctrl, Alt and Shift instead of the Mac symbols ⌘ ⌥ ⇧ (Rotate… is Ctrl+R, Clean Up is Ctrl+Shift+K), in menus, tooltips, the shortcuts list and Help. The Mac version keeps its symbols.

- Scaling keeps proportions:
  - Object ▸ Scale… (⌘K / Ctrl+K) and the new corner squares of the selection box (drag to scale about the opposite corner) change bond lengths, bond line widths, wedges, hashes, double-bond gaps, atom labels and caption text together;
  - only the selected structures change, the rest of the drawing keeps the document style;
  - the size is saved: .cdxml files keep it exactly, and in .cdx/.cdxml the labels are written at their scaled font size, so ChemDraw shows them that size too;
  - a structure that ChemDraw scaled (labels all larger or smaller than the document's) opens at that size.
- Linux: Copy now puts a picture (PNG, about 300 dpi) on the clipboard, so LibreOffice and other programs paste a picture instead of SMILES text. It works under X11 and Wayland; pasting it back into Formula gives the structure again.

- ¹H and ¹³C predictions are corrected with measured shifts from the person's report of published spectra (3,656 compounds from 308 open-access articles; 3,462 could be matched peak by peak, giving 70,000 measured shifts):
  - each atom's surroundings out to 2–3 bonds are looked up, and the median difference between measured and predicted shifts for those surroundings is applied, scaled down when few compounds support it and capped (0.5 ppm ¹H, 3 ppm ¹³C);
  - tested on articles kept out of the database, the mean error fell from 0.19 to 0.17 ppm (¹H) and from 2.15 to 2.05 ppm (¹³C);
  - using the measured values outright made predictions for unseen compounds worse, so they're applied as corrections;
  - corrected peaks are marked ✓ in the NMR tab, with the number of compounds behind them;
  - the database (`assets/nmr_shifts.bin`, 280 KB) is rebuilt from the report by the `build_nmr_db` test, and more reports can be added the same way.

## 0.0.5 — 2026-11-21

Source package for building it yourself: `Formula-0.0.5-source.zip` (see `BUILD.md`): Mac (Intel + Apple silicon, one universal app) and Windows (64-bit x64 or 32-bit x86).

- Templates: a new "D-Amino Acids" tab with the 20 D forms (mirror images of the L forms, R/S checked; glycine has none).
- Sequence panel, protein:
  - Lower-case letters are D-amino acids ("GfwK" = Gly-D-Phe-D-Trp-Lys) in both drawings.
  - "Cyclic (head to tail)" draws cyclic peptides; the formula and mass leave out the water.
  - Draw Structure draws D residues with the opposite wedge (cyclo(RGDfV): C₂₆H₃₈N₈O₇).
  - New "Draw as Monomers (HELM)" draws the chain as amino-acid circles like ChemDraw's HELM editor: D residues as dA, dF…; a linear chain gets H-/-OH caps and wraps in rows of ten; a cyclic peptide is drawn as a ring.
  - Saved .cdxml/.cdx files carry ChemDraw's monomer tags, so Formula reads them back. Whether ChemDraw accepts monomers made in Formula is not yet confirmed.

- Structures made from SMILES (templates, Name → Structure, opened SMILES files) no longer draw a chain atom between two bonds in one straight line. Cysteine's CH₂ had been hidden, so C–CH₂–S looked like one long C–S bond; the same happened in asparagine, aspartic acid, glutamine, methionine and other amino acids. Such atoms now get the usual 120° zig-zag.

- Biopolymers drawn in ChemDraw's HELM editor now open in .cdxml and .cdx files, looking as they do in ChemDraw:
  - each monomer is a coloured shape with its code: amino acids as circles (natural and unnatural, e.g. MeAla, 2Nal, Sbile), sugars as heptagons (R, dR), phosphates as diamonds, bases as trapezoids (including modified ones such as 2imen2A or tp5U);
  - colours follow the natural analog; long codes are shrunk to fit;
  - codes are never mistaken for elements (I is isoleucine, not iodine), and the hidden side-chain caps stay hidden.
- Formula, masses and m/z of a sequence come from its monomers' formulas: H-ARIWYMQU-OH is C₄₈H₇₁N₁₃O₁₁SSe. Ambiguity codes (B, J, X, Z) have no formula and are left out.
- All of ChemDraw's monomer data (names, attachment structures, tags) is kept and saved back unchanged.
- Fixed a crash in the isotope pattern for compounds containing selenium.

- Arrows are read and written exactly as ChemDraw stores them, checked against an arrow sheet saved by ChemDraw as CDXML and CDX:
  - head sizes: small 1000, medium 1500, large 2250, doubled for bold arrows, 800 on curved arrows;
  - half heads: a straight half-right head stores a negative size;
  - hollow and retrosynthetic (double-line) arrows with their shaft spacing; dashed and bold lines; "no-go" cross and slashes;
  - balanced and unbalanced equilibrium (EquilibriumRatio);
  - curved arrows by their real angle and side (ChemDraw's negative angle bends up), with the circle's centre;
  - rotation arrows as ChemDraw's elliptical arcs, in the right direction.
- .cdx files: the binary arrow object was being looked for under the wrong tag (0x8027 instead of 0x8021). ChemDraw's arrows in .cdx now open with their full style instead of as plain arrows, and Formula's .cdx files store every arrow kind for ChemDraw to read.
- Old line graphics that ChemDraw keeps behind each arrow ("superseded") are dropped on reading instead of being saved back.
- Formula no longer needs its private "FormulaArrowStyle" note. Files from earlier versions that have it still open as before.

## 0.0.4 — 2026-11-19

Windows installer: `Formula-Setup-0.0.4.exe`. Mac: build `Formula-0.0.4.dmg` on a Mac with
`installer/macos/build-on-mac.command` (see `installer/macos/README.md`).

- Systematic names now cover:
  - heterocycles and fused ring systems, about 60 with their IUPAC numbering: pyridine, thiazole, piperazine, furan, indole, benzo[d]thiazole, quinoline, chromene, imidazo[1,2-a]pyrazine, purine, the BODIPY core and others;
  - "dihydro" prefixes and indicated or added hydrogen ("2H-chromen-3(4H)-one", "imidazo[1,2-a]pyrazin-3(7H)-one");
  - R/S for wedged stereocentres and E/Z for double bonds, by the Cahn–Ingold–Prelog rules;
  - phosphonium and ammonium ions, phosphines and phosphine oxides, phosphoryl, triazenyl and sulfinyl groups.
  Names are read back too, so these names can be typed in Name → Structure.
- "P(Ph)3" / "PPh3" labels are understood (triphenylphosphine; with a + charge, triphenylphosphonium).
- Charges now show up in ChemDraw: .cdx and .cdxml files also hold ChemDraw's linked "+" / "−" charge symbols, and a charge on a group label (such as P(Ph)3⁺) is stored on the group's hidden structure, where ChemDraw looks for it. Reading ChemDraw's files no longer shows these symbols twice.
- Names follow ChemDraw's conventions where they differ: "(furan-2-ylmethyl)", "chroman-3-one" and "indoline" for the saturated rings, and E/Z inside a triazenyl or diazenyl group. All seven structures in the naming test file now get exactly ChemDraw's names. These are general rules, not stored names: they also name new structures such as "chroman-4-one", "indolin-2-one", "isochromane" and "4-(thiophen-2-ylmethyl)benzoic acid".
- Prefixes with indicated hydrogen sort by their letters: "2-amino-3-(1H-indol-3-yl)propanoic acid", not "3-(1H-indol-3-yl)-2-amino…".
- The 21 built-in styles (File ▸ Apply Document Settings from) now use the original's own
  numbers, read from its Document Settings pages: bond length, line, bold and margin widths,
  hash spacing, double-bond spacing, label and caption sizes. For example, New Document has
  30 pt bonds with 12 % spacing, Dark Mode has ACS-sized bonds, and Nature has 6 pt text.
- Captions can use a different font from the atom labels. New Document, New Slide, Adv. Synth.
  Catal., J. Het. Chem and others use Times New Roman for captions, as the original does.
  Fonts are saved to and read from .cdx / .cdxml, so ChemDraw shows the same fonts.
- NMR prediction: Structure ▸ Predict ¹H-NMR Shifts / Predict ¹³C-NMR Shifts, or the NMR tab.
  - Works offline from the standard additive increment rules: Shoolery/Pretsch for C–H, benzene ortho/meta/para increments, Pascual–Meier–Simon for alkenes, Grant–Paul for sp³ carbons, and base values for heteroaromatics and carbonyl groups.
  - Equivalent atoms share one peak.
  - ¹H peaks get multiplicities (s, d, t, q, dd, dq, sept, m…) and J values; alkene cis/trans couplings follow the drawing.
  - Shows a stick spectrum (300–800 MHz) with the solvent's residual peak, a peak table, and the shifts written next to the atoms. Hovering a peak marks its atoms.
  - Copy or paste the peak list in the usual journal format, e.g. "¹H NMR (predicted, 400 MHz, CDCl₃) δ 4.10 (q, J = 7.0 Hz, 2H), …".
  - In CD₃OD and D₂O the OH/NH protons are left out.
  - Typical error is about ±0.3 ppm for ¹H and ±5 ppm for ¹³C.
- ¹⁵N NMR prediction for nitrogens marked as ¹⁵N (Isotope menu or a typed "15N" label). The ¹⁵N button in the NMR tab and Structure ▸ Predict ¹⁵N-NMR Shifts appear only when such a nitrogen is drawn.
  - Shifts are from liquid NH₃ (CH₃NO₂ scale = −380.5), proton-decoupled. Coupling to ³¹P is shown (phosphorane 38.9 Hz, P=N about 30 Hz), plus coupling to labelled ¹³C/¹⁵N neighbours.
  - The person's measured values are used where they exist: primary/secondary amide 110.5/119.1, alkyl azide Nα/Nγ 70.6/211.8, aryl azide Nβ/Nγ 239/238, acyltriazene 464.5/220.5, aza-ylide P=N 103, anilinic NH 65, phosphorane N 170, N₂ 310.
  - Literature values for the rest: amines, anilines, ammonium, other amides, carbamates, ureas, imides, sulfonamides, pyridine/pyrrole/azoles, nitriles, nitro, imines, oximes, azo compounds.
  - The aryl-azide Nα uses the literature 92 ppm rather than the 398.5 inferred from HMBC, which is likely a folded signal.
- ¹H prediction tuned to the measured spectra in the person's supplementary information (¹⁵N-labelled amides, phosphines, phosphine oxides, phosphonium salts):
  - Amide N–H:
    - a secondary amide NH couples to its N–CH (t, J ≈ 5.8 Hz), and the N–CH₂ becomes an apparent quartet;
    - a primary amide gives two NH signals, and the one hydrogen-bonded to an ortho acceptor (P=O, ester, NO₂, OR) moves far downfield (2-(diphenylphosphoryl)benzamide: 8.69 / 5.67);
    - a phosphonium or ammonium salt moves amide NH about 2.3 ppm downfield (8.7–9.6 ppm, as measured).
  - Partial enrichment: the new "Isotope enrichment" setting in the NMR tab gives separate peaks for the labelled and unlabelled molecules. At 50 % ¹⁵N an N–H is "δ 8.69 (d, J = 90.0 Hz, 0.5H), 8.69 (s, 0.5H)", as the document reports it.
  - ¹J(¹⁵N,H): 90 / 87 Hz for primary amides, 92 Hz for secondary amides, 85 Hz for arylamines, 75 Hz for alkylamines, 97 Hz for pyrrole-type NH. Carbons next to ¹⁵N follow the same enrichment split.
  - P–H on aryl rings: ³J ≈ 4 Hz next to P(III), 13.5 Hz next to P=O and 12.5 Hz next to P⁺; ⁴J (meta H) 3.5–3.7 Hz.
  - Arylamine NH 3.8 ppm. In D₂O and CD₃OD all OH/NH/SH protons and their couplings drop out.
- ³¹P: aza-ylides (P=N) about +9.5 ppm and P=C ylides about +20 ppm.
- NMR prediction now works for structures without carbon, e.g. PF₅, PF₆⁻, BF₄⁻ and SF₆, drawn with bonds or typed as one label ("PF6" with a − charge):
  - PF₅: ³¹P −80 (sextet, J(P,F) = 938 Hz), ¹⁹F −71.5 (d);
  - PF₆⁻: ³¹P −144 (septet, 711 Hz), ¹⁹F −72 (d);
  - five- and six-coordinate phosphorus (phosphoranes, PCl₅, PCl₆⁻) have their own shifts;
  - PF₆⁻, AsF₆⁻, SbF₆⁻ and SiF₆²⁻ no longer get a valence warning.
- Isotope labels for showing enrichment (¹³C, ¹⁴C, ¹⁵N, ¹⁷O, ¹⁸O, ²H, ³H, ¹⁸F, ³²P, ³⁵S, ¹²⁵I…):
  - three ways to set them: right-click an atom ▸ Isotope; Structure ▸ Isotope for the selected atoms; or type the mass number in a label ("13C", "15NH2", "18OH");
  - D and T are understood in labels such as CD₃ and OD;
  - the label shows the mass number as a superscript, and files keep it (CDX, CDXML, Molfile, SMILES, CML);
  - formula, exact mass, molecular weight, m/z and the isotope pattern use the isotope's mass (e.g. C₇¹³C₂H₈D₃¹⁵NO₂); elemental analysis counts it with its element;
  - NMR prediction:
    - ¹³C-labelled carbons are marked and stand out in the plot, with ¹J(C,H) in ¹H and ¹³C–¹³C / ¹³C–¹⁵N splitting;
    - deuterium removes its protons from ¹H and splits the carbon (CD₃: septet, J ≈ 19.5 Hz);
    - ¹⁵N–H shows as a doublet (J ≈ 90 Hz).
  - The right-click menu also offers Charge +1 / −1 and Edit Label.
- ¹⁹F and ³¹P NMR prediction (NMR tab, or Structure ▸ Predict ¹⁹F-NMR / ³¹P-NMR Shifts).
  - ¹⁹F, from CFCl₃:
    - aryl fluorides with ortho/meta/para substituent increments;
    - CF₃ by what it sits on (aryl −63, C=O −76.5, O −58, S, perfluoroalkyl);
    - CF₂, CHF₂, CH₂F, CHF, acyl and sulfonyl fluorides, BF₄⁻, PF₆⁻;
    - H–F and P–F couplings (e.g. 1-fluorohexane tt, J = 47, 22 Hz).
  - ³¹P{¹H}, from 85% H₃PO₄:
    - phosphines by Grim's group contributions (PPh₃ −6, PMe₃ −62);
    - phosphites, aminophosphines, phosphine oxides (Ph₃PO +29) and phosphinates;
    - phosphonium salts, phosphonates, phosphates, P=S compounds and PF₆⁻ (septet).
  - Phosphorus couplings in ¹H and ¹³C: P–CH₃ doublets, J(P,C) for carbons up to three bonds away, and P–H.
- Structures opened from SMILES, Molfile and other formats without page coordinates are placed on the first page.
- Page size in Document settings:
  - choose the paper (Letter, A4 or a typed size), portrait or landscape, and the margins;
  - the panel shows the drawing area per page (in cm and in bond lengths), the size of the current drawing, how much of the page it takes and how many of that size fit on a page;
  - the canvas shows the page in white on grey, with dashed lines where a drawing runs onto further pages;
  - each built-in style brings the original's page (e.g. J. Mol. Mod. 1 Column is 8.5 cm wide, New A4 Document is A4, Wiley is A4 landscape);
  - View ▸ Show Page turns the page off, and Show Document fits all pages in view;
  - files are saved with the page's size and read back with it.
- New setting "Hide implicit hydrogens" (on in I Draw Styles); Phytomedicine has bold labels.
- Hot keys now match the original's cheat sheet:
  - at a chain end, "2" makes a carbonyl and the chain goes on;
  - "4" and "5" put the wedge or hash to the side and continue the chain;
  - "k" makes the atom a sulfonyl S;
  - rings move the hotspot to the far ring atom;
  - "0" on a chain atom goes straight out;
  - "j" / "J" add a cyclohexane chair, and bond "9" / "0" fuse one.
  - Bond keys: "H" is an even hashed bond (new bond type, read and written as ChemDraw's "Hash"), "B" a bold double bond, "D" a double bond with one dashed line.
- The eraser removes an atom's + / − charge (or radical) first; erase again to remove the atom. Clicking the charge sign itself works too.

- Name ↔ structure, offline:
  - The built-in list has grown to about 330 compounds: drugs and alkaloids (atropine, morphine, quinine…), vitamins (retinol, ascorbic acid…), hormones, amino acids, sugars, nucleobases, natural products and common reagents.
  - Systematic (IUPAC) names are now read for chains, single rings and benzene with the common groups: for example "3-(4-chlorophenyl)-2-methylpropanoic acid", "ethyl 3-methylbutanoate", "N,N-dimethylaniline" and "cyclohex-2-en-1-one".
  - Drawn structures that aren't in the list get a systematic name: for example "N-(1-(4-chlorophenyl)ethyl)-3-methylbutanamide".

- Windows: editable objects in LibreOffice Writer, Calc, Impress and Draw (all four checked).
  LibreOffice pastes a picture whenever the copy includes one, but Word needs the picture to
  paste an object, so there are two copies:
  - Edit ▸ Copy for LibreOffice (Ctrl+Shift+C): only the object;
  - the normal Copy, for Word, PowerPoint, Excel and programs that only take pictures;
  - Edit ▸ Copy for LibreOffice by Default (remembered) swaps the two keys;
  - LibreOffice's Paste Special ▸ Formula Structure also gives the object after a normal Copy.
- Windows: closing Formula after editing an object now first stores the changes exactly as
  Save does, while the window is still open. If the document doesn't collect them at once
  (LibreOffice, while still busy redrawing), it is asked again, up to three times.
- Windows: objects pasted into LibreOffice keep the drawing's proportions. Before, they got a
  5 × 5 cm frame and the drawing was squeezed into it. The object now also offers its
  picture as an old-style Windows metafile, which LibreOffice reads the size from.
- Windows: edits made by double-clicking an object in LibreOffice are now kept. LibreOffice
  doesn't collect the data when asked, so Formula writes it into the object's own storage and
  sends the final picture that LibreOffice waits for.
- Windows: Copy also offers a bitmap for programs that can't hold objects (WordCraft,
  DeckCraft, image editors). It doesn't offer a PNG, because with one Word pastes a picture
  instead of the object.
- Windows: when another program starts Formula only to read an object, no window flashes up.
  The window appears when the document asks to edit the object.

## 0.0.3 — 2026-11-15

- Windows: editing a structure object in Word now works end to end. Closing Formula puts the
  edited structure and picture back into the document, and Word removes the diagonal-line
  shading. (Formula had called Word back from the wrong thread, and Windows refused the calls.)

## 0.0.2 — 2026-11-14

- Mac disk image (.dmg) and Windows installer (.exe); new azulene app icon.
- Windows: structures paste into Word as embedded objects. Double-click one to edit it in
  Formula; closing Formula puts the changes back. Insert ▸ Object lists "Formula Structure".
- Analysis: predicted mass spectrum. Shows the ion ([M+H]⁺ for neutral molecules, the
  molecule's own charge for cations and anions), its monoisotopic m/z and the isotope peaks,
  drawn as a chart; the peak list can be copied.
- New drawings use the ACS Document 1996 style. Triple bonds are narrower than the atom
  letters, and radical dots sit clear of the bonds.
- Written-out atoms (CH3, NH2, PH2…) update their hydrogen count when bonds are added or removed.
- Cumulated double bonds (allenes, azides) are centred; the green hot-key dot can be cleared.
- 56 arrow styles; the template button opens the template window directly; sugar templates
  (Fischer, Haworth, chair) redrawn in a textbook style.
- Fonts: Arial and Times New Roman on Windows as well as macOS.

## 0.0.1

- First version: drawing tools, rings, chains, arrows, shapes and text; formula, masses,
  isotope pattern, elemental analysis and properties; CDX/CDXML, Molfile, SDfile, RXN, CML,
  SMILES and FASTA files; PDF, EPS, SVG and picture export; copy and paste with Word.
