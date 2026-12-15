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
  The Name ▸ Structure box reads these names too, written with superscripts or as "1(3,7)", "1^3,7" or "1~3,7~".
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
