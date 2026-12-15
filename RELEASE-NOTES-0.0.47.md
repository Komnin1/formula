Formula is a free desktop editor for chemical structures and reactions, for macOS, Windows and Linux. Draw molecules for papers and reports, check formulas and masses, predict NMR spectra and exchange files in CDX/CDXML, Molfile and SMILES, all offline.

## Download

| Your computer | File |
|---|---|
| Mac (Apple silicon or Intel, macOS 11+) | `Formula-0.0.47.dmg` |
| Windows 10/11, 64-bit (almost all PCs) | `Formula-Setup-0.0.47.exe` |
| Windows, 32-bit | `Formula-Setup-0.0.47-x86.exe` |
| Linux x86-64 (Debian 12+, Ubuntu 22.04+) | `formula_0.0.47_amd64.deb` |
| Linux ARM64 / aarch64 (e.g. Raspberry Pi 4/5) | `formula_0.0.47_arm64.deb` |

## Install

- **Mac:** open the .dmg and drag Formula to Applications. The app isn't signed with a paid Apple Developer ID, so the first time, right-click Formula in Applications → **Open** → **Open**. If macOS still refuses, go to System Settings → Privacy & Security → **Open Anyway**.
- **Windows:** run the installer. Windows SmartScreen may warn about an unknown publisher; click **More info → Run anyway**.
- **Linux:** `sudo apt install ./formula_0.0.47_amd64.deb` (or the `arm64` file). Formula then appears in your applications menu.

## What Formula can do

- **Drawing:** all common bond types, rings, chains, 56 arrow styles (reaction, equilibrium, retrosynthetic, curved electron-pushing), shapes, brackets and text; templates for amino acids, sugars, nucleotides, aromatics, conformers and bridged rings in perspective; ring tools with a preview that follows the mouse; hot keys for fast structure editing; structure clean-up; aligning and distributing objects; and several documents open at once, each in its own window.
- **Journal styles:** 21 built-in document styles modelled on common journal formats (ACS, Wiley, Nature, RSC, Synthesis and others) plus Dark Mode, with page size and margins.
- **Analysis:** molecular formula, exact mass, molecular weight, elemental analysis, and the isotopic distribution of the ion as an m/z list and a predicted mass spectrum; estimated properties (boiling/melting point, log P, polar surface area and more).
- **NMR prediction:** ¹H, ¹³C, ¹⁹F, ³¹P and ¹⁵N shifts with multiplicities and coupling constants, a spectrum with real peak shapes that can be saved as a picture, and peak lists as text in the common experimental-section style. For ¹H and ¹³C the rules are fitted to the spectra of about 23,000 published compounds.
- **Names:** systematic IUPAC names for drawn structures and structures for typed names. Checked against 28,791 compounds from published NMR spectra, 99.98 % get a name that reads back to the same structure; the rest are drawings with errors. The letters IUPAC prints in italics are italic. About 300 well-known compounds also get their trivial names.
- **Languages:** the interface and compound names in English, German, Spanish, French, Brazilian Portuguese, Russian, Simplified Chinese, Japanese and Korean. Names typed in Russian are read too.
- **Biopolymers:** protein, DNA and RNA sequences (FASTA, transcription, back-transcription, translation, masses), D-amino acids, cyclic peptides, and HELM-style monomers for peptides, DNA and RNA.
- **Files:** opens and saves CDX/CDXML, Molfile V2000/V3000, SDfile, RXN, CML, SMILES and FASTA; exports PDF, EPS, SVG, PNG, JPEG, GIF, BMP and TIFF.
- **Word and other programs:** copied drawings paste as pictures that can be copied back into Formula and edited. On Windows they also paste into Word, PowerPoint, Excel and LibreOffice as editable objects.

The full feature list with new screenshots is on the [project page](https://github.com/Komnin1/formula#readme), and the version history, version by version, is in [CHANGELOG.md](https://github.com/Komnin1/formula/blob/main/CHANGELOG.md).

## New in 0.0.47

Versions 0.0.18 to 0.0.46 weren't released, so this covers everything since 0.0.17.

### Compound names
- Structure to Name was tried on about 29,000 compounds from published spectra, and every cause of a missing or wrong name was fixed. 99.98 % of them now get a name that reads back to the same structure, up from about 54 %. The seven left are drawings with errors, such as an atom with impossible bonds.
- New classes named and read: sulfonamides, sulfonic acids and their esters, thioamides, thiones, thioic acids, hydrazides, ureas, carbamates, guanidines, amidines, azides, azoxy and diazonium compounds, amine oxides, sulfoximines, sulfinamides, phosphonic and phosphinic acids with their esters and salts, phosphites, and sulfate and phosphate esters.
- Ions: ring cations and anions, zwitterions (also those drawn in another charge-separated form), protonated amines, hydrazines and hydrazones, iminium and quaternary ammonium ions, azanide and boranuide anions, and salts of organic cations.
- Ring systems: two and three fused rings by fusion nomenclature, spiro systems with fused or bridged components, triple bonds in bridged rings, rings and chains of up to 60 atoms, porphyrins, and rings with selenium, tellurium, silicon, germanium, boron and hypervalent iodine.
- Metal complexes with carbene ligands or carbon groups bound to the metal, ferrocenes with groups on one or both rings, complexes whose ligands carry ferrocenyl groups, and boron difluoride chelates.
- Isotope labels: deuterium and tritium on any atom of the structure.
- Adducts with HCl, HBr, HI or water, and a salt or complex drawn beside another molecule, named as parts.
- Wrong names corrected: groups joined by a double bond, multipliers above ten, groups on one carbon, the order of prefixes that start with a heteroatom locant, partly protonated salts, and the parent chosen where several rings compete (now by IUPAC seniority).
- The letters IUPAC prints in italics are italic: indicated hydrogen, heteroatom locants, stereodescriptors, "tert", "sec", "cis", "trans" and fusion letters. This holds in the Name ↔ Structure and Analysis tabs, in names inserted into the drawing, in saved CDX/CDXML files and in PDF and SVG pictures.
- SMILES "/" and "\\" now decide how a double bond is drawn, so a Z alkene is drawn cis and named Z. Well-known compounds with a fixed double-bond geometry are drawn as that isomer from their name.

### Compound names in other languages
- Every new kind of name is translated in all eight languages.
- Russian: every name of the test set is now given in Russian, with the anion first and the cation in the genitive in salts, and the class word first in adducts. Names typed in Russian are read in Name to Structure, including salts and adducts in either word order. All Russian names of the test set read back to their structure.

### NMR prediction
- The increments behind the ¹H and ¹³C shifts are fitted to measured spectra from open-access articles (CC BY) instead of taken from textbook tables, and about 2,000 small molecules are new among the spectra the prediction has learnt from, now about 23,000 compounds. On articles kept out of the fit, the mean ¹³C error falls from 2.5 to 2.3 ppm; for ¹H it stays at 0.18 ppm.
- `NMR-DATA-SOURCES.txt` lists the added articles with their authors.

### Editing
- Erasing a heteroatom in a chain leaves a plain carbon, and Clean Up takes away "CH3", "CH2" and "CH" written on carbons.
- The Open and Save windows are in the computer's language, also when Formula's own language is set to another one.

### Fixed
- A name that started with an italic letter came back entirely in italics when a CDX or CDXML file was opened again.
- A Russian name typed with stereodescriptors could not be read.
- Drawings of several pieces named together (a salt beside a molecule, a complex with its irons drawn apart) showed "(no name found)" for each piece.

## Known limitations

- The Mac and Windows apps aren't signed with paid certificates, hence the first-start warnings above.
- Names in German, French, Spanish, Brazilian Portuguese, Chinese, Japanese and Korean haven't yet been checked by native speakers.
