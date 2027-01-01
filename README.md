# Formula

A free desktop editor for chemical structures and reactions, for macOS, Windows and Linux.
Draw molecules for papers and reports, check formulas and masses, predict NMR spectra and
exchange files in CDX/CDXML, Molfile and SMILES — all offline.

Developed by Arkadiy Bazhin with the help of CraftAnything and Claude Code.

[Manual](docs/MANUAL.md) · [Support](docs/SUPPORT.md) · [Privacy policy](docs/PRIVACY.md) ·
[What is new](CHANGELOG.md)

![Nine structures in Formula, in the style new drawings start with](shots/window.png)

## Download

Get the installer for your computer from the
**[latest release](https://github.com/Komnin1/formula/releases/latest)**:

| Your computer | File |
|---|---|
| Mac (Apple silicon or Intel, macOS 11+) | `Formula-<version>.dmg` |
| Windows 10/11, 64-bit | `Formula-Setup-<version>.exe` |
| Windows, 32-bit | `Formula-Setup-<version>-x86.exe` |
| Linux x86-64 (Debian 12+, Ubuntu 22.04+) | `formula_<version>_amd64.deb` |
| Linux ARM64 (e.g. Raspberry Pi 4/5) | `formula_<version>_arm64.deb` |

The release page explains how to open the app the first time on each system. To build it
yourself, see [BUILD.md](BUILD.md).

## What it does

### Drawing

- Single, double, triple, wedged, hashed, bold, dashed and wavy bonds; atom labels,
  charges and radicals.
- Rings (3- to 8-membered, benzene, cyclohexane chairs) and zig-zag chains of any length.
  Press and hold with a ring tool and a preview ring follows the mouse: on an atom it turns to
  face the mouse (or, pulled further, hangs from the atom by a new bond); on a bond it goes on
  the mouse's side.
- 56 arrow styles: reaction, equilibrium (balanced and unbalanced), retrosynthetic, hollow,
  half-headed, curved (electron-pushing) and rotation arrows, plus "no-go" crosses.
- Shapes, brackets, text and captions with sub- and superscripts, underlining and left,
  centred, right or justified lines; frames; any colour, from a colour wheel or by its numbers.
- Group objects (Object ▸ Group) so they are selected and moved together (groups are kept
  in CDX and CDXML files); move the selection with the arrow keys (Shift for bigger steps).
- On a Mac the menus are in the menu bar at the top of the screen.
- In English, German, Spanish, French, Brazilian Portuguese, Russian, Simplified Chinese,
  Japanese and Korean (View ▸ Language). English is the default. The Russian
  translation has been checked by a native speaker, the others have not. Translations are in [`lang`](lang/README.md).
- Label size of selected atoms (Structure ▸ Atom Label Size).
- Templates: L- and D-amino acids, aromatics, cycloalkanes and conformers, hexoses and
  pentoses (Fischer, Haworth, chair), nucleic bases, DNA and RNA nucleotides; norbornane,
  norbornene and adamantane in perspective, with bonds broken where they pass behind others.
- Hot keys for fast structure editing: point at an atom or bond and press a key to change it
  or grow the structure from it. For example, "2" adds a carbonyl, "o" an OH group, "n" an
  NH₂ group, "6" a six-membered ring and "j" a cyclohexane chair. The full list is in
  Help ▸ Hot Keys Cheat Sheet.
- Structure clean-up (Structure ▸ Clean Up Structure): evens out the bond lengths and angles
  of the selected structures, or of the whole drawing. The compound and its configuration stay
  the same.
- Aligning and distributing objects: line up structures, arrows, captions and shapes by
  their left, right, top or bottom edges or by their centres, and space them evenly or with
  a fixed gap. Objects can also be flipped and rotated, with rulers and a grid to help.
  A selected part of a structure can be turned 180° about the bond joining it to the rest,
  keeping its stereochemistry.
- Scale selected structures with Object ▸ Scale… or the corner handles: bond lengths, line
  widths, labels and captions change together, and the size is saved in the file.
- Group labels such as CO2Me, NHBoc or PPh3 are understood chemically, and written-out
  hydrogen counts update as bonds are added.
- Isotope labels (¹³C, ¹⁵N, ²H/D, ¹⁸O, …) by right-click, menu or typing "13C" in a label.
- Structure checking marks atoms with impossible valences.
- Several documents at once, each in its own window. Opening a file uses a new window when
  the current one already holds a document, and unsaved documents are numbered Untitled_1,
  Untitled_2… On the Mac, the Window menu and the Dock icon's menu list the open windows.
- Automatic recovery: unsaved work in every window is kept if the program stops unexpectedly.

![Example structures drawn in Formula, with the Document settings panel](shots/examples.png)

These structures are in [examples/Examples.cdxml](examples/Examples.cdxml); open it in Formula to try
the analysis, NMR and naming tools.

### Styles and pages

- 22 built-in document styles. New drawings start with Formula Document, Formula's own style,
  whose long bonds are well seen between two letters. The others are modelled on common journal
  formats (ACS 1996, Wiley, Nature Research, RSC 1- and 2-column, Synthesis/Synlett, Adv. Synth.
  Catal., J. Het. Chem., Helv. Chim. Acta and others), and there is a Dark Mode.
- Adjustable bond length, line and bold widths, hash and double-bond spacing, label and
  caption fonts and sizes.
- Page size (Letter, A4 or custom, portrait or landscape) with margins, shown on the canvas.

<p>
  <img src="shots/acs.png" alt="The structures of the first picture in the style ACS Document 1996" width="49%">
  <img src="shots/dark.png" alt="Formula in dark mode" width="49%">
</p>

### Analysis

- Molecular formula, exact mass, molecular weight and elemental analysis, for the whole
  drawing or the selection; paste them into the drawing as text.
- Isotopic distribution of the ion, shown as an m/z list and as a predicted mass spectrum
  with a peak table. Cations and anions (also multiply charged) are shown as drawn; neutral
  molecules as [M+H]⁺.
- Estimated properties: boiling and melting point, critical constants, heats of formation,
  log P, molar refractivity, polar surface area, H-bond donors/acceptors, rotatable bonds.
- Periodic table with element data.

![Analysis panel: formula, masses and the predicted mass spectrum](shots/mass-spectrum.png)

### NMR prediction

- ¹H, ¹³C, ¹⁹F, ³¹P and ¹⁵N chemical shifts, predicted offline from increment
  rules. For ¹H and ¹³C, the rules and their corrections are fitted to the spectra of about
  23,000 published compounds. OH and NH shifts follow the chosen solvent.
- Multiplicities and coupling constants (H–H, and couplings to P, F, ¹³C, ¹⁵N and D).
- Spectrum with real peak shapes at 300–800 MHz with the solvent peak, a peak table, and shifts written next
  to the atoms; hover a peak to see its atoms.
- Save the spectrum as a picture (PNG, JPEG, TIFF, SVG, PDF or EPS).
- Copy the peak list as text in the common experimental-section style (close to ACS), e.g.
  "¹H NMR (predicted, 400 MHz, CDCl₃) δ 4.10 (q, J = 7.0 Hz, 2H), …".
- Isotope labels (¹³C, ¹⁵N, ²H) are taken into account, including partial enrichment.
- A link to the published table of shifts of common impurities (Help ▸ NMR Shifts of Impurities).

<p>
  <img src="shots/nmr-1h.png" alt="Predicted ¹H NMR spectrum with shifts shown on the structure" width="49%">
  <img src="shots/nmr-13c.png" alt="Predicted ¹³C NMR spectrum with shifts shown on the structure" width="49%">
</p>

### Names and structures

- **Names in eight more languages.** With the interface in German, French, Spanish, Brazilian
  Portuguese, Russian, Chinese, Japanese or Korean, View ▸ Compound Names in This Language gives
  systematic and usual names in that language, with the prefixes in the order of its alphabet:
  "3-метил-4-этилгексан" for 3-ethyl-4-methylhexane, "1-metil-4-yodobenceno" for
  1-iodo-4-methylbenzene. Chinese, Japanese and Korean names ("3-乙基-4-甲基己烷",
  "3-エチル-4-メチルヘキサン", "3-에틸-4-메틸헥세인") keep the English order. Most of the Russian
  names have been checked by a native speaker, the names in the other languages have not.
  Russian names can also be typed into Name ▸ Structure ("гидрохлорид пиридин-2-амина",
  "хлорид триэтилазания"); in the other languages names are typed in English.
- **Name-to-structure conversion (and vice versa).** Systematic IUPAC names are generated
  for most drawn structures, including bridged, caged and spiro ring systems
  (bicyclo[2.2.1]heptane, tricyclo[3.3.1.1³,⁷]decane, spiro[4.5]decane). *R*/*S* and *E*/*Z*
  descriptors are supported. About 300 well-known compounds (drugs, vitamins, natural
  products, reagents) also get their trivial names, shown next to the systematic one:
  "2-(acetyloxy)benzoic acid (aspirin)". Checked with 39,403 structures from recent articles:
  99.7 % get a name that reads back to the same structure, and most of the others get no name.
  A name that leaves out a number and so fits several compounds, such as "dibromobutane", is not
  guessed: Formula asks for the number.
  Ring anions and zwitterions, ylides, di- and triphosphates, salts and adducts, isotope labels,
  cyclic sulfoximines, iodine(III) rings and ferrocenes with groups on both rings are named too.
- **Usual names** of many drugs, pesticides, dyes, ligands, reagents and compounds of the living
  cell are read as well, in English and in Russian: "lidocaine hydrochloride", "rhodamine B",
  "ATP", "стрихнин".
- The letters IUPAC prints in italics are italic in names: indicated hydrogen ("2*H*-pyran"),
  heteroatom locants ("*N*,*N*-"), stereodescriptors, "*tert*-" and fusion letters.
- **Metal complexes** with one d-block metal get additive names (IUPAC Red Book, IR-9):
  ligands in alphabetical order, the κ convention for chelating ligands and the metal's
  oxidation number, as in "tetraamminecopper(II)" or "bis(acetato-κO)copper(II)". Bonds to
  the metal may be drawn plain, dashed or wedged. Hydrogens written in a label decide
  between aqua, hydroxido and oxido ("OH2", "OH", "O"). Salts of complex ions are named as
  salts: "hexaamminecobalt(III) chloride", "potassium tetrachloridoplatinate(II)".
- **η-bonded ligands** (IR-9.2.4.3, IR-10): rings and chains bonded to the metal through
  several neighbouring carbons get the hapto symbol, as in "bis(η⁵-cyclopentadienyl)iron
  (ferrocene)", "(η⁶-benzene)tricarbonylchromium", "bis(η⁴-cycloocta-1,5-diene)nickel" or
  "chlorido(η³-2-methylallyl)palladium". Draw a bond from the metal to each bound carbon; the ring may
  keep its double bonds or be drawn with single bonds. As usual for organometallic compounds,
  these names give the charge of an ion ("(1+)") instead of an oxidation number. Only
  cyclopentadienyl, cycloheptatrienyl and allyl ligands (with groups on them), and ligands
  bound through all their C=C bonds, are named. Complexes with more than one metal or with
  bridging ligands are not named.
- **Phosphines** get the names that the 2013 IUPAC recommendations prefer (P-68.3):
  "triphenylphosphane", "triphenyl-λ⁵-phosphanone". The Name ▸ Structure box also reads
  "triphenylphosphine" and "triphenylphosphine oxide", the names in papers and catalogues.
- Paste or type SMILES, Molfile or CDXML text to get a structure; copy SMILES out.

![Systematic name with stereodescriptor, pasted under the structure](shots/luciferin.png)

### Biopolymers

- Protein, DNA and RNA sequences: FASTA import, complement and reverse complement,
  transcription (DNA → RNA), back-transcription (RNA → DNA), translation (RNA → protein),
  formulas and masses.
- Peptides with D-amino acids (lower-case letters) and cyclic peptides drawn as full
  structures or as HELM-style monomer circles.
- DNA and RNA drawn as HELM-style monomers: sugars as heptagons, phosphates as diamonds and
  bases as trapezoids.
- HELM biopolymers in CDX/CDXML files open as coloured monomer shapes.

<p>
  <img src="shots/seq-protein.png" alt="Protein sequence (ubiquitin) with formula, masses and amino-acid composition" width="49%">
  <img src="shots/seq-helm.png" alt="Peptide drawn as HELM-style monomer circles" width="49%">
</p>
<p>
  <img src="shots/seq-dna.png" alt="DNA sequence with formula, masses, GC content and composition" width="49%">
  <img src="shots/seq-rna.png" alt="The same sequence transcribed to RNA" width="49%">
</p>

![DNA drawn as HELM monomers: deoxyribose heptagons, phosphate diamonds and base trapezoids](shots/seq-dna-helm.png)

### Files

- **Open and save:** CDX and CDXML (.cdx, .cdxml, .ctp), Molfile V2000/V3000, SDfile,
  RXN V2000/V3000, CML, SMILES and FASTA. Data Formula doesn't use in a CDX/CDXML file is
  kept and written back on save.
- **Export:** PDF, EPS, SVG, PNG, JPEG, GIF, BMP and TIFF.

### Working with Word and other programs

- Mac and Windows: copy a drawing and paste it as a picture into Word, PowerPoint and other
  programs. The structure travels inside the picture, so copying it back into Formula makes
  it editable again.
- Windows: structures paste into Word, PowerPoint, Excel and LibreOffice as editable
  objects. Double-click one to edit it in Formula; closing Formula puts the changes back.
- Linux: Copy puts a picture (PNG, about 300 dpi) on the clipboard under X11 and Wayland,
  so LibreOffice and other programs paste a picture; pasting it back into Formula gives the
  structure again.

Labels use the Arial and Times New Roman fonts installed with macOS and Windows; on other
systems Formula uses its built-in font.

## Build from source

    cargo build --release
    ./target/release/formula [file]

Installers for each system are built with the scripts in `installer/`; see
[BUILD.md](BUILD.md).

## How it was made

Formula was written from scratch. No code from any other chemistry program was
used, and no program was decompiled or reverse-engineered. The CDX and CDXML
formats were implemented from their publicly documented specifications. So that
people used to established structure editors can switch easily, the menus,
keyboard shortcuts and journal-style presets follow common conventions: the
preset values (bond length, line widths, fonts) were taken from the settings
those programs display. A few details, such as some binary style tags, are best
guesses and may differ from other programs.

## Trademarks

Formula is an independent project and is not affiliated with, endorsed by or
sponsored by IUPAC, any chemistry software company or scientific publisher. File
format and journal names appear only to describe compatibility and remain the
property of their owners.

## License

MIT; see LICENSE. Third-party libraries are listed in THIRD-PARTY.md, with their
license texts in THIRD-PARTY-LICENSES.txt. The open-access articles (CC BY) that the NMR
prediction has learned from are listed in NMR-DATA-SOURCES.txt.
