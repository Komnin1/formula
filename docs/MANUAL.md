# Formula: user manual

For Formula 0.0.218. The shortcuts are the Mac ones; on Windows and Linux use Ctrl for ⌘ and Alt
for ⌥. In the menus, ▸ means "then choose".

- [1. First steps](#1-first-steps)
- [2. Drawing](#2-drawing)
- [3. Hot keys](#3-hot-keys)
- [4. Selecting, moving and arranging](#4-selecting-moving-and-arranging)
- [5. Text, arrows, shapes and colours](#5-text-arrows-shapes-and-colours)
- [6. Document styles and the page](#6-document-styles-and-the-page)
- [7. Formula, masses and properties](#7-formula-masses-and-properties)
- [8. Names](#8-names)
- [9. NMR prediction](#9-nmr-prediction)
- [10. Proteins, DNA and RNA](#10-proteins-dna-and-rna)
- [11. Files and printing](#11-files-and-printing)
- [12. Word and other programs](#12-word-and-other-programs)
- [13. Language and appearance](#13-language-and-appearance)
- [14. If something goes wrong](#14-if-something-goes-wrong)
- [15. Keyboard shortcuts](#15-keyboard-shortcuts)

## 1. First steps

![The Formula window](app-store/screenshots/1-structures.jpg)

The window has three parts: the **tools** on the left, the **page** in the middle and the
**side panel** on the right. The line at the bottom says what the chosen tool does. The *Side
Panel* button hides or shows the panel.

To draw ethyl benzoate:

1. Click the benzene ring in the tools, then click the page.
2. Choose the Solid Bond tool and click a corner of the ring. A bond grows from it.
3. Point at the new end and press `E`. It becomes CO2Me, a methyl ester.
4. For the ethyl ester, choose the Text tool (**A**), click the label and type `CO2Et`.
5. Open the *Analysis*, *Name ↔ Structure* and *NMR* tabs to see the results.

You can also open *Name ↔ Structure*, type `ethyl benzoate` and click *Insert Structure*.

To move around the page, scroll. To zoom, pinch, hold ⌘ while scrolling, or use ⌘+ and ⌘−.
⌘0 fits the drawing to the window. ⌘Z undoes a step.

## 2. Drawing

**Bonds.** Click an empty place for a bond, click an atom to grow one from it, or drag to choose
the direction. Click a bond with the Solid Bond tool to make it double, then triple. The other
bond tools draw double, triple, dashed, wedged, hashed, bold and wavy bonds. Clicking a wedge
again turns it round. Object ▸ Fixed Lengths and Fixed Angles keep bonds regular while you drag.

**Rings.** Click an empty place, an atom or a bond; on a bond the new ring is fused. Press and
hold to see the ring before it is placed: it turns to follow the mouse, and pulled further from
an atom it hangs from it by a new bond.

**Chains.** Drag with the chain tool. The number of atoms is shown as you drag.

**Labels.** With the Text tool, click an atom and type: `N`, `OH`, `CO2Me`, `NHBoc`, `PPh3`,
`NH4+`. Known groups are understood as chemistry and count in the formula and masses. Click an
empty place to write a caption instead. File ▸ List Nicknames shows the groups Formula knows;
Structure ▸ Expand Label draws a group out in full.

**A group at an unknown place.** "Chlorobenzoic acid" may be the 2-, 3- or 4-chloro acid. To draw
it, select the ring and choose Structure ▸ Add Variable Attachment. An asterisk appears in the
middle of the ring. Draw a bond from the asterisk with a bond tool, and write `Cl` at its end with
the Text tool. The bond crosses the middle of a side of the ring and ends inside the ring, as IUPAC
recommends. A bond that ends on an atom of the ring shows one isomer instead, and a line merely
drawn into the ring can be read as a methyl group.

- For a second group, draw another bond from the same place, or add another asterisk.
- If the group can only be on some atoms of the ring, select just those before you add the asterisk.
- The name, formula and masses are those of the compounds the drawing stands for. NMR spectra are
  not predicted, because each isomer has its own.

**Charges and radicals.** Use the ⊕, ⊖ and dot tools on an atom, or press `+` and `−` over it. In
the styles Formula Document and ACS Document 1996 the sign takes a free place beside its atom by
itself.
With a selection tool you can drag a sign elsewhere; a double-click sends it back.

**Isotopes.** Right-click an atom ▸ Isotope, use Structure ▸ Isotope, or type `13C` in the label.
The masses and the NMR spectra take isotopes into account.

**Clean up.** Structure ▸ Clean Up Structure (⇧⌘K) evens out the bond lengths and angles of the
selected structures, or of the whole drawing. The compound and its configuration stay the same.

**Check.** Structure ▸ Check Structure counts the atoms with too many bonds. They are marked with
a red box. View ▸ Show Chemical Warnings hides or shows the marks.

### Templates

![Templates and the sugar builder](app-store/screenshots/5-templates.jpg)

Click the stamp tool, or choose File ▸ Open Templates. There are amino acids, D-amino acids,
aromatics, conformers, cycloalkanes, hexoses, pentoses, nucleic bases, and DNA and RNA
nucleotides. Pick a template, then click the page to place it. In *Hexoses* and *Pentoses*, the
Sugar Builder draws a sugar as an open chain, Haworth projection or ring conformer.

## 3. Hot keys

Point at an atom or a bond and press a key. Capital letters need Shift. When the pointer is away
from the structure, the keys act on the atom with the green dot, the one you last changed. The
arrow keys move the dot along the bonds, and Esc clears it. The full list is in Help ▸ Hot Keys
Cheat Sheet.

**On an atom: labels**

| Key | Label | Key | Label | Key | Label |
|---|---|---|---|---|---|
| `o`, `q` | OH | `O` | OMe | `n`, `w` | NH2 |
| `N` | NO2 | `s` | SH | `S` | SiH3 |
| `p` | PH2 | `P` | Ph | `f` | F |
| `F` | CF3 | `l`, `C` | Cl | `L` | Li |
| `b` | Br | `B` | BH2 | `h` | H |
| `H` | Cbz | `y` | Boc | `Q` | Fmoc |
| `m` | Me | `M` | MgBr | `c` | CH3 |
| `i` | I | `d` | D | `A` | Ac |
| `e` | Et | `E` | CO2Me | `Z` | N3 |

**On an atom: growing the structure**

| Key | Adds |
|---|---|
| `1`, `0` | a single bond, in one or the other zig-zag direction |
| `2` | C=O |
| `3`, `a` | a benzene ring |
| `4`, `5` | two bonds, one of them wedged or hashed |
| `6`, `7`, `u`, `v` | a ring of six, five, four or three atoms |
| `8` | a vinyl group |
| `9` | two bonds (a branch) |
| `K` | three bonds (tert-butyl) |
| `z` | an alkyne |
| `k` | SO2 |
| `j`, `J` | a cyclohexane chair, in two orientations |
| `+`, `−` | raises or lowers the charge |
| Enter | opens the label for editing |

**On a bond**

| Key | Does |
|---|---|
| `1`, `2`, `3` | single, double, triple |
| `w` | wedge |
| `h`, `W` | hashed wedge |
| `H` | hashed, even width |
| `b`, `B` | bold, bold double |
| `d`, `D` | dashed, double with one dashed line |
| `y` | wavy |
| `a` | fuses a benzene ring |
| `z` | fuses a five-membered ring with two double bonds |
| `v`, `4` to `8` | fuses a ring of 3, or 4 to 8 atoms |
| `9`, `0` | fuses a cyclohexane chair, in two orientations |

## 4. Selecting, moving and arranging

Drag around things with the Lasso or Marquee tool; hold Shift to add to the selection.
Double-click selects a whole structure.

- **Move:** drag the selection, or press the arrow keys (1 pt, with Shift 10 pt). An atom dropped
  onto another joins it.
- **Turn:** drag the round handle at the top right of the selection; Shift turns in steps of 15°.
  Object ▸ Rotate… (⌘R) takes an exact angle.
- **Turn over:** Object ▸ Rotate 180° Horizontal (⇧⌘H) or Vertical (⇧⌘V) keeps the
  stereochemistry. A selected part joined by one bond turns about that bond. *Flip* gives the
  mirror image.
- **Scale:** drag a corner handle, or Object ▸ Scale… (⌘K). Bonds, lines, labels and captions
  change together.
- **Align and distribute:** Object ▸ Align lines up edges or centres. Object ▸ Distribute spaces
  objects evenly or with a gap in millimetres.
- **Group:** ⌘G keeps objects together, ⇧⌘G separates them.

## 5. Text, arrows, shapes and colours

**Captions.** Click an empty place with the Text tool. The Text menu sets style, size, alignment,
underline, sub- and superscript. *Formula* style (⌘F) writes the numbers of a formula as
subscripts.

**Arrows.** The Curves menu has the common ones; *All Arrow Styles…* shows all 56. Select an arrow
and choose a style to change it.

**Shapes and brackets.** They are in the *Shape* tab of the side panel. Object ▸ Add Frame draws
brackets, a box or an ellipse around the selection.

**Colours.** Select something and choose a colour from the Colors menu, or *Other…* for the colour
wheel and the RGB and hex values. *By Element* colours the atoms by their element.

## 6. Document styles and the page

The *Document* tab sets bond length, line widths, fonts and sizes. *Style* at the top has 22
ready-made styles. New drawings start with Formula Document, Formula's own style: letters of 10 pt
and bonds of 21.6 pt, so that the bond between two letters is well seen. (The proportions are close
to those of the pictures in the IUPAC recommendations on structure diagrams, but IUPAC has neither
made nor approved this style.) The other 21 are modelled on common journal formats; for a
manuscript in the format of the ACS take ACS Document 1996, with bonds of 14.4 pt.
To start a drawing in another style, use File ▸ New from Stationery; to change an open one, use
File ▸ Apply Document Settings from.

Below it are the paper size, its orientation and the margins. The View menu shows or hides the
page, the rulers, the grid and the crosshair.

## 7. Formula, masses and properties

![Masses and the predicted mass spectrum](app-store/screenshots/4-mass-spectrum.jpg)

*Analysis* shows the formula, exact mass, molecular weight, isotope peaks and elemental analysis
of the selection, or of the whole drawing if nothing is selected. Tick the lines you want and
click *Paste* to write them under the structure.

The mass spectrum is that of the ion: a drawn cation or anion as it is, a neutral molecule as
[M+H]⁺.

*Properties* gives estimates: boiling and melting points, critical constants, heats of formation,
log P, molar refractivity, polar surface area and others. They come from group-contribution
methods. Use them as a guide, not as measured values.

*Info* shows positions, distances and angles. *Periodic Table* shows data on each element.

## 8. Names

![Structure to name](app-store/screenshots/3-names.jpg)

**From structure to name.** Draw or select a structure; its name is in *Name ↔ Structure*. A
well-known compound has its common name in brackets after the systematic one. *Insert Name*
(⌥⌘N) writes the name under the structure.

**From name to structure.** Type a name and click *Insert Structure*. Systematic names, many
common names and SMILES are read. Names are typed in English or Russian.

**Names without a number.** "Chlorobenzoic acid" doesn't say where on the ring the chlorine is, so
its bond is drawn ending inside the ring (see *Drawing*). In "chloroacetophenone" the chlorine may
be on the ring or beside it. No one drawing shows both, and Formula asks for the number. It also
asks where a chain leaves a choice: "dibromobutane", "hexenol", "ethyl methyl
2-methylbutanedioate". Short names that everybody understands in one way are read: "bromobutane"
is 1-bromobutane, "hexanediamine" has its amino groups at the two ends.

**What is named.** Most organic structures, with bridged, caged and spiro rings and R/S and E/Z;
common salts and inorganic compounds; complexes with one d-block metal, including those with
η-bonded ligands. For an η-bonded ring, draw a bond from the metal to each bound carbon.

**What is not.** Complexes with several metals or with bridging ligands, and some ring systems.
If no name appears, Formula has none. Check important names before you publish them.

**Phosphines.** Formula writes "triphenylphosphane" and "triphenyl-λ⁵-phosphanone", the names the
2013 IUPAC recommendations prefer. It also reads "triphenylphosphine" and "triphenylphosphine
oxide", the names in papers and catalogues.

## 9. NMR prediction

![Predicted ¹H NMR spectrum](app-store/screenshots/2-nmr.jpg)

Draw a structure and open the *NMR* tab. Choose ¹H, ¹³C, ¹⁹F or ³¹P, the frequency (300 to 800
MHz) and the solvent. For ¹⁵N, first label a nitrogen as ¹⁵N.

- The table gives shift, multiplicity, coupling constants and number of nuclei. Point at a peak to
  see its atoms.
- *Show shifts on the structure* writes the shifts next to the atoms.
- *Copy peak list* copies the peaks in the style of an experimental section. *Paste* writes them
  under the structure.
- *Save picture…* saves the spectrum as PNG, JPEG, TIFF, SVG, PDF or EPS.

**How far to trust it.** The shifts come from increment rules, corrected with the measured shifts
of about 23,000 published compounds. A ✓ marks atoms whose surroundings occur among them; the
others are less certain. The typical error is ±0.1 to 0.2 ppm for ¹H and ±1 to 3 ppm for ¹³C;
single values can be further off. OH and NH shifts depend on concentration and solvent: choose
the solvent you measure in, and expect about ±0.7 ppm. Diastereotopic protons, long-range
couplings and second-order effects are not modelled. The articles are listed in
`NMR-DATA-SOURCES.txt`, which comes with the program.

Help ▸ NMR Shifts of Impurities links to the published table of solvent and impurity peaks.

## 10. Proteins, DNA and RNA

In the *Biopolymer* tab choose Protein, DNA or RNA and type or paste the letters or a FASTA record.
*Open FASTA…* reads a file. The tab shows length, formula, masses and composition.

- *Add to Drawing* puts the sequence on the page. Double-click it there to edit it again.
- For DNA and RNA: complement, reverse complement, transcription, back-transcription and
  translation (standard genetic code, first reading frame).
- *Draw Structure* draws a peptide of up to 40 residues atom by atom. Lower-case letters are
  D-amino acids; *Cyclic (head to tail)* closes the chain.
- *Draw as Monomers (HELM)* draws circles for amino acids, and sugars, phosphates and bases for DNA
  and RNA.

## 11. Files and printing

| Format | Open | Save |
|---|---|---|
| CDX, CDXML, CTP | yes | yes |
| Molfile V2000 and V3000, RXN V2000 and V3000 | yes | yes |
| SDfile, CML, SMILES, FASTA | yes | yes |
| PDF, EPS, SVG, PNG, JPEG, GIF, BMP, TIFF | no | yes |

**Save your work as CDX or CDXML.** They keep everything: structures, text, arrows, colours and
settings. The other chemistry formats keep only the structures, and pictures can't be edited.
Parts of a CDX or CDXML file that Formula can't show are kept and written back when you save in
the same format. A group at an unknown place is kept in all these formats except CML and FASTA.

File ▸ Save As… and File ▸ Export choose the format. Edit ▸ Insert File… adds the drawing from
another file to the open one. Edit ▸ Copy As copies SMILES, a Molfile, CDXML text or the name.
Edit ▸ Paste Special turns copied text into a structure or a caption.

File ▸ Print… (⌘P) opens the Mac's print window, where you also choose the paper size,
orientation and scaling.

## 12. Word and other programs

Select a drawing, choose Edit ▸ Copy and paste it into Word, PowerPoint or another program. It
goes in as a picture that contains the structure.

To change it later, copy the picture there and paste it into Formula. Edit it, copy it and paste
it back. Some programs convert pictures, and then the structure is lost, so keep the original
drawing too.

Anyone who receives a document with such a picture may be able to recover the structure. To send
a picture without it, export a PNG or PDF and insert that file.

On Windows, Word, PowerPoint and Excel paste an object that opens in Formula when you double-click
it.

## 13. Language and appearance

Formula starts in English. View ▸ Language offers German, Spanish, French, Brazilian Portuguese,
Russian, Simplified Chinese, Japanese and Korean. View ▸ Switch to English UI brings English back.

With another language on, View ▸ Compound Names in This Language writes the names in it too. Only
the Russian interface and names have been checked by a native speaker so far.

Formula ▸ Settings… (⌘,) keeps the window light or dark, or lets it follow the Mac. The page keeps
its own colours.

## 14. If something goes wrong

While a drawing has unsaved changes, Formula keeps a recovery copy. If it closes unexpectedly, the
next start offers to restore the drawing and to show the crash log. Restore it, then save it.

Questions, problems and where to write: [SUPPORT.md](SUPPORT.md). What Formula keeps on your
computer: [PRIVACY.md](PRIVACY.md). Both are also in the Help menu.

## 15. Keyboard shortcuts

Also in Help ▸ Shortcuts Cheat Sheet.

| Action | Keys |
|---|---|
| New, Open, Close | ⌘N, ⌘O, ⌘W |
| Save, Save As | ⌘S, ⇧⌘S |
| Print | ⌘P |
| Undo, Redo | ⌘Z, ⇧⌘Z |
| Cut, Copy, Paste | ⌘X, ⌘C, ⌘V |
| Select All, Invert Selection | ⌘A, ⇧⌘I |
| Zoom In, Zoom Out, Fit to Window | ⌘+, ⌘−, ⌘0 |
| Show Document | ⌘/ |
| Show Rulers, Show Crosshair | ⌘;, ⌥⌘X |
| Fixed Lengths, Fixed Angles | ⌘L, ⌘E |
| Scale, Rotate | ⌘K, ⌘R |
| Rotate 180° Horizontal, Vertical | ⇧⌘H, ⇧⌘V |
| Bring to Front, Send to Back | ⌘[, ⌘] |
| Group, Ungroup | ⌘G, ⇧⌘G |
| Align Left, Centers, Right | ⌥⇧⌘L, ⌥⇧⌘C, ⌥⇧⌘R |
| Align Top, Centers, Bottom | ⌥⇧⌘T, ⌥⇧⌘M, ⌥⇧⌘B |
| Distribute Horizontally, Vertically | ⌥⇧⌘H, ⌥⇧⌘V |
| Clean Up Structure | ⇧⌘K |
| Convert Name to Structure, Structure to Name | ⇧⌘N, ⌥⌘N |
| Plain, Bold, Italic, Underline, Formula text | ⌘T, ⌘B, ⌘I, ⌘U, ⌘F |
| Settings, Full Screen | ⌘,, ⌃⌘F |
