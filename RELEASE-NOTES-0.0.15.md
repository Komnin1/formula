# Formula 0.0.15: what's new since 0.0.11

Versions 0.0.12 to 0.0.14 weren't released, so this covers everything since 0.0.11.

## Languages
- The interface is available in German, Spanish, French, Brazilian Portuguese, Russian, Simplified Chinese, Japanese and Korean. Formula starts in English; View ▸ Language switches to another language, and View ▸ Switch to English UI brings English back.
- Compound names can be written in the same eight languages. With the interface in one of them, turn on View ▸ Compound Names in This Language, or the same box in the Name ↔ Structure tab. This covers systematic and common names, salts and metal complexes.
- In German, Spanish, French, Brazilian Portuguese and Russian, prefixes follow the alphabet of the language, which can change the numbering. In Chinese, Japanese and Korean they keep the English order. A name that can't be written in the chosen language stays in English.
- A native speaker has checked the Russian translation and names. The others haven't been checked, and Formula says so before it switches to them. Corrections are welcome as [issues](https://github.com/Komnin1/formula/issues).
- Names typed into Formula are still read in English, and reports and NMR peak lists are written in English.
- On Linux, Chinese, Japanese and Korean are offered if a font for them is installed, such as Noto Sans CJK.
- The single-letter hot keys also work with a Russian keyboard layout.

## Names
- The Name ↔ Structure tab has an Insert Name button, which adds the name as text under the structure. A salt is added under its own name instead of the names of its ions.
- Substituted phenyl groups are numbered by the alphabetical order of their prefixes when both directions are equally good.
- Anionic complexes of molybdenum and tungsten are named with the endings "molybdate" and "tungstate".

## Drawing and editing
- Any colour can be picked: Colors ▸ Other… and the small wheel in the Shape tab open a window with a colour wheel, hue, saturation and brightness, red, green and blue values, and the hex code.
- Shapes and brackets are in one place, the Shape tab of the side panel. The Shapes and Brackets button opens it.
- Arrows with half a head have the same names whether straight or curved: upper or lower half head.
- The Sequence panel is now called Biopolymer.

## NMR
- CD₂Cl₂ is in the list of solvents.
- Help ▸ NMR Shifts of Impurities links to the paper by Fulmer and others on common impurities in deuterated solvents.

## Files
- Fixed: text in Russian, Greek, Chinese, Japanese, Korean and other alphabets was saved as question marks in CDX files and in PDF and EPS pictures.
- Fixed: a file opened in one window could drop off Open Recent when another window opened or saved a file.
- A file that can't be opened or saved is reported in an alert, not only in the status bar.

## Mac
- The window follows the Mac's light or dark appearance, accent colour and system font. Formula ▸ Settings… (⌘,) can keep it light or dark. The page keeps the colours of the document.
- File ▸ Print… opens the Mac's own print window, with paper size, orientation and scaling.
- The question about unsaved changes is the Mac's own alert and names the document. Cancelling while quitting stops the questions for the other windows.
- The title bar shows the file's icon, and a dot in the close button marks unsaved changes.
- View ▸ Enter Full Screen (⌃⌘F) fills the screen. A window closed in full screen leaves full screen first.

## Accessibility
- VoiceOver and other screen readers can read the tools, the pickers for shapes, arrows, colours, elements and templates, and what is in the drawing.
- Explanations in grey are darker and no smaller than 11 pt.
