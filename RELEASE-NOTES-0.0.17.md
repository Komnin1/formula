# Formula 0.0.17: what's new since 0.0.15


Version 0.0.16 wasn't released, so this covers everything since 0.0.15.

## NMR prediction
- ¹H and ¹³C shifts are more accurate. The prediction has learnt from about 21,000 published compounds instead of 3,500. On articles kept out of the learning, the mean error is half of what it was for ¹H (0.18 instead of 0.36 ppm) and a third smaller for ¹³C (2.5 instead of 3.8 ppm).
- The largest gains are at very low and very high shifts: next to silicon, H-bonded OH and NH, carboxylic acids, C=S and C=Se, isothiocyanates, acylsilanes, quinones and CF₃.
- OH and NH shifts follow the chosen solvent. In DMSO-d₆ an amide NH is further downfield than in CDCl₃. They remain the least exact, with a typical error of about 0.7 ppm.
- The articles that the prediction has learnt from are open access under CC BY. They are listed with their authors in `NMR-DATA-SOURCES.txt`, which comes with the program.

## Files
- Fixed: SD files whose structures have no title were refused, also when Formula had saved them.
- Fixed: a CDXML or CML file that was cut off closed Formula. It now says that the file can't be read.
- Fixed: labels with a hot key (N3, SiH3, PH2, BH2, MgBr, Fmoc, H, D) became an unknown atom in SMILES, Molfile, RXN, SD and CML files.
- CML files keep radicals, and labels such as R1.
- Fmoc counts in the formula and masses, also in labels such as NHFmoc.

## Help
- Help ▸ User Manual, Support and Privacy Policy open these pages in the web browser.
- The Properties tab no longer lists three properties that Formula can't calculate (Henry's Law, CLogP and CMR).
