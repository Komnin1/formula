# Fitting the ¹H and ¹³C rules to measured spectra

The numbers of the increment rules in `src/nmr.rs` (the table in `incr` and the base values in the
¹H and ¹³C functions) were fitted to the spectra listed in `NMR-DATA-SOURCES.txt`. This folder
keeps what was used, against commit 9536175 (version 0.0.17):

- `refit.patch` makes every number adjustable and adds the fit (`refit` in `src/nmrlearn.rs`, test
  `refit_rules`). `make_adjustable.py` is the script that wrote the first part of it.
- `apply.py` writes the fitted values back into `src/nmr.rs`.

How the fit works:

1. It starts without the table: every group gets the same values, apart from rough hints from
   general chemistry (oxygen moves its own carbon downfield, iodine upfield, silicon leaves its
   neighbours near 0 and so on), so that peaks aren't matched to the wrong atoms.
2. Measured peaks are matched to atoms, first for compounds with few signals, then for all.
3. All values are fitted together (ridge regression; differences beyond 0.3 ppm for ¹H and 4 ppm
   for ¹³C lose weight), and steps 2 and 3 are repeated eight times.
4. A value without data is estimated from other values of the same group, or from a related group
   (tin from silicon, tellurium from selenium).

Not fitted: the N–H shifts of some amides in CDCl₃ (from the author's own spectra), typical shifts
of ammonium ions and a few other groups with hardly any data, and the rules for ¹⁹F, ³¹P, ¹⁵N and
coupling constants.

    FLAT=1 CYCLES=8 SMALLW=4 TINYW=25 PARTS=0,2,9 FORMULA_NMR_REPORTS=first.md:second.md \
        FORMULA_NMR_OUT=out cargo test --release refit_rules -- --ignored --nocapture
    python3 tools/nmr_refit/apply.py <adjustable nmr.rs> out.9.values src/nmr.rs

Parts 0 and 2 keep a fifth of the articles out, to measure errors with `tools/nmr_errors.py`; part 9
uses everything.
