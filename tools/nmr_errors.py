"""Errors of the NMR prediction by range of shift, on articles kept out of the learning.

    python3 tools/nmr_errors.py file [file ...]

Each file comes from the test compare_nmr_with_held_out_articles (see src/tests.rs). Only compounds
with as many measured signals (13C) or protons (1H) as predicted ones count: then the highest
measured shift belongs to the highest predicted one, and so on, and nothing can be left out."""
import sys, statistics as st

RANGES = {
    "1H": [(-60, 0), (0, 0.5), (0.5, 3), (3, 5.5), (5.5, 8.5), (8.5, 9.5), (9.5, 11), (11, 14), (14, 30)],
    "13C": [(-60, 0), (0, 12), (12, 50), (50, 100), (100, 150), (150, 170), (170, 185), (185, 200), (200, 420)],
}


def pairs(path):
    out = {"1H": {}, "13C": {}}
    for line in open(path, encoding="utf8"):
        f = line.rstrip("\n").split("\t")
        for nuc, p, m in (("13C", f[3], f[4]), ("1H", f[5], f[6])):
            p = sorted(((float(x.split("|")[0]), x.split("|")[1]) for x in p.split(" ; ") if x), reverse=True)
            m = sorted((float(x) for x in m.split(" ; ") if x), reverse=True)
            if m and len(p) == len(m):
                out[nuc][f[0]] = [(a, b, w) for (a, w), b in zip(p, m)]
    return out


files = [(p, pairs(p)) for p in sys.argv[1:]]
for nuc, ranges in RANGES.items():
    common = set.intersection(*(set(d[nuc]) for _, d in files))
    print(f"\n{nuc}: {len(common)} compounds")
    print(f"{'file':34s} {'all':>7s} {'median':>7s} " + " ".join(f"{a if a > -60 else '':>4}–{b if b < 30 or nuc == '13C' and b < 420 else '':<4}" for a, b in ranges))
    for name, d in files:
        x = [(a, b) for i in common for a, b, _ in d[nuc][i]]
        e = [abs(a - b) for a, b in x]
        cells = []
        for lo, hi in ranges:
            v = [abs(a - b) for a, b in x if lo <= b < hi]
            cells.append(f"{sum(v) / len(v):9.2f}" if v else f"{'':9s}")
        print(f"{name[-34:]:34s} {sum(e) / len(e):7.3f} {st.median(e):7.3f} " + " ".join(cells))
    print(f"{'signals':50s} " + " ".join(f"{sum(lo <= b < hi for i in common for _, b, _ in files[0][1][nuc][i]):9d}" for lo, hi in ranges))
    g = {}
    for i in common:
        for a, b, w in files[-1][1][nuc][i]:
            g.setdefault(w, []).append(abs(a - b))
    print("largest errors by group (last file):", ", ".join(f"{w} {sum(v) / len(v):.2f} (n={len(v)})" for w, v in sorted(g.items(), key=lambda t: -sum(t[1]) / len(t[1])) if len(v) >= 20)[:900])
