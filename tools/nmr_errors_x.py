"""Errors of the 19F, 31P and 15N predictions on articles kept out of the learning.

Reads the `.x<k>` files written by the test `compare_nmr_with_held_out_articles` (one line per
compound and nucleus: id, article, nucleus, rule-based shifts with the group, shifts with the learnt
corrections, measured shifts) and prints, per nucleus, the mean and median error of the rules alone
and with the corrections. Lists are compared high to low, and only when the number of measured lines
equals the number of predicted signals.

    python3 tools/nmr_errors_x.py out.x0 [out.x1 ...]
"""
import sys, statistics, collections

def errors(path):
    rules = collections.defaultdict(list); learnt = collections.defaultdict(list)
    big = collections.defaultdict(list)
    for line in open(path, encoding='utf8'):
        f = line.rstrip('\n').split('\t')
        if len(f) < 6: continue
        nuc = f[2]
        r = [(float(x.split('|')[0]), x.split('|', 1)[1]) for x in f[3].split(' ; ') if x]
        w = [float(x) for x in f[4].split(' ; ') if x]
        e = sorted((float(x) for x in f[5].split(' ; ') if x), reverse=True)
        if len(r) != len(e) or not e: continue
        order = sorted(range(len(r)), key=lambda i: -r[i][0])
        rs = [r[i][0] for i in order]; ws = sorted(w, reverse=True)
        for a, b, c, i in zip(rs, ws, e, order):
            rules[nuc].append(abs(a - c)); learnt[nuc].append(abs(b - c))
            if abs(b - c) > 20: big[nuc].append((round(abs(b - c), 1), r[i][1], f[0]))
    return rules, learnt, big

for p in sys.argv[1:]:
    rules, learnt, big = errors(p)
    print(p)
    for nuc in sorted(rules, key=int):
        a, b = rules[nuc], learnt[nuc]
        print('  %3s: %5d shifts  rules mean %.2f median %.2f   with corrections mean %.2f median %.2f   >20 ppm off: %d'
              % (nuc, len(a), statistics.mean(a), statistics.median(a), statistics.mean(b), statistics.median(b), len(big[nuc])))
