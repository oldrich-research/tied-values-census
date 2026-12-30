"""Relation 8: the densities of the sheets read again. Only a number that stands as a density counts: not one inside round brackets (an error, a composition),
not one directly before H2O (water of the formula), and no weighed density that follows the counted one in the same line. Four sheets change: autunite (10.5 of
"10.5H2O" had been averaged in), chekhovichite (its error 1.5), johillerite (2.65 of "Mg:Zn = 2.65:0.35"), holtite (its weighed density in the counted one).
The rule for errors in build.py (minerals) changes three: thorutite, isolueshite, chekhovichite."""
import csv, math, pickle, re
NUM = r'\d{1,2}\.\d{1,4}'
def numbers(s):
    s = re.sub(r'\([^()]*\)', ' ', s)
    return [v for v in (float(x) for x in re.findall(rf'(?<![\d.:])({NUM})(?!\d)(?!H)', s)) if .8 < v < 24]
def run(first, new):
    H = {x['name']: x for x in pickle.load(open(first / 'data/hom.pkl', 'rb')) if 'why' not in x}; (new / 'data').mkdir(parents=True, exist_ok=True)
    R = list(csv.DictReader(open(first / 'data/s1_minerals.tsv', encoding='utf-8'), delimiter='\t')); ch = []
    for r in R:
        x = H[r['name']]; m = numbers(x['meas'].split('D(')[0]); c = numbers(re.split(r'[A-Z][a-z]{3,}|2V|Optical|D\(meas', x['calc'])[0]); o = [float(r[k]) for k in ('D_meas_low', 'D_meas_high', 'D_calc')]
        if not m or not c: raise SystemExit(f"{r['name']}: no density left in {x['meas']!r}, {x['calc']!r}")
        n = [min(m), max(m), (min(c) + max(c)) / 2]
        if max(abs(a - b) for a, b in zip(n, o)) > 1e-9: ch.append((r['name'], o, n)); r['D_meas_low'], r['D_meas_high'], r['D_calc'] = n; r['ln_ratio'] = round(math.log((n[0] + n[1]) / 2 / n[2]), 5)
    with open(new / 'data/s1_minerals.tsv', 'w', encoding='utf-8', newline='') as h: w = csv.DictWriter(h, R[0].keys(), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(R)
    print('minerals', len(R), 'sheets, changed:', ch)
