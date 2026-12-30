"""Outcome of the sealed patterns of the MATTER run on half B, for the ledger (usage: seals_matter.py FOLDER_WITH_INTERMEDIATES)"""
import pickle, collections, hashlib, numpy as np
from scipy.stats import spearmanr
import sys; D = sys.argv[1] + '/MATTER/data/'; half = lambda k: 'AB'[int(hashlib.sha1(k.encode()).hexdigest(), 16) % 2]; ld = lambda f: pickle.load(open(D + f, 'rb')); med = np.median
g = lambda R, key: (lambda d: [d[key(r)].append(r) for r in R] and d)(collections.defaultdict(list))
R = [r for r in ld('e1_rows.pkl') if np.isfinite(r['delta']) and r['rms'] < 2e-3 and r['ekT'] / r['kTstat'] < .1 and half(r['key']) == 'B']; v = []
for k, q in g(R, lambda r: r['key']).items():
    z = []
    for c, w in g(q, lambda r: (r['doi_r'], r['meth_r'])).items(): t = min((abs(r['T'] - 298.15), r['T']) for r in w)[1]; w = [r for r in w if abs(r['T'] - t) < .6]; z.append((med([r['delta'] for r in w]), med([r['logeta'] for r in w])))
    v.append((med([x[0] for x in z]), med([x[1] for x in z])))
v = np.array(v); m = np.isfinite(v[:, 1]); print('P2: B median %.4f, Spearman with viscosity %.2f (n %d)' % (med(v[:, 0]), spearmanr(v[m, 0], v[m, 1])[0], len(v)))
R = [r for r in ld('e23_rows.pkl') if np.isfinite(r['delta']) and r['eH'] / r['Hcc'] < .1 and abs(r['shift']) < .25 * r['Hcal'] and half(r['key']) == 'B' and abs(r['delta']) < 2]
for kind in 'ls': q = g([r for r in R if r['kind'] == kind], lambda r: r['key']); d = np.array([med([med([r['delta'] for r in w]) for w in g(x, lambda r: r['doi_p'] + r['meth_p']).values()]) for x in q.values()]); print('P5: B', kind, 'median %.4f n %d' % (med(d), len(d)))
q = g([r for r in ld('e45_rows.pkl') if np.isfinite(r['Hf']) and half(r['key']) == 'B'], lambda r: r['key']); d = [med([(r['dH'] - r['Hf']) / 1e3 for r in x]) for x in q.values()]; print('P5: B loop median %.2f kJ/mol n %d' % (med(d), len(d)))
for r in sorted({(r['name'], r['auth_c'], round(float(r['cpE'] - r['dHdT']), 1), half(r['key'])) for r in ld('e9_rows.pkl') if any(a in r['auth_c'] for a in ('Mundhwa', 'Poozesh', 'Coulier'))}): print('P4:', r)
q = g([r for r in ld('e6_rows.pkl') if np.isfinite(r['delta']) and r['eHc'] / r['Hc'] < .12 and r['H'] / r['Tm'] < 3 * 8.314], lambda r: (half(r['key']), r['key'])); print('P6:', [(k[0], r_[0]['sys'].split('+')[0][:30], round(float(med([r['delta'] for r in r_])), 2)) for k, r_ in q.items()])
R = ld('c1_rows.pkl'); half2 = lambda k: 'AB'[int(hashlib.sha1(k.encode()).hexdigest(), 16) % 2]
print('C1b B:', [(r['f'][-40:], round(float(r['rel']), 3)) for r in R if 'Adachi' in r['f'] and half2(r['f']) == 'B' and 'rel' in r]); print('C1d B:', [(r['f'][-40:], round(float(r['rel']), 3)) for r in R if 'Hsu' in r['f'] and half2(r['f']) == 'B' and 'rel' in r])
