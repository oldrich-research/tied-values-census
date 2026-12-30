"""Statistics of the census. Reads input/, writes out/table.json, out/pulls.npz, out/partial.json and prints everything.

d = side 1 - side 2, p = d/s with the printed errors s; the law says d = 0, so p is NOT centred.
  S    = 1.4826 median|d - median d|
  q68, q95 = 68.27 and 95.45 per cent points of |p|; a standard normal distribution of p would give 1 and 2
Intervals: 95 % range of a bootstrap that draws whole clusters (paper, nuclide, star). seeds.json holds the state of the generator at the start of each relation,
so that a change of one relation moves no other row.
"""
import json, sys, collections
import numpy as np
from pathlib import Path
from scipy.optimize import minimize
from scipy.stats import t as tdist, norm
from relations import R, WITHHELD, PARTIAL
H = Path(__file__).resolve().parent; I = H / 'input'; O = H / 'out'; O.mkdir(exist_ok=True)
REF = H / 'reference'; FULL = not REF.exists()   # reference/: the results printed in the paper, computed with all rows. Without that folder every input must be present
NOTE = O / 'NOT_RECOMPUTED.txt'
rng = np.random.default_rng(20261227); Q1, Q2 = .682689, .954500
mad = lambda x: 1.4826 * np.median(abs(x - np.median(x)))

def where(name):
    """input file, wherever it lies: input/fetched/ (written by fetch.py), input/, input/gaia/; None if it is not here"""
    return next((d / name for d in (I / 'fetched', I, I / 'gaia') if (d / name).exists()), None)
def note(line):
    old = NOTE.read_text(encoding='utf-8').splitlines() if NOTE.exists() else []
    if line not in old: NOTE.write_text('\n'.join(old + [line]) + '\n', encoding='utf-8')
    print('NOT RECOMPUTED:', line, flush=True)
def ref(name): return json.load(open(REF / name))
def num(x):
    try: return float(x)
    except ValueError: return np.nan
def load(key):
    L = [l.rstrip('\n').split('\t') for l in open(where(f'{key}.tsv'), encoding='utf-8')][1:]
    D = dict(obj=np.array([l[0] for l in L]), grp=np.array([l[1] for l in L]), x=np.array([l[7] for l in L]))
    for k, j in (('d', 2), ('s', 3), ('s2', 4), ('a', 5), ('b', 6)): D[k] = np.array([num(l[j]) for l in L])
    return D
def sub(D, m): return {k: v[m] for k, v in D.items()}
def get(key):
    if key == 'S_perspective':
        D = load('S_perspective_all'); X = [x.split(';') for x in D['x']]
        sysn = collections.Counter(D['grp'])
        m = np.array([x[0] in ('1', '') and num(x[1]) > 5 for x in X]); return sub(D, m)
    return load(key)
def complete(key):
    """are all rows of this relation here, as many as in the paper?"""
    if FULL: return True
    return where('S_perspective_all.tsv' if key == 'S_perspective' else f'{key}.tsv') is not None and len(get(key)['d']) == ref('table.json')[key]['n']
def grow(p):
    a = abs(p[np.isfinite(p)]); return np.quantile(a, Q1), np.quantile(a, Q2), np.median(a) / .67449
def boot(D, fun, n=1000, key='grp'):
    u, inv = np.unique(D[key], return_inverse=True); order = np.argsort(inv); st = np.searchsorted(inv[order], np.arange(len(u) + 1)); L = [order[st[i]:st[i + 1]] for i in range(len(u))]
    if len(D['d']) > 20000: n = 300
    out = []
    for _ in range(n):
        ix = np.concatenate([L[i] for i in rng.integers(len(u), size=len(u))]); out.append(fun(sub({k: D[k] for k in ('d', 's')}, ix)))
    return np.percentile(np.array(out), [2.5, 97.5], axis=0)
def tfit(p):
    p = p[np.isfinite(p)]; f = lambda v: -np.sum(tdist.logpdf(p, np.exp(v[0]), scale=np.exp(v[1])))
    g0 = np.log(max(np.median(abs(p)), .05)); r = min((minimize(f, [np.log(n0), g0], method='Nelder-Mead', options=dict(initial_simplex=[[np.log(n0), g0], [np.log(n0) + .5, g0], [np.log(n0), g0 + .4]])) for n0 in (1.5, 8)), key=lambda r: r.fun); return float(np.exp(min(r.x[0], np.log(200)))), float(np.exp(r.x[1]))

def stat(D, bs=True):
    d, s = D['d'], D['s']; m = np.isfinite(s) & (s > 0); p = d[m] / s[m]; g = len(set(D['grp']))
    o = dict(n=len(d), n_err=int(m.sum()), groups=g, median=float(np.median(d)), S=float(mad(d)), med_s=float(np.median(s[m])) if m.any() else np.nan)
    if m.any():
        f = grow(p); o.update({f'gt{k}': float(np.mean(abs(p) > k)) for k in (1, 2, 3, 5, 10)}, q68=float(f[0]), q95=float(f[1])); o['nu'], o['sig'] = tfit(p)
        E = sub(D, m)
        if bs:
            b = boot(E, lambda E: (*grow(E['d'] / E['s']), np.median(E['d']))); o['q68_lo'], o['q68_hi'], o['q95_lo'], o['q95_hi'] = map(float, (b[0][0], b[1][0], b[0][1], b[1][1]))
    if bs: b = boot(dict(D, s=np.ones(len(d))), lambda E: (np.median(E['d']),)); o['med_lo'], o['med_hi'] = float(b[0][0]), float(b[1][0])
    return o

if __name__ == '__main__':
    T = {}; PULL = {}; PART = {}; NOTE.unlink(missing_ok=True); old = None if FULL else ref('table.json'); seeds = json.load(open(H / 'seeds.json'))
    for k, r in R.items():
        rng.bit_generator.state = seeds[k]
        if not complete(k):
            T[k] = dict(old[k], taken_from_reference=1); n = 0 if where(f'{k}.tsv') is None else len(get(k)['d'])
            if n: PART[k] = stat(get(k))
            note(f"relation {r[0]} ({k}): {n} of {old[k]['n']} rows are here; its statistics in the tables are those of the paper, from reference/table.json" + ('; the rows here alone: out/partial.json' if n else '')); continue
        D = get(k); T[k] = stat(D); m = np.isfinite(D['s']) & (D['s'] > 0); PULL[k] = D['d'][m] / D['s'][m]
        if r[7] == 'mixed': T[k].update({x: float('nan') for x in ('median', 'S', 'med_s', 'med_lo', 'med_hi')})   # rows in two units: only d/s has a meaning
        o = T[k]; g = lambda x: o.get(x, float('nan'))
        print(f"{r[0]:2d} {k:18s} {r[4]}{r[5]}{r[6]} n {o['n']:6d}/{o['groups']:5d} med {o['median']:+9.4f} [{o['med_lo']:+.4f},{o['med_hi']:+.4f}] S {o['S']:8.4f} s {o['med_s']:8.4f} >2,3,5 {100*g('gt2'):5.1f} {100*g('gt3'):5.1f} {100*g('gt5'):5.1f} q68 {g('q68'):5.2f} [{g('q68_lo'):.2f},{g('q68_hi'):.2f}] q95 {g('q95'):5.2f} [{g('q95_lo'):.2f},{g('q95_hi'):.2f}] nu {g('nu'):.1f} sig {g('sig'):.2f}", flush=True)
    json.dump({k: {a: None if isinstance(v, float) and v != v else v for a, v in o.items()} for k, o in T.items()}, open(O / 'table.json', 'w'), indent=1, allow_nan=False); np.savez_compressed(O / 'pulls.npz', **PULL); json.dump(PART, open(O / 'partial.json', 'w'), indent=1)
