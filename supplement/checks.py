"""Comparison of cross-checks and repeats, sensitivity, power, ties, one-sided laws, patterns and seals. Writes out/checks.json"""
import csv, json, collections, hashlib
from itertools import combinations
import numpy as np
from scipy.stats import beta, binomtest, fisher_exact, wilcoxon, norm, nct, t as tdist
from scipy.optimize import minimize, brentq
from census import R, H, I, O, FULL, WITHHELD, PARTIAL, where, note, ref, complete, get, load, sub, stat, grow, boot, mad, num
dd = collections.defaultdict; T = json.load(open(O / 'table.json')); C = {}
def rd(f): return list(csv.DictReader(open(where(f), encoding='utf-8'), delimiter='\t'))
def say(k, v): C[k] = v; print(k, '=', json.dumps(v, default=lambda x: round(float(x), 5)), flush=True)
def skip(k, why): C[k] = ref('checks.json')[k]; C.setdefault('taken_from_reference', []).append(k); note(f'checks.py, "{k}": {why}; the printed values are taken from reference/checks.json')
r3 = lambda x: float(f'{float(x):.6g}'); r6 = lambda x: float(f'{float(x):.7g}'); rng = np.random.default_rng(7); N_ = {k: R[k][0] for k in R}
L1 = [k for k in R if R[k][6] == 'p' and R[k][4] == 'L']; T1 = [k for k in R if R[k][6] == 'p' and R[k][4] == 'T']; CO = [k for k in R if R[k][6] == 'c']; key = {v: k for k, v in N_.items()}
def pulls(k, err='s'):
    D = get(k); m = np.isfinite(D[err]) & (D[err] > 0) & np.isfinite(D['s']); return D['d'][m] / D[err][m], D['grp'][m]
HERE = {k: complete(k) for k in R}; P = {k: pulls(k) for k in R if HERE[k]}; ZZ = (1, 2, 3, 5, 10); share = lambda p: np.array([np.mean(abs(p) > z) for z in ZZ])
def summary(k):
    """what the comparisons below need of a relation: shares beyond z under each rule, no rows"""
    p, g = P[k]; d = dd(list); [d[x].append(v) for x, v in zip(g, p)]; c = np.array([share(np.array(v)) for v in d.values()]); s2 = pulls(k, 's2')[0] if k not in ('S_orbits', 'S_central', 'S_third_law') else p
    o = dict(n=len(p), share=share(p), cluster_sum=c.sum(0), clusters=len(c), share_s2=share(s2), share_nonzero=share(p[p != 0]), inside=[np.mean(abs(p) <= z) for z in (1.35, 4.0)], share_8=float(np.mean(abs(p) > 8)))
    if R[k][7] == 'ln': o['above_2'] = int((abs(get(k)['d']) > 2).sum())   # differences of logarithms above 2: Table III sets them aside before input/ in 22, 23 and 29
    if k == 'S_pulsars': D = get(k); eh = {x['component']: float(x['timing_error']) for x in rd('V_hobbs.tsv')}; e18 = np.array([eh[x] for x in D['obj']]); o['share_half_timing_error'] = share(D['d'] / np.sqrt(D['s']**2 - .75 * e18**2))
    return {a: b.tolist() if isinstance(b, np.ndarray) else b for a, b in o.items()}
A_ = {k: summary(k) if HERE[k] else ref('summaries.json')[k] for k in L1 + T1 + CO + [q for q in R if R[q][6] == 'o']}
if any(not v for v in HERE.values()): note('checks.py: comparison of cross-checks and repeats, power, sensitivity and percentiles use, for relations ' + ', '.join(str(N_[k]) for k in R if not HERE[k]) + ', the shares beyond z in reference/summaries.json instead of rows')
json.dump({k: A_[k] for k in WITHHELD + PARTIAL if k in A_}, open(O / 'summaries.json', 'w'), indent=1)
S0 = {k: np.array(A_[k]['share']) for k in R}
say('differences of logarithms above 2, by relation', {N_[k]: A_[k]['above_2'] for k in R if A_[k].get('above_2')})

# ---- 1 the main comparison
def draw(ks, n=60000): a = np.array([S0[k] for k in ks]); return a[rng.integers(len(a), size=(n, len(a)))].mean(1)
a, b = np.array([S0[k] for k in L1]), np.array([S0[k] for k in T1]); da, db = draw(L1), draw(T1); ci = lambda x: [[r3(v) for v in q] for q in np.percentile(x, [2.5, 97.5], axis=0)]
say('shares cross', dict(zip(ZZ, map(r3, a.mean(0))))); say('shares repeat', dict(zip(ZZ, map(r3, b.mean(0))))); say('shares compiled', dict(zip(ZZ, map(r3, np.mean([S0[k] for k in CO], 0)))))
say('range cross', ci(da)); say('range repeat', ci(db)); say('difference', dict(value=[r3(x) for x in a.mean(0) - b.mean(0)], ci=ci(da - db))); say('median relation, cross and repeat', [[r3(x) for x in np.median(q, 0)] for q in (a, b)])
# relations 10 and 11 share stars, 12 and 13 pairs of stars, 4 and 6 channels of the same particles: draw each of these families as one unit
fam = [[k for k in L1 if N_[k] in q] for q in ((4, 6), (10, 11), (12, 13))]; fam += [[k] for k in L1 if N_[k] not in (4, 6, 10, 11, 12, 13)]; fs, fn = np.array([sum(S0[k] for k in f) for f in fam]), np.array([len(f) for f in fam]); ix = np.random.default_rng(11).integers(len(fam), size=(60000, len(fam)))
say('difference, 4 with 6, 10 with 11 and 12 with 13 drawn together', dict(units=len(fam), ci=ci(fs[ix].sum(1) / fn[ix].sum(1)[:, None] - db)))
# ---- 1b rows still misread in the four relations read by rules (2, 15, 16, 17): random samples judged at the raw records, and what their share can do to the difference
LEFT = {2: (282, 2), 15: (132, 12), 16: (657, 94), 17: (889, 45)}   # rows of the first run that the second reading left out: how many, and how many of them lie beyond two errors
def residual():
    J = dd(list); [J[int(r['relation']), r['part']].append(r) for r in rd2]; cp = lambda x, n: [0. if x == 0 else float(beta.ppf(.025, x, n - x + 1)), 1. if x == n else float(beta.ppf(.975, x + 1, n - x))]
    o = {}; lo, hi, mid = dict(S2), dict(S2), dict(S2)
    for q in (2, 15, 16, 17):
        k = key[q]; n = A_[k]['n']; b2 = S2[k] * n; v = {}
        for part in ('kept', 'left out'):
            L = J[q, part]; w, u = (sum(r['verdict'] == x for r in L) for x in ('wrong', 'undecided')); v[part] = dict(sample=len(L), wrong=w, undecided=u, beyond_2=sum(r['verdict'] != 'right' and float(r['abs_d_over_s']) > 2 for r in L), ci=[r3(x) for x in cp(w + u, len(L))])
        f, g = v['kept']['ci'][1], v['left out']['ci'][1] * LEFT[q][0]                    # upper limits: share of rows kept in error, number of rows left out in error
        far, near = min(g, LEFT[q][1]), min(g, LEFT[q][0] - LEFT[q][1])      # of the rows left out: at most so many beyond and within two errors can come back
        hi[k] = (b2 + far) / (n * (1 - f) + far); lo[k] = b2 / (n + near)     # assumed, as seen in the sample: rows kept in error lie within two errors. Highest: all of them leave, only distant rows come back; lowest: none leaves, only close rows come back
        f, g = (v[p]['wrong'] + v[p]['undecided'] for p in ('kept', 'left out')); g *= LEFT[q][0] / v['left out']['sample']; mid[k] = (b2 * (1 if v['kept']['beyond_2'] == 0 else 1 - v['kept']['beyond_2'] / v['kept']['sample'] / S2[k]) + v['left out']['beyond_2'] * LEFT[q][0] / v['left out']['sample']) / (n * (1 - f / v['kept']['sample']) + g)
        o[str(q)] = dict(v, share=r3(S2[k]), lowest=r3(lo[k]), at_the_observed_shares=r3(mid[k]), highest=r3(hi[k]))
    M = lambda c, t: float(np.mean([c[k] for k in L1]) - np.mean([t[k] for k in T1])); o['difference'] = dict(printed=r3(M(S2, S2)), at_the_observed_shares=r3(M(mid, mid)), lowest=r3(M(lo, hi)), highest=r3(M(hi, lo))); return o
rd2 = list(csv.DictReader(open(H / 'second_reading/residual_sample.tsv', encoding='utf-8'), delimiter='\t')); S2 = {k: float(S0[k][1]) for k in R}; RES = residual(); say('rows still misread in 2, 15, 16 and 17', RES)
own = np.random.default_rng(20270117)   # a stream of its own: the ranges above and below stay as they are
for nm, n in (('2', (2,)), ('15, 16 and 17', (15, 16, 17)), ('2, 15, 16 and 17', (2, 15, 16, 17))):
    x, y = (np.array([S2[k] for k in ks if N_[k] not in n]) for ks in (L1, T1)); z = x[own.integers(len(x), size=(60000, len(x)))].mean(1) - y[own.integers(len(y), size=(60000, len(y)))].mean(1); say('main comparison without relations ' + nm, dict(relations=[len(x), len(y)], cross=r3(x.mean()), repeat=r3(y.mean()), difference=r3(x.mean() - y.mean()), ci=[r3(v) for v in np.percentile(z, [2.5, 97.5])]))
def power(j, target=.8):
    va, vb = a[:, j].var(ddof=1) / len(a), b[:, j].var(ddof=1) / len(b); se = np.sqrt(va + vb); df = (va + vb)**2 / (va**2 / (len(a) - 1) + vb**2 / (len(b) - 1)); c = tdist.ppf(.975, df)
    pw = lambda x: nct.sf(c, df, x / se) + nct.cdf(-c, df, x / se); return dict(se=r3(se), df=r3(df), detect80=r3(brentq(lambda x: pw(x) - target, se, 5 * se)), detect50=r3(brentq(lambda x: pw(x) - .5, .5 * se, 5 * se)), power_at_8=r3(pw(.08)), welch=[r3(a[:, j].mean() - b[:, j].mean() + s * c * se) for s in (-1, 1)])
say('power', {z: power(j) for j, z in enumerate(ZZ) if z in (2, 3, 5)})
say('counts', dict(two_sided=int(sum(T[k]['n'] for k in R)), usable_nominal=int(sum(A_[k]['n'] for k in L1 + T1)), cross_rows=int(sum(A_[k]['n'] for k in L1)), repeat_rows=int(sum(A_[k]['n'] for k in T1)), one_sided=dict(orbits=163685, optics=3441, magnets=46, periastron=113481, kratzer=536), total=int(sum(T[k]['n'] for k in R)) + 163685 + 3441 + 46 + 113481 + 536, relations=len(R) + 5))
allp = lambda ks: sum(S0[k] * A_[k]['n'] for k in ks) / sum(A_[k]['n'] for k in ks)
say('one row drawn from all rows, cross', [r3(x) for x in allp(L1)])

# ---- 2 sensitivity: rates beyond two, three, five errors; each row is a separate variant of the first one
SENS = []
def sens(name, l, t, src=None):
    src = src or S0; x, y = (np.mean([src[k] for k in ks], 0) for ks in (l, t)); SENS.append((name, len(l), len(t), *[r6(100 * v) for v in (x[1], y[1], x[1] - y[1], x[2], y[2], x[3], y[3])])); print('  %-62s %2d:%-2d  %5.1f %5.1f  %+5.1f | %5.2f %5.2f | %5.2f %5.2f' % SENS[-1], flush=True)
out_ = lambda ks, *n: [k for k in ks if N_[k] not in n]; mv = lambda *n: ([k for k in L1 if N_[k] not in n] + [k for k in T1 if N_[k] in n], [k for k in T1 if N_[k] not in n] + [k for k in L1 if N_[k] in n])
sens('all relations, as defined', L1, T1)
v1 = dict(S0); v1['S_orbits'] = share(pulls('S_orbits', 's2')[0])
for k, f in (('S_central', 'T_central'), ('S_third_law', 'T_third_law')): D = load(f); v1[k] = share(D['d'] / D['s2'])
sens('version 1: transverse residual without covariance (12, 13), error of e omitted (9)', L1, T1, v1)
tr = dict(S0)
for k, f in (('S_central', 'T_central'), ('S_third_law', 'T_third_law')): D = load(f); tr[k] = share(D['d'] / D['s'])
sens('transverse residual instead of angle in 12 and 13', L1, T1, tr)
sens('14 (radial speed) counted as repeat', *mv(14)); sens('2 and 14 counted as repeats', *mv(2, 14)); sens('14 and 20 exchanged', *mv(14, 20))
for f in ('nuclei', 'atoms', 'particles', 'crystals', 'stars', 'asteroids'): sens('without ' + f, [k for k in L1 if R[k][1] != f], [k for k in T1 if R[k][1] != f])
sens('only relations in the initial plans', [k for k in L1 if R[k][5] == 'F'], [k for k in T1 if R[k][5] == 'F']); sens('initial plans plus dated additions', [k for k in L1 if R[k][5] in 'FA'], [k for k in T1 if R[k][5] in 'FA'])
sens('one vote per cluster inside each relation', L1, T1, {k: np.array(A_[k]['cluster_sum']) / A_[k]['clusters'] for k in L1 + T1})
def pooled(name, x, y): SENS.append((name, len(L1), len(T1), *[r6(100 * v) for v in (x[1], y[1], x[1] - y[1], x[2], y[2], x[3], y[3])])); print('  ', SENS[-1])
pooled('every comparison one vote', allp(L1), allp(T1)); pooled('every cluster one vote', *(sum(np.array(A_[k]['cluster_sum']) for k in ks) / sum(A_[k]['clusters'] for k in ks) for ks in (L1, T1)))
sens('without 7, 8, 20 (error scale incomplete)', out_(L1, 7, 8, 20), out_(T1, 7, 8, 20)); sens('without 2, 7, 8, 20', out_(L1, 2, 7, 8, 20), out_(T1, 2, 7, 8, 20))
s2 = {k: np.array(A_[k]['share_s2']) for k in L1 + T1}; sens('errors enlarged as in our first run', L1, T1, s2)
sens('exact zeros dropped', L1, T1, {k: np.array(A_[k]['share_nonzero']) for k in L1 + T1})
h18 = np.array(A_['S_pulsars']['share_half_timing_error']); sens('timing errors in 18 halved (their definition is unclear)', L1, T1, {**S0, 'S_pulsars': h18})
sens('without relations 2, 5, 9 to 17 and 19 (relation 1 still uses ENSDF)', out_(L1, 2, 5, 9, 10, 11, 12, 13, 14), out_(T1, 15, 16, 17, 19))
Q_all = []; L_ = dd(list)
for r in rd('P_lifetimes.tsv'): L_[(r['nuclide'], r['level'])].append((r['data_set'], np.log(float(r['half_life_s'])), float(r['relative_error'])))
for v in L_.values(): Q_all += [(x[1] - y[1]) / np.hypot(x[2], y[2]) for x, y in combinations(v, 2) if x[0] != y[0]]   # relation 16 with equal values kept
# rules written before the first look, and a test that was run and left out: counts from input/history_counts.tsv (build_history.py)
HC = {(r['relation'], r['rule']): (int(r['n']), np.array([int(r[f'beyond_{z}']) for z in (1, 2, 3, 5, 8, 10)])) for r in rd('history_counts.tsv')}; hs = lambda a, b_: HC[a, b_][1] / HC[a, b_][0]; five = lambda x: x[[0, 1, 2, 3, 5]]
G1, P1, P2, O1, O2 = ('9', 'first rule: all giants, parallax as printed'), ('12', 'first rule: every pair whose angle has an error below 15 degrees'), ('13', 'first rule: the same pairs as in 12'), ('9', "first rule: all giants, but parallax corrected by the archive's estimate of its bias"), ('13', 'first rule read another way: own angle with an error below 15 degrees')
E48 = hs('left out: inclination of eclipsing stars', 'equal periods within 2 per cent as planned, no geometric allowance'); E74 = np.array([np.nan, 17 / 74, 7 / 74, 0, 0, 0])   # 74 entries: count and shares (23, 9.5, 0 per cent) of the first report
FR = {**S0, key[9]: five(hs(*G1)), key[12]: five(hs(*P1)), key[13]: five(hs(*P2))}; X_ = {**S0, 'e48': five(E48), 'e74': five(E74)}
sens('9, 12 and 13 selected by the rules written before the first look', L1, T1, FR); sens('eclipsing stars as a 15th cross-check, the 74 of the first run', L1 + ['e74'], T1, X_); sens('eclipsing stars as a 15th cross-check, the 48 that meet the written rule', L1 + ['e48'], T1, X_)
C['sensitivity'] = SENS
def spread(src, l, t=T1, j=1):
    """difference beyond two errors (j = 1) or another threshold of ZZ with the interval from resampling the relations (the draws of the main comparison) and the Welch interval"""
    g_ = np.random.default_rng(7); x, y = (np.array([float(np.atleast_1d(src[k])[min(j, len(np.atleast_1d(src[k])) - 1)]) for k in ks]) for ks in (l, t)); q = x[g_.integers(len(x), size=(60000, len(x)))].mean(1) - y[g_.integers(len(y), size=(60000, len(y)))].mean(1); va, vb = x.var(ddof=1) / len(x), y.var(ddof=1) / len(y); h_ = tdist.ppf(.975, (va + vb)**2 / (va**2 / (len(x) - 1) + vb**2 / (len(y) - 1))) * (va + vb)**.5; m_ = x.mean() - y.mean()
    return dict(cross=r3(x.mean()), repeat=r3(y.mean()), difference=r3(m_), ci=[r3(v) for v in np.percentile(q, [2.5, 97.5])], welch=[r3(m_ - h_), r3(m_ + h_)])
S8 = {k: float(A_[k]['share_8']) for k in L1 + T1}; pc_ = lambda *k: [HC[k][0], int(HC[k][1][1]), r3(HC[k][1][1] / HC[k][0])]
say('history', {'9, 12, 13 by the rules written before the first look': spread(FR, L1), 'the same, parallax corrected in 9': spread({**FR, key[9]: five(hs(*O1))}, L1), 'the same, parallax corrected in 9 and own angle in 13': spread({**FR, key[9]: five(hs(*O1)), key[13]: five(hs(*O2))}, L1), 'only 9': spread({**S0, key[9]: FR[key[9]]}, L1), 'only 12': spread({**S0, key[12]: FR[key[12]]}, L1), 'only 13': spread({**S0, key[13]: FR[key[13]]}, L1), '9, 12, 13 by the first rules and the 48 eclipsing stars': spread({**FR, 'e48': X_['e48']}, L1 + ['e48']), 'with 74 eclipsing stars': spread(X_, L1 + ['e74']), 'with 48 eclipsing stars': spread(X_, L1 + ['e48']),
    'without the limits of 10, 11 and 14': spread({**S0, key[10]: five(hs('10', 'no limit on the errors of the two times')), key[11]: five(hs('11', 'no limit on errors, duration and depth of the eclipses')), key[14]: five(hs('14', 'single stars of every brightness'))}, L1), 'the same three by the first rules, beyond 1, 3, 5, 10 errors': [spread(FR, L1, j=j_) for j_ in (0, 2, 3, 4)], 'the same three by the first rules, beyond eight errors': spread({**S8, **{key[q_]: float(hs(*r_)[4]) for q_, r_ in ((9, G1), (12, P1), (13, P2))}}, L1), 'without any star': spread(S0, [k for k in L1 if R[k][1] != 'stars'], [k for k in T1 if R[k][1] != 'stars']), 'equal lifetimes kept in 16': spread({**S0, key[16]: np.array([0, np.mean(abs(np.array(Q_all)) > 2), 0, 0, 0])}, L1), 'only the splittings of the plan in 3': spread({**S0, key[3]: five(hs('3', 'only the splittings L2-L3 and L1-L3 named in the plan'))}, L1),
    'beyond eight errors, relations as defined': spread(S8, L1), 'beyond two errors, relation, n, share': [[*k, *pc_(*k)] for k in HC],
    '13 relations of liquids and crystals, mean share beyond two errors': dict(printed=r3(np.mean([S0[k][1] for k in CO])), allowances_of_the_first_run_in_22_31_32=r3(np.mean([(A_[k]['share_s2'] if N_[k] in (22, 31, 32) else S0[k])[1] for k in CO])), second_program_in_21_25_26_27_29_30=r3(np.mean([share(load('D_' + k[2:])['d'] / load('D_' + k[2:])['s'])[1] if N_[k] in (21, 25, 26, 27, 29, 30) else S0[k][1] for k in CO])), counts_22_31_32={str(N_[k]): [round(A_[k]['n'] * A_[k][q_][1]) for q_ in ('share_s2', 'share')] + [A_[k]['n']] for k in CO if N_[k] in (22, 31, 32)}),
    'inside one field: nuclei, stars': [[r3(np.mean([S0[k][1] for k in L1 if R[k][1] == f_])), r3(np.mean([S0[k][1] for k in T1 if R[k][1] == f_]))] for f_ in ('nuclei', 'stars')], 'weak lines in neutron capture, first and corrected pairs': [[r_['pairs'], int(r_['positive']), int(r_['levels']), float(r_['one_sided_p'])] for r_ in rd('history_weak_lines.tsv')]})
less = lambda *n: [np.mean([S0[k] for k in out_(ks, *n)], 0) for ks in (L1, T1)]
for nm, n in (('without 3 and 8 (X-ray loops, mineral densities)', (3, 8)), ('only relations whose rows are in the package (without 1, 3, 8, 18, 19)', (1, 3, 8, 18, 19))): x, y = less(*n); say('main comparison ' + nm, dict(relations=[len(out_(L1, *n)), len(out_(T1, *n))], cross=r3(x[1]), repeat=r3(y[1]), difference=r3(x[1] - y[1]), medians=[r3(np.median([T[k][q] for k in out_(L1 + T1, *n)])) for q in ('q68', 'q95')]))

# ---- 3 percentiles of |d|/s
def perc(ks, name):
    x, y = (np.array([T[k][q] for k in ks]) for q in ('q68', 'q95')); ix = rng.integers(len(ks), size=(20000, len(ks))); cv = [np.mean([A_[k]['inside'][i] for k in ks]) for i in (0, 1)]
    say(name, dict(n=len(ks), q68=r3(np.median(x)), q68_ci=[r3(v) for v in np.percentile(np.median(x[ix], 1), [2.5, 97.5])], q95=r3(np.median(y)), q95_ci=[r3(v) for v in np.percentile(np.median(y[ix], 1), [2.5, 97.5])], loo=[r3(f([np.median(np.delete(x, i)) for i in range(len(x))])) for f in (min, max)], inside=[r3(v) for v in cv], above1=int((x > 1).sum()), lower_above1=int(sum(T[k]['q68_lo'] > 1 for k in ks)), upper_below1=[N_[k] for k in ks if T[k]['q68_hi'] < 1]))
perc(L1 + T1, 'percentiles nominal'); perc(L1, 'percentiles cross'); perc(T1, 'percentiles repeat'); perc(CO, 'percentiles compiled'); perc(list(R), 'percentiles all'); perc(out_(L1 + T1, 7, 8, 20), 'percentiles without 7, 8, 20')
say('student, nominal', [r3(np.median([T[k]['nu'] for k in L1 + T1])), r3(np.median([T[k]['sig'] for k in L1 + T1]))])
w = {}
for k in ('A_branching', 'M_freezing'):
    if not HERE[k]: w[k] = ref('checks.json')['concentration'][k]; note(f'checks.py, "concentration" of {k}: taken from reference/checks.json'); continue
    p, g = P[k]; c = collections.Counter(g[abs(p) > 5]); s = np.cumsum(sorted(c.values(), reverse=True)); w[k] = [int((abs(p) > 5).sum()), int(np.searchsorted(s, s[-1] / 2) + 1), len(set(g))]
say('concentration', w)
say('second program', {k: [r3(T['M_' + k]['q68']), r3(stat(load('D_' + k), False)['q68'])] for k in ('compress', 'triple_p', 'triple_H', 'freezing', 'diffusivity', 'excess_cp')})
if HERE['A_be2']: D = get('A_be2'); say('E2: with floors and scale factors, without', [r3(grow(D['d'] / D['s2'])[0]), r3(T['A_be2']['q68'])])
else: skip('E2: with floors and scale factors, without', 'relation 1 is not here')
D = get('A_masses'); X = np.array([v.split(';') for v in D['x']]); p = D['d'] / D['s']; u = X[:, 2] == '1'; nm = X[:, 1] != 'mass'; g = lambda m: dict(n=int((m & np.isfinite(p)).sum()), q68=r3(grow(p[m])[0]), shares=[r3(v) for v in share(p[m & np.isfinite(p)])[1:4]])
say('masses', dict(used=g(u), unused=g(~u), not_mass=g(nm), mass_rows=int((~nm).sum()), used_with_enlarged_error=int((u & np.isfinite(p) & (abs(D['s'] / D['s2'] - 1) > 1e-6)).sum())))
say('alpha rows without a printed level error', [int((get('A_alpha')['x'] == '1').sum()), r3(grow((get('A_alpha')['d'] / get('A_alpha')['s'])[get('A_alpha')['x'] == '0'])[0])])

D = sub(get('A_lifetime'), abs(get('A_lifetime')['d']) <= 2); say('lifetimes under the rule of Table III (differences above 2 set aside): pairs, share beyond two errors', [len(D['d']), r3(np.mean(abs(D['d'] / D['s']) > 2))])

# ---- 4 ties among lifetimes, keys of sources
L = dd(list)
for r in rd('P_lifetimes.tsv'): L[(r['nuclide'], r['level'])].append((r['data_set'], np.log(float(r['half_life_s'])), float(r['relative_error'])))
Q = dd(list); un = [0, 0]
for v in L.values():
    for x, y in combinations(v, 2):
        if x[0] == y[0]: continue
        p = (x[1] - y[1]) / np.hypot(x[2], y[2]); tie = abs(x[1] - y[1]) < 1e-6; same = abs(x[2] / y[2] - 1) < 1e-6; Q['all'].append(p); un[0] += tie; un[1] += tie and not same
        if not (tie and same): Q['drop equal value and equal error'].append(p)
        if not tie: Q['drop equal value (used here)'].append(p)
    seen = []
    for x in v:
        if not any(abs(x[1] - y[1]) < 1e-6 for y in seen): seen.append(x)
    Q['collapse equal values of a level first'] += [(x[1] - y[1]) / np.hypot(x[2], y[2]) for x, y in combinations(seen, 2) if x[0] != y[0]]
say('lifetime rules', {k: [len(v), r3(grow(np.array(v))[0]), r3(np.mean(abs(np.array(v)) > 2))] for k, v in Q.items()}); say('ties', un)
J = [r for r in rd('P_identical.tsv')]; st = [float(r['steps_of_last_place']) for r in J if r['same_place'] == '1']; say('lifetimes printed to the same place', dict(pairs=len(J), ties=sum(x == 0 for x in st), one_step=sum(abs(x - 1) < .01 for x in st), two_steps=sum(abs(x - 2) < .01 for x in st), ties_with_same_error=sum(r['same_error'] == '1' for r in J if r['same_place'] == '1' and float(r['steps_of_last_place']) == 0)))
KY = dd(list); [KY[r['relation']].append(r) for r in rd('P_keys.tsv')]
say('source keys (pairs, one side without key, common key)', {k: [len(v), sum(not r['keys_1'] or not r['keys_2'] for r in v), sum(bool(set(r['keys_1'].split(',')) & set(r['keys_2'].split(',')) - {''}) for r in v)] for k, v in KY.items()})
if where('P_loops.tsv') is None: skip('loops with a common source', 'X-ray lines are not here (fetch.py xray)')
else: say('loops with a common source', [sum(r['common'] == '1' for r in rd('P_loops.tsv')), len(rd('P_loops.tsv'))])
inn = lambda x, y: [len(set(get(x)['obj']) & set(get(y)['obj'])), len(set(get(x)['obj']))]; say('stars of 11 in 10, of 13 in 12', [inn('S_eclipse_spacing', 'S_eclipse_clock'), inn('S_third_law', 'S_central')])
p = P['A_energy'][0]; q_ = abs(P['A_branching'][0]); say('energies: exact zeros, q68 without them', [int((p == 0).sum()), r3(grow(p[p != 0])[0])]); say('branching near zero', [r3(np.mean(q_ < .05)), r3(2 * norm.cdf(.05) - 1), r3(2 * norm.cdf(.05 / T['A_branching']['q68']) - 1)])

# ---- 5 one-sided laws
Z = np.load(where('X_orbits_bound.npz')); d, s, s0, G, col = (Z[k].astype(float) for k in ('d', 's', 's_without_e', 'G', 'col')); p = d / s
cnt = lambda p: [int((p > z).sum()) for z in (3, 4, 5)]; big = (p > 4) & (d > .15); b10 = G < 10
say('orbit in light above the velocity orbit', dict(n=len(d), above_3_4_5=cnt(p), version_1=cnt(d / s0), above_4_and_log_015=int(big.sum()), above_4_and_ratio_115=int(((p > 4) & (np.expm1(d) > .15)).sum()), hot=[int((big & b10 & (col < .4)).sum()), int((b10 & (col < .4)).sum())], cool=[int((big & b10 & (col > 1)).sum()), int((b10 & (col > 1)).sum())]))
D = load('X_optics'); ab = np.nan_to_num(D['b']) >= 1e-3; dn, sg, rel = abs(D['d']), D['s'], abs(D['a']); say('optics', dict(transparent=[int((~ab).sum()), int(((dn >= .01) & (dn > 4 * sg) & ~ab).sum())], absorbing=[int(ab.sum()), int(((rel >= .03) & (dn > 4 * sg) & ab).sum())], no_absorption_given=(lambda no: [int(no.sum()), int((no & (dn >= .01) & (dn > 4 * sg) & ~ab).sum())])(D['x'] == 'none given')))
D = load('X_magnets_bound'); p = D['d'] / D['s']; say('magnets bound', [int((p > 3).sum()), len(p)]); Z = np.load(where('X_periastron.npz')); w_, half_B = Z['w'].astype(float), (Z['source_id'] // 128) % 2 == 1; sun_like = half_B & (Z['bp_rp'] > .5) & (Z['bp_rp'] < 1) & (Z['P'] < 2)
se_ = lambda f, m: r3(f(w_[m]).std(ddof=1) / m.sum()**.5); al_ = np.ones(len(w_), bool); say('periastron', dict(n=len(w_), sin=r3(np.sin(w_).mean()), err=r3(1 / np.sqrt(2 * len(w_))), cos=r3(np.cos(w_).mean()), cos_err_rows=se_(np.cos, al_), half_B=int(half_B.sum()), half_B_sin=r3(np.sin(w_[half_B]).mean()), half_B_sun_like_below_2_d=[int(sun_like.sum()), r3(np.cos(w_[sun_like]).mean()), r3(1 / np.sqrt(2 * sun_like.sum())), se_(np.cos, sun_like)], half_B_rest_cos=r3(np.cos(w_[half_B & ~sun_like]).mean())))
if where('A_kratzer.tsv') is None: skip('kratzer', 'molecular constants of the NIST WebBook are not here')
else: D = load('A_kratzer'); say('kratzer', dict(n=len(D['d']), S=r3(mad(D['d'])), beyond_factor_5=int((abs(D['d']) > np.log(5)).sum()), of_these_within_12_per_cent_of_a_power_of_ten=(lambda q: int((q <= .12).sum()))(q12 := (lambda d: np.sort(abs(np.exp(d - np.log(10) * np.round(d / np.log(10))) - 1)))(D['d'][abs(D['d']) > np.log(5)])), the_next_one_is_off_by=r3(q12[q12 > .12][0])))

# ---- 6 patterns and seals
F_ = [r for r in rd('P_flow.tsv')]; exc = lambda r: (float(r['forced']) - float(r['slope_rel_per_100MPa'])) / float(r['kT_per_100MPa']); fl = dd(lambda: dd(list)); ff = [r for r in F_ if r['method'] == 'Flow calorimetry']
for r in ff:
    k = (r['system'], r['doi_cp'])
    if r['group'] == '1': fl['group'][k].append(exc(r)); r['doi_density'] != r['doi_cp'] and fl['group, other density paper'][k].append(exc(r))
    else: fl['others'][k].append(exc(r))
o = {}
for n, q in fl.items(): m = np.array([np.median(v) for v in q.values()]); o[n] = dict(sets=len(m), positive=int((m > 0).sum()), papers=len({k[1] for k in q}), mean=r3(m.mean()), median=r3(np.median(m)), rng=[r3(m.min()), r3(m.max())])
def sealed(which, h):
    q = dd(list); [q[(r['system'], r['doi_cp'], r['T'])].append(r) for r in F_ if r['kind'] == 'pure' and r['half'] == h and which(r['method'])]; z = dd(list)
    for (n, c, _), v in q.items(): z[(n, c)].append((np.median([float(r['forced']) for r in v]) - float(v[0]['slope_rel_per_100MPa']), np.median([float(r['kT_per_100MPa']) for r in v])))
    m = np.array([np.median([x[0] for x in v]) / np.median([x[1] for x in v]) for v in z.values()]); return [int((m > 0).sum()), len(m), r3(np.median(m))]
is_flow = lambda m: m == 'Flow calorimetry'
o['sealed half, method level: flow; DSC'] = [sealed(is_flow, 'B'), sealed(lambda m: 'DSC' in m, 'B')]   # positive, liquid-paper sets, median; the forecast named DSC as the control
o['sealed half, all methods but flow together (the control as first recorded)'] = sealed(lambda m: not is_flow(m), 'B'); o['sealed half, distinct pure liquids in the flow sets'] = len({r['system'] for r in F_ if r['kind'] == 'pure' and r['half'] == 'B' and is_flow(r['method'])}); say('flow calorimetry', o)
D = get('A_masses'); X = [v.split(';') for v in D['x']]; isb = np.array([x[1] in ('\u03b2\u2212', '\u03b2+') for x in X]); fg = np.array([x[3] for x in X]); yr = np.array([float(x[0]) for x in X]); be = {}
for nm, fs in (('UBCF', 'UBCF'), ('U', 'U')):
    for lo, hi in ((3000, 6000), (6000, 1e9)): q_ = D['d'][isb & (yr >= 1980) & (yr <= 1996) & np.isin(fg, list(fs)) & (D['a'] > lo) & (D['a'] <= hi)]; be[f'{nm} {lo/1000:g}'] = [int((q_ < 0).sum()), len(q_), r3(np.median(q_))]
say('beta', be)
for h in 'AB':
    q = dd(list); [q[g_].append(v) for g_, v, i_ in zip(D['grp'], D['d'], isb) if i_ and v != 0 and (int(hashlib.sha1(g_.encode()).hexdigest()[0], 16) < 8) == (h == 'A')]; v = np.array([np.median(z) for z in q.values()]); v = v[v != 0]; say('beta, medians per decay, half ' + h, [int((v > 0).sum()), len(v), r3(binomtest(int((v > 0).sum()), len(v), alternative='less').pvalue)])
# shifts of the parent mass, a proxy: the energy of the decay also depends on the daughter
u = np.array([float(r['shift'].split()[0]) for r in rd('P_newmasses.tsv')[:14]]); say('new parent masses higher, lower, all', [int((u > 0).sum()), int((u < 0).sum()), len(u)])
if where('P_xraylines.tsv') is None: skip('xray', 'X-ray lines are not here (fetch.py xray)'); n_ = C['xray']['elements']; rng.integers(n_, size=(8000, n_))   # keeps the later ranges as printed
else:
    XL = rd('P_xraylines.tsv'); q_ = abs(np.array([(float(r['direct_eV']) - float(r['theory_eV'])) / np.hypot(float(r['err']), float(r['err_theory'])) for r in XL])) > 3; al = np.array([r['allowed'] == '1' for r in XL]); hf = np.array([r['half'] for r in XL]); el = np.array([r['element'] for r in XL]); f = lambda m: [int((q_ & ~al & m).sum()), int((~al & m).sum()), int((q_ & al & m).sum()), int((al & m).sum())]; tt = np.ones(len(XL), bool); E_ = np.array([f(el == e) for e in sorted(set(el))]); bs = E_[rng.integers(len(E_), size=(8000, len(E_)))].sum(1)
    say('xray', dict(elements=len(E_), all=f(tt), A=f(hf == 'A'), B=f(hf == 'B'), gap=[r3(v) for v in np.percentile(100 * (bs[:, 0] / bs[:, 1] - bs[:, 2] / bs[:, 3]), [2.5, 97.5])]))
cp = {}
for nm, f in (('discovery', lambda r: r['new'] == '0'), ('discovery, 5 fs to 1 ps', lambda r: r['new'] == '0' and float(r['fs']) >= 5), ('new', lambda r: r['new'] == '1')):
    v = [r for r in rd('P_capture.tsv') if f(r)]; d = np.array([float(r['ln_capture_over_others']) for r in v]); by = dd(list); [by[r['nuclide']].append(x) for r, x in zip(v, d)]; q = list(by.values()); bs = [np.median(np.concatenate([q[i] for i in rng.integers(len(q), size=len(q))])) for _ in range(4000)]; cp[nm] = dict(short=int((d < 0).sum()), n=len(d), nuclides=len(q), per_cent=r3(100 * np.expm1(np.median(d))), ci=[r3(100 * np.expm1(x)) for x in np.percentile(bs, [2.5, 97.5])], wilcoxon=r3(wilcoxon(d, alternative='less').pvalue))
say('proton capture', cp)
GL = [r for r in rd('P_glaciers.tsv') if np.isfinite(num(r['winter']))]; land = lambda r: r['calving'] == '0' and r['slip'] == '0'; gl = {}
for nm, f in (('seal to the letter, half B, below 0.8', lambda r: r['half'] == 'B' and num(r['winter']) < .8), ('land, dry', lambda r: land(r) and num(r['winter']) < .8), ('land, dry, half B', lambda r: land(r) and r['half'] == 'B' and num(r['winter']) < .8), ('land, dry, no calibration remark', lambda r: land(r) and num(r['winter']) < .8 and r['calibration_remark'] == '0'), ('land, snowy', lambda r: land(r) and num(r['winter']) >= .8)):
    d = np.array([float(r['diff']) for r in GL if f(r)]); se = 1.25 * mad(d) / len(d)**.5; gl[nm] = dict(n=len(d), neg=int((d < 0).sum()), median=r3(np.median(d)), se=r3(se), ratio=r3(abs(np.median(d)) / se))
say('glaciers', gl)
# random intercepts for density paper, name of its first author (column x) and liquid, restricted maximum likelihood, 100 d; with the cut |100 d| < 15 and with all rows
D = get('M_compress'); y_all = 100 * D['d']; ok = abs(y_all) < 15; y = y_all[ok]; lab = {'first-author name': D['x'][ok], 'liquid': D['obj'][ok], 'paper': D['grp'][ok]}; n = len(y); M_ = {k: (v[:, None] == v[None, :]).astype(float) for k, v in lab.items()}; ks = ['first-author name', 'liquid', 'paper']
def nll(t): V = np.eye(n) * np.exp(2 * t[-1]) + sum(np.exp(2 * a) * M_[k] for a, k in zip(t, ks)); Lc = np.linalg.cholesky(V); a, b = np.linalg.solve(Lc, y), np.linalg.solve(Lc, np.ones(n)); mu = a @ b / (b @ b); return np.log(np.diag(Lc)).sum() + .5 * np.log(b @ b) + .5 * np.sum((a - mu * b)**2)
t0 = np.array([.3, .3, .3, .8]); r = minimize(nll, t0, method='Nelder-Mead', options=dict(maxiter=600, xatol=.003, fatol=.003, initial_simplex=[t0, *(t0 + d for d in np.diag([.6] * 4))])); say('compressibility, standard deviations of 100 d, rows with |100 d| < 15', dict(rows=len(y), **{k: r3(np.exp(v)) for k, v in zip(ks + ['rest'], r.x)}))
y = y_all; n = len(y); M_ = {k: (v[:, None] == v[None, :]).astype(float) for k, v in zip(ks, (D['x'], D['obj'], D['grp']))}   # all rows: variances as parameters, zero allowed, three starts
r = min((minimize(lambda v: nll(.5 * np.log(v + 1e-14)), np.square(s_), method='L-BFGS-B', bounds=[(0, None)] * 3 + [(1e-3, None)], tol=1e-10) for s_ in ([1., 1., 1., 6.], [0., 1., 0., 6.], [2., 2., 2., 2.])), key=lambda q: q.fun)
say('compressibility, standard deviations of 100 d, all rows', dict(rows=n, left_out_above=int((~ok).sum()), **{k: round(float(v)**.5, 2) for k, v in zip(ks + ['rest'], r.x)}))

# ---- 7 offsets common to all objects: median and 95 per cent range; not fit residuals only
say('offsets', {k: [r3(T[k]['median']), r3(T[k]['med_lo']), r3(T[k]['med_hi'])] for k in ('S_eclipse_clock', 'M_evaporation', 'M_compress', 'A_be2', 'S_orbits', 'S_central', 'S_third_law')})
z = {}
for k in ('M_compress', 'M_evaporation'):
    if not HERE[k]: z[k] = ref('checks.json')['one median per substance'][k]; note(f'checks.py, "one median per substance" of {k}: taken from reference/checks.json'); continue
    D = get(k); by = dd(list); [by[o_].append(x) for o_, x in zip(D['obj'], D['d'])]; v = np.array([np.median(q) for q in by.values()]); z[k] = [r3(np.median(v)), r3(1.2533 * mad(v) / len(v)**.5)]
say('one median per substance', z)
if not HERE['M_minerals']: skip('minerals below 2.89', 'relation 8 is not here')
else: D = load('M_minerals'); l_ = D['b'] < 2.89; say('minerals below 2.89', [int(l_.sum()), r3(np.median(D['d'][l_])), r3(1.2533 * mad(D['d'][l_]) / l_.sum()**.5)])
json.dump(C, open(O / 'checks.json', 'w'), indent=1, default=float)
with open(O / 'sensitivity.tsv', 'w') as h: h.write('rule\tcross-checks\trepeats\tcross >2\trepeat >2\tdifference\tcross >3\trepeat >3\tcross >5\trepeat >5\n'); [h.write('\t'.join(map(str, r)) + '\n') for r in SENS]
