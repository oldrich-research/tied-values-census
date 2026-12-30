"""Puts the two sides of every relation side by side, from the source tables, and writes input/<KEY>.tsv.

usage: build.py FOLDER SECOND [names]   rebuilds input/ from the intermediates and downloads listed in first_run/PROVENANCE.tsv
       FOLDER holds ATOMS, MATTER, CHEMISTRY, SKY of the first run; SECOND is written by second_reading/run.py and holds what the check of the sources
       corrected (relations 2, 7, 8, 15, 16, 17, 22). The corrections of relations 3, 8 (errors), 10 and 20 stand in this file, marked CORRECTED.

Columns of every file
  obj    object (level, compound, star ...)
  grp    cluster used for resampling: the nuclide, paper, star or molecule that several comparisons share
  d      side 1 minus side 2 (ln of the ratio where kind = ln)
  s      error of d from the errors printed in the source tables, nothing added
  s2     the same with the floors, scale factors or other enlargements the first run used (equal to s where there were none)
  a, b   the two sides, x  one further variable (year, density, weakness ...)
"""
import csv, sys, re, os, json, glob, pickle, hashlib, collections
import numpy as np
from pathlib import Path
U = Path(sys.argv[1]); SECOND = Path(sys.argv[2])
OUT = Path(__file__).resolve().parent / 'input'; OUT.mkdir(exist_ok=True)
A, M, C, S = (U / k for k in ('ATOMS', 'MATTER', 'CHEMISTRY', 'SKY')); A2, M2 = SECOND / 'ATOMS', SECOND / 'MATTER'   # A2, M2: corrected intermediates
PAIRS = A2 / 'work/r9_pairs.pkl'
csv.field_size_limit(10**9)
dd = collections.defaultdict
LOG = []

def F(x):
    try: return float(x)
    except (TypeError, ValueError): return np.nan
def rd(f, comment=False):
    with open(f, encoding='utf-8') as h: return list(csv.DictReader((l for l in h if not (comment and l[0] == '#')), delimiter='\t'))
def rc(f):
    with open(f, encoding='utf-8') as h: return list(csv.DictReader(h))
def q(*x): return float(np.sqrt(sum(v * v for v in x)))
def put(key, rows, note=''):
    rows = [r for r in rows if np.isfinite(r[2])]
    with open(OUT / f'{key}.tsv', 'w', encoding='utf-8') as h:
        h.write('obj\tgrp\td\ts\ts2\ta\tb\tx\n')
        for r in rows:
            r = list(r) + [''] * (8 - len(r))
            h.write('\t'.join(('%.7g' % v if isinstance(v, (float, np.floating)) else str(v).replace('\t', ' ').replace('\n', ' ')) for v in r) + '\n')
    LOG.append((key, len(rows), note)); print(f'{key:18s} {len(rows):7d}  {note}', flush=True)
def wm(v, s):
    v, s = np.asarray(v, float), np.asarray(s, float); w = 1 / s**2; m = (w * v).sum() / w.sum(); e = w.sum()**-.5
    b = np.sqrt((w * (v - m)**2).sum() / (len(v) - 1)) if len(v) > 1 else 1.
    return m, e, e * max(1, b)

# ---------------------------------------------------------------- atoms, nuclei, particles
def branching():
    out = []; cut = 0
    for r in rd(A2 / 'work/r1_pairs.tsv'):
        if r['derived'] != '0' or r['clsA'] in ('BEAM', 'NGR') or r['clsB'] in ('BEAM', 'NGR'): continue
        v = [F(r[k]) for k in ('RArefv', 'RAg', 'RBref', 'RBg')]; e = [F(r[k]) for k in ('dRAref', 'dRAg', 'dRBref', 'dRBg')]
        rel = [y / x for x, y in zip(v, e)]
        if max(rel) > .5: cut += 1; continue
        a, b = v[1] / v[0], v[3] / v[2]; s = q(*rel); weak = min(a, 1 / a, b, 1 / b)
        out.append((f"{r['nuc']} {r['Elev']} {r['Eg']}/{r['Eref']}", r['nuc'], np.log(a / b), s, q(s, .04), a, b, float(weak)))
    put('A_branching', out, f'{cut} pairs with an error above 50 % not used')

def be2():
    _, _, AD = pickle.load(open(A / 'work/r2_out.pkl', 'rb'))
    ST = {'CE', 'CE^*', 'EE', 'GG', 'MuonicX-ray'}; TI = {'DC', 'PB', 'TCS', 'Fast-Timing', 'TMC', 'Time-Delayed', 'RDM', 'RDDS', 'TRDM', 'RDM/ TDSA', 'TDSA/ RDM', 'TDSA', 'DSAM', 'DSA', 'RSM'}
    G = dd(lambda: {'S': [], 'T': []})
    for r in rd(A / 'work/be2_meas.tsv'):
        k = (int(r['A']), r['El'].upper())
        if 'Su' in r['com'] or 'Un' in r['com'] or k not in AD: continue
        E, cc = AD[k]
        if cc is None:
            if E <= 500: continue
            cc = 0.
        side = 'S' if r['method'] in ST else 'T' if r['method'] in TI else None
        if not side: continue
        B, tau = F(r['BE2']), F(r['tau'])
        if side == 'T' and tau > 0: lt, e = np.log(tau), (F(r['tlo']) + F(r['thi'])) / 2 / tau
        elif B > 0: lt, e = np.log(40.81e13 * E**-5. / (1 + cc) / B), (F(r['BE2lo']) + F(r['BE2hi'])) / 2 / B
        elif tau > 0: lt, e = np.log(tau), (F(r['tlo']) + F(r['thi'])) / 2 / tau
        else: continue
        if not 0 < e <= .6: continue
        G[k][side].append((lt, e))
    out = []; n = 0
    for k, g in G.items():
        if not g['S'] or not g['T']: continue
        n += len(g['S']) + len(g['T'])
        p = [wm([x[0] for x in g[z]], [x[1] for x in g[z]]) for z in 'ST']; u = [wm([x[0] for x in g[z]], [q(x[1], .02) for x in g[z]]) for z in 'ST']
        out.append((f'{k[0]}{k[1]}', f'{k[0]}{k[1]}', p[0][0] - p[1][0], q(p[0][1], p[1][1]), q(u[0][2], u[1][2]), np.exp(p[0][0]), np.exp(p[1][0]), len(g['S']) + len(g['T'])))
    put('A_be2', out, f'{n} measurements')

def alpha():
    D = dd(list); der = re.compile(r'from (the )?(e\(?level|level|q)|q\(\|a\)|calculat|deduc|from \|g|not observed|obscured|doublet|unresolved|assum|estimat|theor|by coin|from scheme', re.I)
    for r in rd(A2 / 'work/alpha.tsv'):
        seg = ' '.join(s for s in re.split(r'(?=\b(?:E|IA|HF|E,IA)\$)', r['com']) if not s.startswith(('IA$', 'HF$')))
        if der.search(seg) or r['q'] in ('?', 'S'): continue
        if re.search(r'E(\([^)]*\))?\$[^$]*(from Q|obtained from Q|calculated|from \|g|E\(level\) values)', r['gen']): r['bad'] = 1
        D[r['ds']].append(r)
    out = []; miss = 0
    for L in D.values():
        if len(L) < 2: continue
        for r in L:
            f = int(r['Ap']) / (int(r['Ap']) - 4.0026); r['Q'] = F(r['Ea']) * f + F(r['EL']); r['sa'] = F(r['dEa']) * f; r['I'] = np.nan_to_num(F(r['IA']))
        ref = max(L, key=lambda r: (r['I'] + 1e-9) / r['sa'])
        for r in L:
            if r is ref or r.get('bad'): continue
            e = [F(x['dEL']) for x in (r, ref)]; m = np.isnan(e).any(); miss += m; e1 = [0. if np.isnan(x) else x for x in e]; e2 = [1. if np.isnan(x) else x for x in e]
            out.append((f"{r['nuc']} {r['id']} {r['EL']}", r['nuc'] + r['id'], r['Q'] - ref['Q'], q(r['sa'], ref['sa'], *e1), q(r['sa'], ref['sa'], *e2), r['Q'], ref['Q'], int(m)))
    put('A_alpha', out, f'{miss} rows without a printed level error')

ELECTRONS = {61, 62, 64, 65, 66, 67, 70, 71, 72, 74, 78, 79}   # references of the data base that measured electron binding energies, not X-rays
def xray_table(f):
    """directly listed lines and edges of one element, in the column order of the long layout. CORRECTED: the owner sends two layouts, 13 columns and, for the
    elements with isotopes listed (Pm, Np to Fm), 9; the first run skipped the short one without a word. Line energies whose reference measured electrons
    are differences of binding energies and would close every loop by construction: they stay out, edges stay in. One isotope per element, the one with most lines."""
    L = [l.rstrip('\r\n').split('\t') for l in open(f, encoding='latin-1')]; h = next((c for c in L if c[0] == 'Ele.'), []); R = []
    assert not h or (h[5] == 'Direct (eV)' and h[-2:] == ['Blend', 'Ref.']), f
    for c in L:
        if c[0] != Path(f).stem or c == h: continue
        c = c + [''] * (len(h) - len(c)); c = c[:7] + [''] * (13 - len(h)) + c[7:]
        if not c[5].strip() or c[11].strip() or not np.isfinite(F(c[5])): continue
        if 'edge' not in c[2] and ELECTRONS & {int(x) for x in re.findall(r'\d+', c[12])}: continue
        R.append(c)
    n = collections.Counter(c[1].strip() for c in R)
    return [c for c in R if c[1].strip() == max(n, key=lambda a: (n[a], a))] if len(n) > 1 else R
def xray():
    Z = {e: i + 10 for i, e in enumerate('Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm'.split())}
    T = dd(dict); flat = []
    for f in sorted(glob.glob(str(A / 'data/xray/*.tsv'))):
        for c in xray_table(f):
            t = c[2].strip()
            if t not in T[c[0]] or F(c[6]) < T[c[0]][t][1]: T[c[0]][t] = (F(c[5]), F(c[6]))
    out = []
    def split(e, a, b, c):
        L = (lambda h: T[e].get('K' + h)) if c == 'K' else (lambda h: T[e].get(h + c))
        x, y = L(a), L(b)
        if x and y: return ((y[0] - x[0]) if c == 'K' else (x[0] - y[0])), q(x[1], y[1])
    # CORRECTED: one energy printed for two edges means that they were not resolved, not that they coincide
    for a, b, ref in (('L2', 'L3', 'K'), ('L1', 'L3', 'M3'), ('L1', 'L2', 'M4'), ('M4', 'M5', 'L3'), ('M2', 'M3', 'K'), ('N4', 'N5', 'L3')):
        for e in T:
            Q = {c: split(e, a, b, c) for c in 'K L1 L2 L3 M1 M2 M3 M4 M5 N1 N2 N3 N4 N5 N6 N7'.split() + [' edge'] if c not in (a, b)}; Q = {c: v for c, v in Q.items() if v}
            if ' edge' in Q and Q[' edge'][0] == 0: del Q[' edge']; flat.append(f'{e} {a}-{b}')
            if len(Q) < 2: continue
            r = ref if ref in Q else min(Q, key=lambda c: Q[c][1])
            for c, v in Q.items():
                if c != r: s = q(v[1], Q[r][1]); out.append((f'{e} {a}-{b} via {c.strip()} / {r}', e, v[0] - Q[r][0], s, s, v[0], Q[r][0], Z[e]))
    put('A_xray', out, f'unresolved edges left out: {", ".join(flat)}')

def kratzer():
    out = []
    for r in pickle.load(open(A / 'work/r5_out.pkl', 'rb')):
        f = 4 * r['Be']**3 / r['we']**2; out.append((f"{r['iso']}{r['mol']} {r['state']}", r['id'], np.log(r['De'] / f), np.nan, r['sig'], r['De'], f))
    put('A_kratzer', out, 'the source prints no errors')

def coupling():
    D = dd(lambda: {'P': [], 'B': []}); bad = re.compile(r'divid|reports \[|reports G|calculat|deriv|Recalculated|using.*G\(.*e\+ e-|using the value of G|obtained from|not independent|superseded|same experimental measurement', re.I)
    un = {'eV': 1., 'keV': 1e3, 'MeV': 1e6, 'GeV': 1e9, 'meV': 1e-3}
    for r in rd(A / 'work/pdg_rows.tsv'):
        if r['parent'] in ('B+', 'B0'): continue
        if bad.search(r['foot']) and not (r['side'] == 'P' and not re.search('superseded', r['foot'], re.I)): continue
        u = un.get(r['unit'], 1.) if r['side'] == 'P' else 1.; v = F(r['v']) * u; e = u * (F(r['ep']) + F(r['em'])) / 2
        if v <= 0 or e / v > .7: continue
        D[(r['parent'], r['key'], r['coup'], r['f'])][r['side']].append((v, e, r['ref']))
    G = dd(list)
    for k, s in D.items():
        ref = {x[2] for x in s['P']}; B = [x for x in s['B'] if x[2] not in ref]
        if not s['P'] or not B: continue
        z = []
        for fl in (0., .01):
            p, b = (wm([x[0] for x in L], [q(x[1], fl * x[0]) for x in L]) for L in (s['P'], B)); z.append((np.log(p[0] / b[0]), q(p[1] / p[0], b[1] / b[0]), q(p[2] / p[0], b[2] / b[0])))
        G[k[:3]].append((k[3], z))
    out = []
    for k, L in G.items():
        if len(L) < 3: continue
        for i, (f, z) in enumerate(L):
            o = [y for j, y in enumerate(L) if j != i]
            m = wm([y[1][0][0] for y in o], [y[1][0][1] for y in o]); mu = wm([y[1][1][0] for y in o], [y[1][1][2] for y in o])
            out.append((f'{k[0]} {k[2]} {f}', k[0], z[0][0] - m[0], q(z[0][1], m[1]), q(z[1][2], mu[2]), np.exp(z[0][0]), np.exp(m[0])))
    put('A_coupling', out)

def masses():
    out = []
    for r in rd(A / 'work/ame.tsv'):
        if r['vi'] in ('', 'None') or r['adj'] in ('', 'None') or r['est'] == 'True' or r['Dg'] in ('o', 'D', 'R') or (r['Dg'].isdigit() and int(r['Dg']) > 1): continue   # degree 2 and higher = secondary data
        v, s, a, sa, vi = (F(r[k]) for k in ('v', 's', 'adj', 'sadj', 'vi')); f = F(r['F']); f = f if f > 0 else 1.
        if not s > 0: continue
        used = r['Dg'] in ('1', '\u2013', '-', '\u2212') or bool(re.match(r'\d', r['Dg'])); su = s * f
        if used:
            if su * su - sa * sa <= .02 * su * su: continue
            s2 = np.sqrt(su * su - sa * sa); s1 = np.sqrt(s * s - sa * sa) if s * s - sa * sa > .02 * s * s else np.nan
        else: s1, s2 = q(s, sa), q(su, sa)
        if abs(-(v - a) / su - vi) > .35 + .05 * abs(vi): continue
        y = re.match(r'(\d\d)', r['ref']); y = int(y.group(1)) if y else np.nan; y = 1900 + y if y > 26 else 2000 + y
        out.append((r['item'] + ' ' + r['ref'], r['item'], v - a, s1, s2, v, a, f"{y};{r['cls']};{int(used)};{r['Dg']}"))
    put('A_masses', out)

def lifetimes():
    L = dd(list)
    for r in rd(A2 / 'work/r8_rows.tsv'): L[(r['nuc'], r['Elev'])].append((r['ds'], F(r['T']), F(r['rel']), r['cls'], r['id']))
    out = []; same = 0
    for k, v in L.items():
        for i in range(len(v)):
            for j in range(i + 1, len(v)):
                x, y = v[i], v[j]
                if x[0] == y[0]: continue
                d = np.log(x[1] / y[1])
                if abs(d) < 1e-6: same += 1; continue
                s = q(x[2], y[2]); out.append((f'{k[0]} {k[1]}', k[0], d, s, q(s, .02 * 2**.5), x[1], y[1], x[3] + ';' + y[3]))
    put('A_lifetime', out, f'{same} pairs with identical values dropped as copies')

def energies():
    P = pickle.load(open(PAIRS, 'rb')); out = []
    for nuc, l, x, y in P: s = q(x[1], y[1]); out.append((f'{nuc} {l} {x[0]:g}', nuc, x[0] - y[0], s, s, x[0], y[0], x[2] + ';' + y[2]))
    put('A_energy', out)

def rankone():
    W = dd(lambda: dd(dict))
    for r in rd(A / 'work/r10_rows.tsv'): W[r['X']][(r['prod'], r['f'])].setdefault(r['ref'], (F(r['v']), F(r['e'])))
    out = []
    for X, E in W.items():
        ed = set(E)
        while True:
            ci, cj = collections.Counter(i for i, _ in ed), collections.Counter(j for _, j in ed); n = {(i, j) for i, j in ed if ci[i] > 1 and cj[j] > 1}
            if n == ed: break
            ed = n
        if len(ed) < 4: continue
        ed = sorted(ed); I = sorted({i for i, _ in ed}); J = sorted({j for _, j in ed})
        res = []
        for mode in (0, 1):
            y, s = [], []
            for e in ed:
                v = list(E[e].values()); m = wm([np.log(a[0]) for a in v], [max(a[1] / a[0], .01 if mode else 1e-6) for a in v]); y.append(m[0]); s.append(m[1 + mode])
            y, s = np.array(y), np.array(s); D = np.zeros((len(ed), len(I) + len(J)))
            for k, (i, j) in enumerate(ed): D[k, I.index(i)] = 1; D[k, len(I) + J.index(j)] = 1
            rk = np.linalg.matrix_rank(D); r_ = {}
            if len(ed) - rk < 1: break
            for k in range(len(ed)):
                m = np.arange(len(ed)) != k
                if np.linalg.matrix_rank(D[m]) < rk: continue
                w = D[m] / s[m, None]; p = np.linalg.lstsq(w, y[m] / s[m], rcond=None)[0]; Cc = np.linalg.pinv(w.T @ w); r_[k] = (y[k] - D[k] @ p, np.sqrt(s[k]**2 + D[k] @ Cc @ D[k]), y[k], D[k] @ p)
            res.append(r_)
        if len(res) < 2: continue
        for k in res[0]: a, b = res[0][k], res[1][k]; out.append((f'{X} {ed[k][0]} -> {ed[k][1]}', X, a[0], a[1], b[1], np.exp(a[2]), np.exp(a[3])))
    put('A_rankone', out)

def m1():
    put('A_m1', [(f"{r['ion']} {r['lab']}", r['ion'], np.log(F(r['tau_exp_ms']) / F(r['tau_forced_AMM_ms'])), F(r['sigma_ms']) / F(r['tau_exp_ms']), F(r['rel_sigma']), F(r['tau_exp_ms']), F(r['tau_forced_AMM_ms'])) for r in rd(A2 / 'data/m1_lifetimes.tsv')], 'side 2 needs a calculated line strength')

# ---------------------------------------------------------------- liquids, crystals (ThermoML and others)
def near(rows, T0=298.15): t = min((abs(r['T'] - T0), r['T']) for r in rows)[1]; return [r for r in rows if abs(r['T'] - t) < .6]
def compress():
    R = [r for r in pickle.load(open(M / 'data/e1_rows.pkl', 'rb')) if np.isfinite(r['delta']) and r['rms'] < 2e-3 and r['ekT'] / r['kTstat'] < .1]; by = dd(list)
    for r in R: by[(r['key'], r['doi_r'], r['meth_r'])].append(r)
    out = []
    for k, v in by.items():
        n = near(v); kb = []
        for r in n: kS = 1e6 / (r['rho'] * r['w']**2); kb.append((kS + r['th'], r))
        d = [np.log(r['kTstat'] / b) for b, r in kb]; s = float(np.median([q(r['ekT'] / r['kTstat'], r['ekb'] / b) for b, r in kb]))
        out.append((n[0]['name'], k[1], float(np.median(d)), s, s, float(np.median([r['kTstat'] for r in n])) * 1e3, float(np.median([b for b, _ in kb])) * 1e3, n[0]['auth_r']))
    put('M_compress', out, f"{len({k[0] for k in by})} liquids, {len({k[1] for k in by})} density papers")
def compress_mix():
    by = dd(list); slip = set()
    for r in pickle.load(open(M2 / 'data/e1m_rows.pkl', 'rb')):
        if r['ekT'] >= .05: continue
        if abs(r['delta']) > 2: slip.add((r['name'], r['doi_r'])); continue
        by[(r['key'], r['doi_r'], r['doi_w'])].append(r)
    out = []
    for k, v in by.items(): n = near(v); r = min(n, key=lambda r: abs(r['x'] - .5)); out.append((r['name'], k[1], float(r['delta']), float(r['ekT']), q(float(r['ekT']), .006), float(r['kT']) * 1e6, float(r['kT'] * np.exp(-r['delta'])) * 1e6, float(r['x'])))
    put('M_compress_mix', out, f'{len(slip)} systems with a difference of logarithms above 2 set apart')
def clapeyron():
    R = [r for r in pickle.load(open(M / 'data/e23_rows.pkl', 'rb')) if np.isfinite(r['delta']) and r['eH'] / r['Hcc'] < .1 and abs(r['shift']) < .25 * r['Hcal']]
    for kind, key in (('l', 'M_evaporation'), ('s', 'M_sublimation')):
        by = dd(list); sl = 0
        for r in R:
            if r['kind'] == kind: by[(r['key'], r['doi_p'], r['meth_p'])].append(r)
        out = []
        for k, v in by.items():
            d = float(np.median([np.log(r['Hcal'] / r['Hcc']) for r in v])); s = float(np.median([r['sig'] for r in v]))
            if abs(d) > 2: sl += 1; continue
            out.append((v[0]['name'], k[1], d, s, s, float(np.median([r['Hcal'] for r in v])) / 1e3, float(np.median([r['Hcc'] for r in v])) / 1e3))
        put(key, out, f'{len({k[0] for k in by})} compounds; {sl} slips of a factor over 7 set apart')
def triple():
    R = pickle.load(open(M / 'data/e45_rows.pkl', 'rb'))
    V = dd(list); out = []
    for f in pickle.load(open(M / 'data/vp_fits.pkl', 'rb')): V[(f['key'], f['kind'], f['doi'], f['meth'])].append(f)
    def at(f, Tm): return f['lnp'] - f['H'] / (1 + f['dz']) / 8.314462618 * (1 / Tm - 1 / f['Tm']) + f['dCp'] / 8.314462618 * (f['Tm'] / Tm - 1 + np.log(Tm / f['Tm']))
    for r in R:
        s, l = (min(V[(r['key'], k, r[d], r[m])], key=lambda f: abs(f['Tm'] - T)) for k, d, m, T in (('s', 'doi_s', 'ms', r['Tm'] - r['gap_s']), ('l', 'doi_l', 'ml', r['Tm'] + r['gap_l']))); a, b = at(s, r['Tm']), at(l, r['Tm'])
        assert abs(a - b - r['dln']) < 2e-3, (r['name'], a - b, r['dln']); out.append((r['name'], r['doi_s'], float(r['dln']), float(r['e']), float(r['e']), float(a), float(b), float(r['Tm'])))
    put('M_triple_p', out, f"{len({r['key'] for r in R})} compounds; sides are ln(p/Pa) of crystal and liquid at the melting point x")
    put('M_triple_H', [(r['name'], r['doi_s'], (r['dH'] - r['Hf']) / 1e3, q(r['edH'], r['uHf']) / 1e3, q(r['edH'], r['uHf']) / 1e3, r['dH'] / 1e3, r['Hf'] / 1e3) for r in R if np.isfinite(r['Hf'])])
def freezing():
    R = [r for r in pickle.load(open(M / 'data/e6_rows.pkl', 'rb')) if np.isfinite(r['delta']) and r['eHc'] / r['Hc'] < .12]
    put('M_freezing', [(r['sys'], r['doi'], float(np.log(r['H'] / r['Hc'])), float(r['sig']), float(r['sig']), r['H'] / 1e3, r['Hc'] / 1e3) for r in R], f"{len({r['key'] for r in R})} crystals")
def cp_pressure():
    by = dd(list)
    for r in pickle.load(open(M / 'data/e7_rows.pkl', 'rb')): by[(r['key'], r['doi_c'])].append(r)
    out = []
    for k, v in by.items():
        bt = dd(list)
        for r in v: bt[r['T']].append(r)
        d = float(np.median([z[0]['slope'] - np.median([y['forced'] for y in z]) for z in bt.values()])); s = float(np.median([q(r['eslope'], r['eforced']) for r in v]))
        val = any(n in v[0]['auth_c'] for n in ('Segovia', 'Villama', 'Chamorro', 'Mart')) ; out.append((v[0]['name'], k[1], d, s, s, float(np.median([r['slope'] for r in v])), float(np.median([r['forced'] for r in v])), v[0]['auth_c'] + ';' + v[0]['meth_c']))
    put('M_cp_pressure', out)
def diffusivity():
    by = dd(list); sl = set()
    for r in pickle.load(open(M / 'data/e8_rows.pkl', 'rb')):
        if abs(r['delta']) > 2: sl.add(r['name']); continue
        by[(r['key'], r['doi_a'], r['doi_l'])].append(r)
    out = []
    for k, v in by.items(): r = near(v)[0]; s = float(r['sig']); out.append((r['name'], k[1], float(r['delta']), s, s, r['lam'], r['lam'] * np.exp(r['delta']), int(k[1] == k[2])))
    put('M_diffusivity', out, f'{len(sl)} liquids with a wrong sign of the exponent set apart')
def excess():
    put('M_excess_cp', [(r['name'], r['doi_c'], float(r['cpE'] - r['dHdT']), q(r['e1'], r['e2']), q(r['e1'], r['e2']), float(r['cpE']), float(r['dHdT'])) for r in pickle.load(open(M / 'data/e9_rows.pkl', 'rb'))])
def minerals():
    out = []; al = 0
    for r in rd(M2 / 'data/s1_minerals.tsv'):
        t = r['D_meas_text'].split('D(')[0][:30]
        if re.search(r'[><\u223c~\u2248\u00bb]', t): continue
        al += 1; m = re.search(r'\d+\.(\d+)\s*\((\d+|\d?\.\d+)\s*\)', r['D_meas_text']); a = (F(r['D_meas_low']) + F(r['D_meas_high'])) / 2; b = F(r['D_calc'])   # CORRECTED: the error counts in the last place of its own value; 1.5 in brackets is an absolute error; a blank before the bracket ends is allowed
        s = F(m.group(2)) * (1 if '.' in m.group(2) else 10.**-len(m.group(1))) / a if m else np.nan
        out.append((r['name'], r['name'], F(r['ln_ratio']), s if s > 0 else np.nan, s if s > 0 else np.nan, a, b, b))
    put('M_minerals', out, 'pores and air make the first side smaller')
def magnets():
    o1, o2 = [], []; tab = {r['compound'] + r['source']: r for r in rd(M / 'data/m1_magnets.tsv')}
    for r in rd(M / 'data/m1_result.tsv'):
        g = tab[r['compound'] + r['source']]
        if r['delta_c']: s = q(F(g['e_theta']) / abs(F(g['theta_K'])), F(g['e_Hsat']) / F(g['Hsat_T'])); o1.append((r['compound'], r['compound'], F(r['delta_c']), s, s, F(r['theta_K']), F(r['theta_forced'])))
        if r['pull'] and F(g['S']) >= 1.5: o2.append((r['compound'], r['compound'], F(r['TN_K']) - F(r['Tmf']), F(r['sT']), F(r['sT']), F(r['TN_K']), F(r['Tmf'])))
    put('M_magnets', o1, 'values collected by hand, not blind'); put('X_magnets_bound', o2)
def optics():
    out = []; given = {r['f']: r['hask'] for r in pickle.load(open(M / 'data/c1_rows.pkl', 'rb')) if 'err' not in r}   # x: does the set give any absorption? Where it gives none we took zero
    for r in rd(M / 'data/c1_causality.tsv'): out.append((r['dataset'], r['reference'][:60], abs(F(r['max_dN'])), F(r['sigma']), F(r['sigma']), F(r['relative']), F(r['k_max']), 'given' if given[r['dataset']] else 'none given'))
    put('X_optics', out, 'no printed errors; one-sided test')

def gibbs():
    out = []
    for r in rd(C / 'data/R3_gibbs_helmholtz.tsv', True): s = q(F(r['s_slope']), F(r['s_cal'])); out.append((f"{r['solute']} in {r['solvent']}", re.sub(r'[:@].*', '', r['doi_gamma'].split(';')[0]), F(r['H_slope']) - F(r['H_cal']), s, F(r['s']), F(r['H_slope']), F(r['H_cal'])))
    put('C_gibbs', out)
    out = []
    for r in rd(C / 'data/R7_solubility.tsv', True): s = q(F(r['s_slope']), F(r['s_cal'])); out.append((r['solute'], r['doi_sol'].split(';')[0], F(r['H_slope']) - F(r['H_cal']), s, F(r['s']), F(r['H_slope']), F(r['H_cal'])))
    put('C_solubility', out)
    out = []
    for r in rd(C / 'data/R8_azeotrope.tsv', True): out.append((r['comp1'] + ' + ' + r['comp2'], r['doi_HE'].split(';')[0], F(r['left']) - F(r['right']), q(F(r['s_left']), F(r['s_right'])), F(r['s']), F(r['left']), F(r['right'])))
    put('C_azeotrope', out)
    out = []
    for r in rd(C / 'data/R9_kinetics.tsv', True):
        d = (F(r['log_kf']) - F(r['log_kr'])) * np.log(10) - F(r['log_K']) * np.log(10); out.append((r['reaction'], r['reaction'], d, F(r['s']), F(r['s']), (F(r['log_kf']) - F(r['log_kr'])), F(r['log_K']), int(min(int(r['n_f']), int(r['n_r'])))))
    put('C_kinetics', out, 'errors from the spread between papers, floor 15 %')
def second():
    """the five relations that a second, separately written program ran on the same archive"""
    def rows(f, a, b, d='d', s='s', flt=lambda r: True, nm='name'): return [(r[nm], r[nm], F(r[d]), F(r[s]), F(r[s]), a(r), b(r)) for r in rd(C / 'data' / f, True) if r[d] and r[s] and flt(r)]
    k = lambda n: lambda r: F(r[n])
    put('D_compress', rows('R1_acoustic.tsv', k('kT_direct'), k('kT_acoustic'))); put('D_triple_p', rows('R4_triple.tsv', k('lnp_liq'), k('lnp_cr'))); put('D_triple_H', rows('R4_triple.tsv', lambda r: F(r['Hsub']) - F(r['Hvap']), k('Hfus'), 'dH', 's_dH'))
    put('D_freezing', rows('R5_liquidus.tsv', k('H_eff'), k('H_fus'), nm='crystal')); put('D_diffusivity', rows('R6_lambda.tsv', k('lambda'), k('a_rho_cp'), flt=lambda r: abs(F(r['d'])) < 2))
    best = {}
    for r in rd(C / 'data/R2_cpe.tsv', True):
        if r['x1'] == '0.5' and (r['key'] not in best or F(r['s']) < F(best[r['key']]['s'])): best[r['key']] = r
    put('D_excess_cp', [(r['comp1'] + ' + ' + r['comp2'], r['key'], F(r['d']), F(r['s']), F(r['s']), F(r['CpE_cal']), F(r['dHE_dT'])) for r in best.values()])

# ---------------------------------------------------------------- sky and Earth
def orbits():
    Z = np.load(S / 'data/as.npz', allow_pickle=True); K = list(Z['K']); D = Z['D']; c = lambda k: D[:, K.index(k)]
    B = np.load(S / 'data/asg.npz')['B']; b = B[:, 0]
    P, e, a, w0, K1 = (c(k) for k in ('period', 'eccentricity', 'semi_major_axis', 'parallax', 'semi_amplitude_primary')); inc = np.radians(c('inclination'))
    ea, ew, eK, eP = (c(k + '_error') for k in ('semi_major_axis', 'parallax', 'semi_amplitude_primary', 'period')); ei = np.radians(c('inclination_error')); ee = np.nan_to_num(c('eccentricity_error'))
    w = w0 - b; kp = lambda pl: 29.7847 * a / pl * np.sin(inc) / (P / 365.25 * np.sqrt(1 - e**2)); d = np.log(kp(w) / K1); d0 = np.log(kp(w0) / K1)
    s = np.sqrt((ea / a)**2 + (ew / w0)**2 + (ei / np.tan(inc))**2 + (eK / K1)**2 + (eP / P)**2)
    s0 = s; s = np.sqrt(s**2 + (e * ee / (1 - e**2))**2)   # s0: version 1, without the error of the eccentricity; cuts use s0
    G = c('phot_g_mean_mag'); col = c('bp_rp'); MG = G + 5 * np.log10(w / 100)
    cut = (a / ea >= 10) & (w0 / ew >= 20) & (K1 / eK >= 10) & (abs(np.degrees(inc) - 90) <= 60) & (ee < .1) & np.char.startswith(Z['T'], 'SB1') & np.isfinite(b)
    fK = 1.0361e-7 * K1**3 * P * (1 - e**2)**1.5 / np.sin(inc)**3; fA = (a / w)**3 / (P / 365.25)**2
    kw = kp(w); st = cut & (MG < 2) & (col > .95) & (s0 < .12) & (np.sqrt(fK * fA) < .03)
    ID = Z['ID']; ix = np.where(st)[0]
    put('S_orbits', [(str(ID[j]), str(ID[j]), float(d[j]), float(s[j]), float(s0[j]), float(kw[j]), float(K1[j]), f'{d0[j]:.5f}') for j in ix], 'official parallax correction applied; x = d without it; s2 = error without that of the eccentricity')
    ix = np.where(cut)[0]; hot = col < .4
    np.savez_compressed(OUT / 'X_orbits_bound.npz', source_id=ID[ix].astype('i8'), s_without_e=s0[ix].astype('f4'), d=d[ix].astype('f4'), s=s[ix].astype('f4'), G=G[ix].astype('f4'), col=col[ix].astype('f4'), MG=MG[ix].astype('f4')); LOG.append(('X_orbits_bound', len(ix), 'one-sided')); print('X_orbits_bound', len(ix))
def eclipses():
    T0 = 2739.375; out = []; sp = []
    ma = lambda nu, e: (lambda E: E - e * np.sin(E))(2 * np.arctan2(np.sqrt(1 - e) * np.sin(nu / 2), np.sqrt(1 + e) * np.cos(nu / 2))); wrap = lambda x: (x + .5) % 1 - .5
    for r in rc(S / 'raw/ecl_sb1.csv'):
        if not r['solution_type'].startswith('SB1'): continue
        P, e, w, T = F(r['period']), F(r['eccentricity']), np.radians(F(r['arg_periastron'])), F(r['t_periastron'])
        s = np.array([F(r['period_error']), F(r['eccentricity_error']), np.radians(F(r['arg_periastron_error'])), F(r['t_periastron_error'])])
        co = [float(x) for x in re.findall(r'-?[\d.]+(?:[eE][-+]?\d+)?', r['correlations'])]
        if len(co) < 15 or not np.isfinite(s).all(): continue
        R = np.eye(6); k = 0   # order of the published vector: centre-of-mass velocity, period, amplitude, eccentricity, argument, time. CORRECTED: the first run took element 0 for the period
        for j in range(1, 6):
            for i in range(j): R[i, j] = R[j, i] = co[k]; k += 1
        V = R[np.ix_([1, 3, 4, 5], [1, 3, 4, 5])] * np.outer(s, s); q0 = np.array([P, e, w, T]); fr = F(r['frequency']); rat = fr * P
        ph = lambda v, u: (v[3] + v[0] / (2 * np.pi) * ma(u - v[2], v[1])) / P
        res = []
        for u in (np.pi / 2, 3 * np.pi / 2):
            h = np.maximum(s * 1e-3, 1e-9); g = np.array([(ph(q0 + x, u) - ph(q0 - x, u)) for x in np.diag(h)]) / (2 * h); res.append((ph(q0, u), np.sqrt(max(g @ V @ g, 0))))
        t1, t2 = (F(r['reference_time']) + F(r[f'derived_{z}_ecl_phase']) / fr - T0 for z in ('primary', 'secondary')); e1, e2 = (F(r[f'derived_{z}_ecl_phase_error']) / rat for z in ('primary', 'secondary'))
        d1, d2 = wrap(t1 / P - res[0][0]), wrap(t1 / P - res[1][0])
        if not (abs(rat - 1) < .02 and np.isfinite(d1) and res[0][1] < .03 and e1 < .02): continue
        sup = abs(d1) < abs(d2); d, es = (d1, res[0][1]) if sup else (d2, res[1][1]); out.append((r['source_id'], r['source_id'], float(d), q(es, e1), q(es, e1), t1 / P % 1, float(t1 / P - d) % 1, P))
        g = np.array([0, np.cos(w), -e * np.sin(w), 0]); eX = 2 / np.pi * np.sqrt(g @ V @ g); t = wrap((t2 - t1) / P - .5); X = wrap(res[1][0] - res[0][0] - .5); obs = t if sup else -t; eo = q(e1, e2)
        if np.isfinite(obs) and eX < .03 and eo < .01 and F(r['derived_primary_ecl_duration']) < .2 and F(r['derived_secondary_ecl_duration']) < .2 and F(r['derived_secondary_ecl_depth']) > .01: sp.append((r['source_id'], r['source_id'], float(obs - X), q(eX, eo), q(eX, eo), float(obs), float(X), P))
    put('S_eclipse_clock', out); put('S_eclipse_spacing', sp)
    R = {}
    for f in sorted(glob.glob(str(S / 'raw/ecl_ast_*.csv'))):
        for r in rc(f):
            if abs(F(r['frequency']) * F(r['period']) - 1) < .02 and F(r['inclination_error']) > 0: R.setdefault(r['source_id'], r)
    put('S_edge_on', [(k, k, F(r['inclination']) - 90, F(r['inclination_error']), F(r['inclination_error']), F(r['inclination']), 90., f"{F(r['derived_primary_ecl_duration']):.3f}") for k, r in R.items()], 'all rows with equal periods')
def pairs():
    R = rc(S / 'raw/pairs.csv'); c = lambda k: np.array([F(r[k]) for r in R]); x = c('ra_diff') * 3.6e6 * np.cos(np.radians(c('dec_primary'))); y = c('dec_diff') * 3.6e6; s = np.hypot(x, y)
    ax, ay, ex, ey = c('acceleration_ra_diff'), c('acceleration_dec_diff'), c('acceleration_ra_diff_error'), c('acceleration_dec_diff_error'); vx, vy = c('pmra_diff'), c('pmdec_diff'); px, py, gx, gy = c('acceleration_ra_primary'), c('acceleration_dec_primary'), c('acceleration_ra_primary_error'), c('acceleration_dec_primary_error')
    L = np.sign(x * vy - y * vx); om = np.degrees(abs(x * vy - y * vx) / s**2); ar = -(ax * x + ay * y) / s; at = (-ax * y + ay * x) / s * L; ear = np.hypot(ex * x, ey * y) / s; eat = np.hypot(ex * y, ey * x) / s
    m = (om >= 1) & (om < 100) & (ar / ear > 5); aA = np.hypot(ax, ay); pe = (px * ay - py * ax) / aA; ep = np.hypot(gx * ay, gy * ax) / aA; eB = np.hypot(gx * ax, gy * ay) / aA**2; ID = [r['source_id'] for r in R]
    def cov(r):   # covariance of the accelerations (primary ra, dec; difference ra, dec): elements 9 to 12 of the packed upper triangle, stored by columns
        co = [float(v) for v in re.findall(r'-?[\d.]+(?:[eE][-+]?\d+)?', r['correlations'])]; C = np.eye(13); k = 0
        for j_ in range(1, 13):
            for i_ in range(j_): C[i_, j_] = C[j_, i_] = co[k]; k += 1
        e = np.array([F(r[n + '_error']) for n in ('acceleration_ra_primary', 'acceleration_dec_primary', 'acceleration_ra_diff', 'acceleration_dec_diff')]); V = C[9:, 9:] * np.outer(e, e); assert np.linalg.eigvalsh(V).min() > -1e-8; return V
    A1, A2, T1, T2 = [], [], [], []
    for j in np.where(m & np.isfinite(at))[0]:
        V = cov(R[j])[2:, 2:]; ur = -np.array([x[j], y[j]]) / s[j]; ut = np.array([-y[j], x[j]]) / s[j] * L[j]; r2 = ar[j]**2 + at[j]**2
        g = (ar[j] * ut - at[j] * ur) / r2; A1.append((ID[j], ID[j], float(np.arctan2(at[j], ar[j])), float(np.sqrt(g @ V @ g)), float(eat[j] / ar[j]), float(at[j]), float(ar[j]), float(om[j])))
        gt = (ut - at[j] / ar[j] * ur) / ar[j]; T1.append((ID[j], ID[j], float(at[j] / ar[j]), float(np.sqrt(gt @ V @ gt)), float(eat[j] / ar[j]), float(at[j]), float(ar[j]), float(om[j])))
    put('S_central', A1, 'angle in rad between the relative acceleration and the joining line, covariance used; s2 = version 1'); put('T_central', T1, 'the ratio of version 1, covariance used')
    for j in np.where(m & (eB < .1) & np.isfinite(pe))[0]:
        V = cov(R[j]); a_, b_ = np.array([px[j], py[j]]), np.array([px[j] + ax[j], py[j] + ay[j]]); cr = a_[0] * b_[1] - a_[1] * b_[0]; th = np.arctan2(cr, -a_ @ b_) * L[j]
        ga = np.array([-a_[1], a_[0]]) / (a_ @ a_); gb = np.array([-b_[1], b_[0]]) / (b_ @ b_); g = np.r_[gb - ga, gb]   # angle(b) - angle(a), with b = a + difference
        A2.append((ID[j], ID[j], float(th), float(np.sqrt(g @ V @ g)), float(ep[j] / aA[j]), float(np.hypot(*a_)), float(np.hypot(*b_)), float(om[j])))
        t = pe[j] / aA[j]; D2 = aA[j]**2; gt = np.array([ay[j], -ax[j], -py[j] - 2 * t * ax[j], px[j] - 2 * t * ay[j]]) / D2; T2.append((ID[j], ID[j], float(t * L[j]), float(np.sqrt(gt @ V @ gt)), float(ep[j] / aA[j]), float(pe[j]), float(aA[j]), float(om[j])))
    put('S_third_law', A2, 'gap in rad between the two accelerations and exact opposition, covariance used; sides = the two accelerations'); put('T_third_law', T2, 'the ratio of version 1, covariance used')
    slow = (om < .1) & (ar / ear > 5); LOG.append(('slow pairs', int(slow.sum()), f'pull off the line above 5: {np.mean(abs(at / eat)[slow] > 5):.3f}')); print(LOG[-1])
def near_stars():
    out = []
    for r in rc(S / 'raw/near.csv'):
        a, ea, v, ev = (F(r[k]) for k in ('rv_astrom', 'rv_astrom_error', 'rv_spect', 'rv_spect_tot_error'))
        if not np.isfinite(a + v) or not ea > 0: continue
        ev = np.nan_to_num(ev); out.append((r['common_name'] or r['source_id'], r['sys'], a - v, q(ea, ev), q(ea, ev), a, v, f"{r['multiplicity']};{r['g_mag']};{r['model_type']};{r['objtype']}"))
    put('S_perspective_all', out)
def glaciers():
    put('S_glaciers', [(r['name'], r['glacier_id'], F(r['stakes_mwe_yr']) - F(r['survey_mwe_yr']), F(r['err']), F(r['err']), F(r['stakes_mwe_yr']), F(r['survey_mwe_yr']), r['winter_balance']) for r in rd(S / 'data/r6_glaciers.tsv')], 'part of the error is the allowance of the first run for survey dates and snow density')
    put('S_gauges', [(r['gaugeA'] + ' - ' + r['gaugeB'], r['idA'], F(r['dRSL_mm_yr']) + F(r['dVLM_mm_yr']), F(r['err'] if False else r['err']), F(r['err']), F(r['dRSL_mm_yr']), -F(r['dVLM_mm_yr']), F(r['km'])) for r in gauges()], 'trend errors computed from the annual means')
def gauges():
    with open(S / 'data/r8_pairs.tsv') as h: L = [l.rstrip('\n').split('\t') for l in h]
    return [dict(zip(('gaugeA', 'idA', 'gaugeB', 'idB', 'km', 'y0', 'y1', 'n', 'dRSL_mm_yr', 'e1', 'dVLM_mm_yr', 'e2', 'sum', 'err'), l)) for l in L[1:]]
def pulsars():
    P = {}; cur = {}
    def flush(c):
        n = c.get('PSRJ', c.get('PSRB'))
        if n: P[n[0]] = dict(c)
    for l in open(S / 'raw/psr/psrcat_tar/psrcat.db', encoding='latin1'):
        if l[0] == '#': continue
        if l[0] == '@': flush(cur); cur = {}; continue
        x = l.split()
        if len(x) > 1: cur.setdefault(x[0], x[1:])
    flush(cur)
    def val(p, k):
        x = p.get(k)
        if not x or len(x) < 3 or not x[1].isdigit(): return np.nan, np.nan, ''
        m = re.match(r'^[+-]?\d*\.?(\d*)(?:[eEdD]([+-]?\d+))?$', x[0]); return F(x[0].replace('D', 'E')), int(x[1]) * 10.**(-len(m.group(1)) + int(m.group(2) or 0)), x[2]
    VL = {'dgb+19', 'ccl+09', 'btgg02', 'hbb12', 'bfg+03', 'vcc+04', 'cbs+09', 'dtbr09', 'las82', 'hla93', 'fgl+92', 'bmk+90a', 'dbl+13', 'dvt+08', 'kvw+15', 'mwks+09', 'cvb+01', 'ccv+04', 'gtw+24', 'dds+23', 'lgi+20'}
    H = None; on = False; k = 0; out = []; TE = {}
    for l in open(S / 'raw/v_J_MNRAS_353_1311.tsv'):
        if l.startswith('#Table') or l.startswith('#Name'): on = l.strip().endswith('/pulsars'); H = None; continue
        if l[0] == '#' or not l.strip() or not on: continue
        x = [y.strip() for y in l.rstrip('\n').split('\t')]
        if H is None: H = x; k = 0; continue
        k += 1
        if k <= 2: continue
        r = dict(zip(H, x)); n = r.get('PSRJ')
        if n not in P: continue
        for a, b, c in (('pmRA', 'PMRA', 'ra'), ('pmDE', 'PMDEC', 'dec')):
            v, e, ref = val(P[n], b)
            if val(P[n], 'PMRA')[2] in VL and np.isfinite(v + F(r[a]) + F(r['e_' + a])): s = q(e, F(r['e_' + a])); TE[f'{n} {c}'] = F(r['e_' + a]); out.append((f'{n} {c}', n, F(r[a]) - v, s, s, F(r[a]), v))
    ok = collections.Counter(o[1] for o in out); put('S_pulsars', [o for o in out if ok[o[1]] == 2])
    (OUT / 'V_hobbs.tsv').write_text('component\ttiming_error\n' + ''.join(f'{n}\t{e:g}\n' for n, e in TE.items()))
def orbit_keeps():
    def tsv(f):
        L = [l.rstrip('\n').split('\t') for l in open(f) if l[0] != '#' and l.strip()]; return [dict(zip(L[0], x)) for x in L[3:]]
    G = dd(list)
    for r in tsv(S / 'raw/sb9_orb.tsv'): G[r['Seq'].strip()].append(r)
    seq = {}
    for a, b in csv.reader(open(S / 'data/sb9_gaia_ids.csv')): seq.setdefault(a, b)
    out = []; seen = set(); ne = 0
    for f in sorted(glob.glob(str(S / 'raw/sb9dr4_*.csv'))):
        for r in rc(f):
            # CORRECTED: in an orbit with two velocity curves Gaia's "primary" may be either star, so that K1 need not belong to the star of the old orbit; such rows stay out, as the dated addition METHOD_ADD1.md had asked
            for o in G.get(seq.get(r['source_id']), []) if r['semi_amplitude_primary'] and 'SB2' not in r['solution_type'] else []:
                P9, K9, P, K, eK = F(o['Per']), F(o['K1']), F(r['period']), F(r['semi_amplitude_primary']), F(r['semi_amplitude_primary_error'])
                if not (P9 > 0 and K9 > 0) or abs(P9 / P - 1) > .01: continue
                e9 = F(o['e_K1']); has = e9 > 0; u9 = max(e9 if has else .03 * K9, .01 * K9)
                if K9 / u9 < 10 or K / eK < 10: continue
                key = (r['source_id'], r['solution_type'], o['Ref'], K9)
                if key in seen: continue
                seen.add(key); two = F(o['K2']) > 0
                if two: continue
                ne += not has
                out.append((r['source_id'], r['source_id'], np.log(K / K9), q(eK / K, e9 / K9) if has else np.nan, q(eK / K, u9 / K9), K, K9, P))
    put('S_orbit_keeps', out, f'{ne} old orbits without a printed error')
TANGA = {'Ceres': (.4723e-9, .23e-12), 'Vesta': (.1306e-9, .13e-12), 'Lutetia': (.6041e-12, .10e-12), 'Kalliope': (.3990e-11, .74e-12), 'Euphrosyne': (.9257e-11, .13e-11), 'Daphne': (.3888e-11, .78e-12), 'Eugenia': (.3198e-11, .22e-12), 'Sylvia': (.7449e-11, .26e-12), 'Minerva': (.3443e-11, .24e-12), 'Alauda': (.3716e-11, .57e-12)}
def asteroids():
    """CORRECTED: SsODNet held the masses of Gaia DR4 (label Tanga+2026) 10^10 times too large on 27 December 2026. We take them, in solar masses, from Table 3 of the
    article, arXiv:2612.04628, with GM(Sun) = 1.32712440018e20 m3/s2 and G = 6.6743e-11 m3/(kg s2); these constants return the digits of the data base."""
    with open(S / 'data/r11_asteroids.tsv') as h: L = [l.rstrip('\n').split('\t') for l in h][1:]
    sun = 1.32712440018e20 / 6.6743e-11; n = 0
    for l in L:
        if l[7] == 'Tanga+2026': m, e = (x * sun for x in TANGA[l[0]]); assert abs(F(l[3]) / (m * 1e10) - 1) < 2e-3, l; l[3], l[4] = f'{m:.4e}', f'{e:.4e}'; n += 1
    assert n == len(TANGA)
    put('S_asteroids', [(f'{l[0]} {l[7]}', l[0], np.log(F(l[3]) / F(l[1])), q(F(l[2]) / F(l[1]), F(l[4]) / F(l[3])), q(F(l[2]) / F(l[1]), F(l[4]) / F(l[3])), F(l[3]), F(l[1]), F(l[1])) for l in L if F(l[4]) > 0], f'{n} masses from the article instead of the data base')
def periastron():
    z = np.load(S / 'data/sb1.npz'); K = ['period', 'eccentricity', 'eccentricity_error', 'arg_periastron']; D = z['D']; e, ee, w = D[:, 1], D[:, 2], np.radians(D[:, 3]); m = (e > .03) & (e / ee > 5) & np.isfinite(w)
    np.savez_compressed(OUT / 'X_periastron.npz', source_id=z['ids'][m].astype('i8'), w=w[m].astype('f4'), P=D[m, 0].astype('f4'), bp_rp=D[m, 10].astype('f4')); LOG.append(('X_periastron', int(m.sum()), '')); print('X_periastron', m.sum())

if __name__ == '__main__':
    todo = sys.argv[3:] or 'branching be2 alpha xray kratzer coupling masses lifetimes energies rankone m1 compress compress_mix clapeyron triple freezing cp_pressure diffusivity excess minerals magnets optics gibbs second orbits eclipses pairs near_stars glaciers pulsars orbit_keeps asteroids periastron'.split()
    for t in todo: globals()[t]()
    if not sys.argv[3:]: (OUT / 'LOG.tsv').write_text('\n'.join('\t'.join(map(str, l)) for l in LOG) + '\n')
