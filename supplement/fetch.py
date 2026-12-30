"""Fetches from the owners' own pages rows that we omitted because redistribution is restricted or permission is unclear, and writes them to input/fetched/ in the form the other programs read.

usage: python fetch.py xray       NIST X-ray Transition Energies (SRD 128), about 100 pages, one a second   -> A_xray, P_xraylines, P_loops
       python fetch.py pulsars    Hobbs et al. 2004 from VizieR, joined to input/pulsars_ATNF.tsv            -> S_pulsars, V_hobbs
       python fetch.py sb9        catalogue SB9 from VizieR, joined to input/gaia/SB9_gaia_side.tsv          -> S_orbit_keeps
       python fetch.py all
Then run run_all.sh again. The terms of the owners apply to what you fetch; read them before you pass it on.
"""
import collections, csv, sys, time, urllib.request
from pathlib import Path
import numpy as np
H = Path(__file__).resolve().parent; I = H / 'input'; OUT = I / 'fetched'; RAW = OUT / 'raw'
VIZIER = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source={}&-out.max=unlimited&-out.all'
NIST = 'https://physics.nist.gov/cgi-bin/XrayTrans/search.pl?download=tab&element={}&trans=All&lower=&upper=&units=eV'
def F(x):
    try: return float(x)
    except (TypeError, ValueError): return np.nan
q = lambda *x: float(np.sqrt(sum(v * v for v in x)))
def get(url, f):
    f.parent.mkdir(parents=True, exist_ok=True)
    if not f.exists():
        with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0 (research)'}), timeout=120) as r: b = r.read()
        f.write_bytes(b); time.sleep(1)
    return f
def table(f, name=None):
    """rows of a VizieR tab-separated file: names, units, dashes, then data; name: end of the '#Table' or '#Name' line wanted"""
    on = name is None; T = None; out = []
    for l in open(f, encoding='utf-8', errors='replace'):
        if name and (l.startswith('#Table') or l.startswith('#Name')): on = l.strip().endswith(name); T = None; continue
        if l[0] == '#' or not l.strip() or not on: continue
        x = [y.strip() for y in l.rstrip('\n').split('\t')]
        if T is None: T = x; k = 0; continue
        k += 1
        if k > 2: out.append(dict(zip(T, x)))
    if not out: raise SystemExit(f'{f}: no rows found; the page may have changed')
    return out
def xray():
    import subprocess
    el = 'Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm'.split()
    for e in el: get(NIST.format(e), RAW / 'ATOMS/data/xray' / f'{e}.tsv')
    sys.argv = ['build.py', str(RAW), 'none']; import build; build.OUT = OUT; import build_extra; build_extra.OUT = OUT
    build.xray(); build_extra.xlines(); build_extra.loops()
def write(key, rows):
    with open(OUT / f'{key}.tsv', 'w', encoding='utf-8') as h:
        h.write('obj\tgrp\td\ts\ts2\ta\tb\tx\n'); [h.write('\t'.join('%.7g' % v if isinstance(v, (float, np.floating)) else str(v) for v in [*r, *[''] * (8 - len(r))]) + '\n') for r in rows]
    print(key, len(rows))
def pulsars():
    P = {r['pulsar']: r for r in csv.DictReader(open(I / 'pulsars_ATNF.tsv', encoding='utf-8'), delimiter='\t')}; out, T = [], []
    for r in table(get(VIZIER.format('J/MNRAS/353/1311'), RAW / 'hobbs.tsv'), '/pulsars'):
        p = P.get(r.get('PSRJ'))
        for a, c in (('pmRA', 'ra'), ('pmDE', 'dec')) if p else ():
            v, e = F(p[f'pm_{c}']), F(p[f'error_{c}']); s = q(e, F(r['e_' + a])); out.append((f"{p['pulsar']} {c}", p['pulsar'], F(r[a]) - v, s, s, F(r[a]), v)); T.append((f"{p['pulsar']} {c}", F(r['e_' + a])))
    write('S_pulsars', out); (OUT / 'V_hobbs.tsv').write_text('component\ttiming_error\n' + ''.join(f'{n}\t{e:g}\n' for n, e in T))
def sb9():
    G = collections.defaultdict(list); out = []; seen = set()
    for r in table(get(VIZIER.format('B/sb9/orbits'), RAW / 'sb9_orbits.tsv')): G[r['Seq']].append(r)
    for r in csv.DictReader(open(I / 'gaia/SB9_gaia_side.tsv', encoding='utf-8'), delimiter='\t'):
        if 'SB2' in r['solution_type']: continue   # two velocity curves: K1 may belong to either star
        for o in G.get(r['sb9_number'], []):
            P9, K9, P, K, eK = F(o['Per']), F(o['K1']), F(r['period']), F(r['semi_amplitude_primary']), F(r['semi_amplitude_primary_error'])
            if not (P9 > 0 and K9 > 0) or abs(P9 / P - 1) > .01: continue
            e9 = F(o['e_K1']); has = e9 > 0; u9 = max(e9 if has else .03 * K9, .01 * K9); key = (r['source_id'], r['solution_type'], o['Ref'], K9)
            if K9 / u9 < 10 or K / eK < 10 or key in seen: continue
            seen.add(key)
            if not F(o['K2']) > 0: out.append((r['source_id'], r['source_id'], np.log(K / K9), q(eK / K, e9 / K9) if has else np.nan, q(eK / K, u9 / K9), K, K9, P))
    write('S_orbit_keeps', out)
if __name__ == '__main__':
    J = {'xray': xray, 'pulsars': pulsars, 'sb9': sb9}; a = sys.argv[1:]
    if not a or any(x not in J and x != 'all' for x in a): raise SystemExit(__doc__)
    OUT.mkdir(parents=True, exist_ok=True); [J[x]() for x in (J if 'all' in a else a)]
