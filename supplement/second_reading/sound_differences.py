"""Relation 22: speeds of sound that ThermoML stores as "Difference with the reference state, X-X(REF)". The first run read them as speeds.

The archive names the reference of each set (eRefStateType). A set is converted only with the pure liquids that the same paper gives in the archive, at the same temperature:
  "Pure components in the same proportion at the same temperature and pressure"   u = difference + x1 u1 + x2 u2
  "Pure solvent at the same temperature and pressure"                             u = difference + u(solvent)
Where the record of the paper holds no such value the set stays out. Rows of the first run that rest on speeds stored directly are not touched.
"""
import json, pickle, sqlite3, sys, tarfile, collections, os
from pathlib import Path
L = lambda x: [] if x is None else x if isinstance(x, list) else [x]
PROP = 'Speed of sound, m/s'; DIFF = 'Difference with the reference state, X-X(REF)'

def references(archive, dois):
    """(doi, InChIKeys of the mixture) -> set of (reference, InChIKey of the solvent)"""
    out = collections.defaultdict(set)
    with tarfile.open(archive, 'r|gz') as tf:
        for m in tf:
            if not m.name.endswith('.json'): continue
            d = json.load(tf.extractfile(m)); doi = d.get('Citation', {}).get('sDOI')
            if doi not in dois: continue
            K = {c['RegNum']['nOrgNum']: c.get('sStandardInChIKey') for c in L(d['Compound'])}
            for pm in L(d.get('PureOrMixtureData')):
                ks = '+'.join(sorted(str(K[c['RegNum']['nOrgNum']]) for c in L(pm['Component'])))
                for p in L(pm['Property']):
                    g = p['Property-MethodID']['PropertyGroup']
                    if any(isinstance(v, dict) and v.get('ePropName') == PROP for v in g.values()) and p.get('ePresentation') == DIFF:
                        s = L((p.get('Solvent') or {}).get('RegNum')); out[doi, ks].add((p.get('eRefStateType'), K[s[0]['nOrgNum']] if len(s) == 1 else None))
    return out

def run(first, db, archive, new):
    code = new / 'code'; code.mkdir(parents=True, exist_ok=True); (new / 'data').mkdir(exist_ok=True)
    for f in ('lib.py', 'e1.py', 'e1m.py', 'e789.py', 'vp.py'):
        s = (first / 'code' / f).read_text(encoding='utf-8')
        if f == 'lib.py': a = [l for l in s.split('\n') if l.startswith(('ROOT=', 'con='))]; assert len(a) == 2; s = s.replace(a[0], f'ROOT={str(new) + "/"!r}').replace(a[1], f"con=sqlite3.connect({'file:' + str(db) + '?mode=ro'!r},uri=True)")
        (code / f).write_text(s, encoding='utf-8')
    os.chdir(new); sys.path.insert(0, str(code)); import numpy as np, e1m, lib
    pres = {i: p for i, p in lib.con.execute('select id,pres from ds where nc=2 and prop=?', (PROP,))}; dois = {d for d, in lib.con.execute('select distinct doi from ds where nc=2 and prop=? and pres=?', (PROP, DIFF))}
    REF = references(archive, dois); pure = collections.defaultdict(list)
    for d in lib.datasets(PROP, 1, 'Liquid', extra=" and pres='Direct value, X'"):
        if d['doi'] in dois:
            T, p, v, u = lib.TP(d); ok = np.isfinite(T) & (p < 700); [pure[d['doi'], d['key']].append((t, x)) for t, x in zip(T[ok], v[ok])]
    def u0(doi, k, t):
        q = sorted(set(pure.get((doi, k), []))); T = [x[0] for x in q]
        return float(np.interp(t, T, [x[1] for x in q])) if q and T[0] - .06 <= t <= T[-1] + .06 else None
    orig = lib.datasets; W = {}; out = collections.Counter(); why = {}
    for pr in sorted({p for p in pres.values()}):   # one kind of storage at a time, read by the reader of the first run
        if pr != DIFF: continue
        e1m.datasets = lambda *a, **k: (d for d in orig(*a, **k) if pres[d['id']] == pr)
        Q, info = e1m.load(PROP)
    for q, A in Q.items():
        k0, k1 = q[0].split('+'); ref = REF[q[1], q[0]]; B = []
        for x, t, p, v in A:
            kind, solvent = next(iter(ref)) if len(ref) == 1 else (None, None)
            if kind and kind.startswith('Pure components in the same proportion'): a, b = u0(q[1], k0, t), u0(q[1], k1, t); r = None if a is None or b is None else x * a + (1 - x) * b
            elif kind and kind.startswith('Pure solvent'): r = u0(q[1], solvent, t)
            else: r = None
            if r is not None: B.append((x, t, p, v + r))
        why[q] = (info[q][0], sorted(map(str, ref)), len(A), len(B))
        if B: W[q] = np.array(B)
    e1m.datasets = orig; R, ir = e1m.load('Mass density, kg/m3'); by = collections.defaultdict(list); [by[q[0]].append((q, w, info[q])) for q, w in W.items()]
    rows = [r for q, A in R.items() if q[0] in by and not any(b in q[2] for b in e1m.BAD) and np.ptp(A[:, 2]) >= 8000 for r in e1m.work((q, A, ir[q], by[q[0]]))]
    old = pickle.load(open(first / 'data/e1m_rows.pkl', 'rb')); bad = {(q[0], q[1]) for q in Q}; keep = [r for r in old if (r['key'], r['doi_w']) not in bad]
    pickle.dump(keep + rows, open(new / 'data/e1m_rows.pkl', 'wb'))
    gone = {(r['key'], r['doi_w'], r['name']) for r in old if (r['key'], r['doi_w']) in bad}; back = {(r['key'], r['doi_w']) for r in rows}
    print('sound sets stored as differences', len(Q), 'converted', len(W), '| rows of the first run on them', len(old) - len(keep), '| new rows', len(rows))
    with open(new / 'data/differences.tsv', 'w', encoding='utf-8') as h:
        h.write('mixture\tdoi_sound\treference_named\tpoints\tconverted\tused_before\tused_now\n')
        for q, w in sorted(why.items(), key=lambda z: z[0][1]): h.write('\t'.join(map(str, (w[0], q[1], '; '.join(w[1]), w[2], w[3], int((q[0], q[1], w[0]) in gone or any((q[0], q[1]) == g[:2] for g in gone)), int((q[0], q[1]) in back)))) + '\n')
    for g in gone:
        if g[:2] not in back: print('   stays out, no reference value in the record of the paper:', g[2], g[1])
