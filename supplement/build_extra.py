"""Input files for the patterns and single values (same source tables as build.py).   usage: build_extra.py FOLDER SECOND"""
from build import *

def tab(name, head, rows):
    with open(OUT / name, 'w', encoding='utf-8') as h:
        h.write('\t'.join(head) + '\n'); [h.write('\t'.join(('%.7g' % v if isinstance(v, (float, np.floating)) else str(v).replace('\t', ' ')) for v in r) + '\n') for r in rows]
    print(name, len(rows))

def flow():
    AU = pickle.load(open(M / 'data/authors.pkl', 'rb')); val = lambda d: any('Segovia' in a or 'Villama' in a for a in AU.get(d, ([],))[0])
    rows = []
    for f, n, c, m in (('e7_rows', 'pure', 'doi_c', 'meth_c'), ('e7m_rows', 'mixture', 'doi', 'meth')):
        for r in pickle.load(open(M / f'data/{f}.pkl', 'rb')):
            rows.append((r['name'], n, r[c], r[m], int(val(r[c])), r['T'], r.get('x', 1.), r['slope'], r['forced'], r['kT'], r['doi_r'], 'mixture' if n == 'mixture' else 'AB'[int(hashlib.sha1(r['key'].encode()).hexdigest(), 16) % 2]))
    tab('P_flow.tsv', 'system kind doi_cp method group T x slope_rel_per_100MPa forced kT_per_100MPa doi_density half'.split(), rows)
    h = [r for r in pickle.load(open(M / 'data/e7_rows.pkl', 'rb')) if r['name'] == 'heptane' and val(r['doi_c'])]
    tab('P_heptane.tsv', 'T cp_mean forced_rel_per_100MPa doi_density cp_values'.split(), [(r['T'], r['cp'], r['forced'], r['doi_r'], '|'.join(f'{a:g}:{b:g}' for a, b in r['cps']) if not isinstance(r['cps'], str) else r['cps']) for r in h])
def capture():
    out = []
    M_ = lambda L: wm([np.log(F(x['T'])) for x in L], [q(F(x['rel']), .05) for x in L])
    L = dd(list)
    for r in rd(A2 / 'work/r8_rows2.tsv'): L[(r['nuc'], r['Elev'], r['J'])].append(r)
    for k, v in L.items():
        for new in (0, 1):
            def sel(w):
                a = [x for x in w if x['cls'] == 'CAP-P']; b = [x for x in w if x['cls'] != 'CAP-P' and not any(abs(F(x['T']) / F(y['T']) - 1) < 1e-6 for y in a)]; return a, b
            a0, b0 = sel([x for x in v if x['late'] == '0'])
            if new and a0 and b0: continue
            a, b = sel(v) if new else (a0, b0)
            if not a or not b: continue
            p, r = M_(a), M_(b); T = np.exp((p[0] + r[0]) / 2)
            if T < 1e-12 and abs(p[0] - r[0]) < 4 and (not new or T >= 5e-15): out.append((k[0], k[1], new, 'A' if int(hashlib.sha1(k[0].encode()).hexdigest()[0], 16) < 8 else 'B', p[0] - r[0], T * 1e15))
    tab('P_capture.tsv', 'nuclide level new half ln_capture_over_others fs'.split(), out)
def xlines():
    l = {'K': (0, .5)}
    for s in 'LMNO': l.update({s + '1': (0, .5), s + '2': (1, .5), s + '3': (1, 1.5), s + '4': (2, 1.5), s + '5': (2, 2.5), s + '6': (3, 2.5), s + '7': (3, 3.5)})
    out = {}
    for f in sorted(glob.glob(str(A / 'data/xray/*.tsv'))):
        for c in xray_table(f):
            if not c[3] or 'edge' in c[2]: continue
            h = re.findall(r'[KLMNOP]\d?', c[2].strip())
            if len(h) != 2 or any(x not in l for x in h): continue
            a, b = (l[x] for x in h); al = abs(a[0] - b[0]) == 1 and abs(a[1] - b[1]) <= 1
            k = (c[0], c[2].strip())
            if k not in out or F(c[6]) < out[k][4]: out[k] = (*k, int(al), F(c[5]), F(c[6]), F(c[3]), np.nan_to_num(F(c[4])), 'A' if int(hashlib.sha1(c[0].encode()).hexdigest()[0], 16) < 8 else 'B')
    tab('P_xraylines.tsv', 'element line allowed direct_eV err theory_eV err_theory half'.split(), list(out.values()))
def glac():
    T = dd(set)
    for r in rc(S / 'raw/fog/data/state.csv'):
        if r['terminus_type']: T[r['glacier_id']].add(r['terminus_type'])
    known = {'HANSBREEN', 'KRONEBREEN', 'KONGSVEGEN', 'NORDENSKIOELDBREEN', 'JOHNSONS', 'HURD', 'MELVILLE SOUTH ICE CAP'}
    tab('P_glaciers.tsv', 'id name half calving slip winter area diff err calibration_remark'.split(), [(r['glacier_id'], r['name'], 'A' if hashlib.sha256(r['glacier_id'].encode()).digest()[0] < 128 else 'B', int(bool(T[r['glacier_id']] & {'marine', 'lake', 'shelf'}) or r['name'] in known), int(r['name'] in ('PLACE', 'ARGENTIERE')), r['winter_balance'], r['area_km2'], F(r['stakes_mwe_yr']) - F(r['survey_mwe_yr']), r['err'], int(r['calibration_remark'] == 'True')) for r in rd(S / 'data/r6_glaciers.tsv')])
def stars():
    R = [r for r in rc(S / 'raw/epoch/hd30339_rv.csv') if r['rv_validity_flag'] == 'true' and np.isfinite(F(r['radial_velocity']))]
    tab('V_hd30339.tsv', 'time_days_after_2010 velocity_km_s error'.split(), [(r['obs_time_rv'], r['radial_velocity'], r['radial_velocity_error']) for r in R])
def copies():
    import shutil
    for a, b in ((A / 'data/new_masses_test.tsv', 'P_newmasses.tsv'),): shutil.copyfile(a, OUT / b)
    r = [r for r in pickle.load(open(M / 'data/ilt_rows.pkl', 'rb')) if 'cobaltate' in r['name']]; tab('V_cobalt.tsv', 'liquid T ln_ratio density sound'.split(), [(x['name'], x['T'], x['delta'], x['auth_r'], x['auth_w']) for x in r])
def identical():
    """lifetimes: the strings printed in ENSDF, for all pairs of data sets of a level that both give a time; steps of the last printed place"""
    from itertools import combinations
    ds = pickle.load(open(Path(PAIRS).parent / 'ensdf.pkl', 'rb')); ps = {'Y': 3.156e7, 'D': 86400, 'H': 3600, 'M': 60, 'S': 1, 'MS': 1e-3, 'US': 1e-6, 'NS': 1e-9, 'PS': 1e-12, 'FS': 1e-15, 'AS': 1e-18}
    def find(r):
        best = None
        for l in ds[int(r['ds'])]['levels']:
            m = re.fullmatch(r'([\d.]+)(?:E([+-]?\d+))?\s*([A-Z]+)', l['T'].strip())
            if not m or m.group(3) not in ps or l['E'] is None: continue
            v = float(m.group(1)) * 10.**int(m.group(2) or 0) * ps[m.group(3)]
            if abs(v / F(r['T']) - 1) > 1e-8: continue
            dE = abs(l['E'] - F(r['Elev'])) if np.isfinite(F(r['Elev'])) else 0
            if best is None or dE < best[0]: best = (dE, l['T'].strip(), v, 10.**(int(m.group(2) or 0) - (len(m.group(1).split('.')[1]) if '.' in m.group(1) else 0)) * ps[m.group(3)])
        return best
    L = dd(list); out = []; miss = 0
    for r in rd(A2 / 'work/r8_rows.tsv'): L[(r['nuc'], r['Elev'])].append(r)
    for k, v in L.items():
        for x, y in combinations(v, 2):
            if x['ds'] == y['ds'] or x['kind'] != 'T' or y['kind'] != 'T': continue
            a, b = find(x), find(y)
            if not a or not b: miss += 1; continue
            out.append((k[0], k[1], a[1], b[1], int(abs(a[3] / b[3] - 1) < 1e-9), round(abs(a[2] - b[2]) / max(a[3], b[3]), 2), int(abs(F(x['rel']) / F(y['rel']) - 1) < 1e-6)))
    tab('P_identical.tsv', 'nuclide level printed_1 printed_2 same_place steps_of_last_place same_error'.split(), out); print('   not found', miss)
def lifetimes_all():
    tab('P_lifetimes.tsv', 'nuclide level data_set half_life_s relative_error kind reference'.split(), [(r['nuc'], r['Elev'], r['ds'], F(r['T']), F(r['rel']), r['kind'], r['ref']) for r in rd(A2 / 'work/r8_rows.tsv')])
def keys():
    """citation keys of the two sides for relations 15 to 17"""
    out = []; up = lambda s: ','.join(sorted(set(y for y in (s or '').upper().split(',') if y)))
    for r in rd(A2 / 'work/r1_pairs.tsv'):
        if r['derived'] != '0' or r['clsA'] in ('BEAM', 'NGR') or r['clsB'] in ('BEAM', 'NGR'): continue
        v = [F(r[k]) for k in ('RArefv', 'RAg', 'RBref', 'RBg')]; e = [F(r[k]) for k in ('dRAref', 'dRAg', 'dRBref', 'dRBg')]; rel = [y / x for x, y in zip(v, e)]
        if max(rel) <= .5: out.append(('A_branching', up(r['refA']), up(r['refB']), np.log(v[1] * v[2] / v[0] / v[3]) / q(*rel)))
    L = dd(list)
    for r in rd(A2 / 'work/r8_rows.tsv'): L[(r['nuc'], r['Elev'])].append(r)
    for v in L.values():
        for i in range(len(v)):
            for j in range(i + 1, len(v)):
                x, y = v[i], v[j]
                if x['ds'] == y['ds'] or abs(np.log(F(x['T']) / F(y['T']))) < 1e-6: continue
                out.append(('A_lifetime', up(x['ref']), up(y['ref']), np.log(F(x['T']) / F(y['T'])) / q(F(x['rel']), F(y['rel']))))
    for nuc, l, x, y in pickle.load(open(PAIRS, 'rb')): out.append(('A_energy', up(x[4]), up(y[4]), (x[0] - y[0]) / q(x[1], y[1])))
    tab('P_keys.tsv', 'relation keys_1 keys_2 pull'.split(), out)
def loops():
    """X-ray loops: do the lines of the two sides cite a common source?"""
    by = {}
    for f in glob.glob(str(A / 'data/xray/*.tsv')):
        for c in xray_table(f):
            k = (c[0], c[2].strip())
            if k not in by or F(c[6]) < by[k][0]: by[k] = (F(c[6]), {re.sub(r'\D', '', v) for v in c[12].split(',') if re.sub(r'\D', '', v)})
    out = []
    for l in open(OUT / 'A_xray.tsv', encoding='utf-8').read().split('\n')[1:]:
        if not l: continue
        el, ab, _, h, _, r = l.split('\t')[0].split(); g = lambda c: set().union(*(by.get((el, ('K' + u) if c == 'K' else u + (' edge' if c == 'edge' else c)), (0, set()))[1] for u in ab.split('-')))
        a, b = g(h), g(r); out.append((l.split('\t')[0], ','.join(sorted(a)), ','.join(sorted(b)), int(bool(a & b))))
    tab('P_loops.tsv', 'loop sources_1 sources_2 common'.split(), out)
def spectra():
    """84 single spectra of HD 176865 on a common grid, normalised, as stored; elements of its published orbit"""
    csv.field_size_limit(10**8); arr = lambda s: np.array([F(v) for v in s.strip('()').split(',')]); T, Y, E = [], [], []
    for r in csv.DictReader(open(S / 'raw/epoch/sp_6421459209741707136.csv')):
        y, e = arr(r['flux']), arr(r['flux_error'])
        if np.isfinite(y).sum() > 800 and r['is_contaminated'] != 'true': T.append(F(r['obs_time_rv'])); Y.append(y); E.append(e)
    np.savez_compressed(OUT / 'V_hd176865_spectra.npz', time=np.array(T), flux=np.array(Y, 'f4'), error=np.array(E, 'f4')); print('spectra', len(T), len(Y[0]))
    Z = np.load(S / 'data/as.npz', allow_pickle=True); j = list(Z['ID']).index('6421459209741707136'); B = np.load(S / 'data/asg.npz')['B'][j]
    tab('V_hd176865.tsv', ['quantity', 'value'], [('source_id', '6421459209741707136'), ('parallax_correction', B[0]), *((k, float(v)) for k, v in zip(Z['K'], Z['D'][j]))])
    for r in rc(S / 'raw/sb9dr4_1.csv'):
        if r['source_id'] == '273059284652294528': tab('V_hd30339_gaia.tsv', ['quantity', 'value'], [(k, v) for k, v in r.items() if v and len(v) < 60] + (lambda i: [('ra', float(Z['D'][i][list(Z['K']).index('ra')])), ('dec', float(Z['D'][i][list(Z['K']).index('dec')]))])(list(Z['ID']).index('273059284652294528'))); break
if __name__ == '__main__':
    for f in (flow, capture, xlines, glac, stars, copies, identical, lifetimes_all, keys, loops, spectra): f()
