"""What rules written or used before the final ones would have given: counts, no rows. Writes input/history_counts.tsv.

usage: build_history.py FOLDER SECOND   (the folders of build.py)
Every line is one relation or test under one rule: n comparisons and how many of them lie beyond 1, 2, 3, 5, 8 and 10 nominal errors (one-sided for check (iii)).
Unless the line says otherwise, the errors are those of the paper and only the selection differs. checks.py turns the counts into the sentences and rows of the paper.
"""
import collections, hashlib, re, sys
import numpy as np
from math import comb
import build as b
F, rc, rd, S, A, C, M, A2 = b.F, b.rc, b.rd, b.S, b.A, b.C, b.M, b.A2; Z = (1, 2, 3, 5, 8, 10); LINES = []; EXTRA = []
def line(rel, rule, p, one=False):
    p = np.asarray(p, float); p = p[np.isfinite(p)]; q = p if one else abs(p); LINES.append((rel, rule, len(p), *[int((q > z).sum()) for z in Z])); print(*LINES[-1], sep=' | ', flush=True)

# relation 9: giants, Gaia DR4 table of combined orbits. First rule: METHOD_frozen.md, R1
D = np.load(S / 'data/as.npz', allow_pickle=True); V = dict(zip(D['K'], D['D'].T)); bias = np.load(S / 'data/asg.npz')['B'][:, 0]; rad = np.pi / 180; e = V['eccentricity']; i = V['inclination'] * rad
amp = lambda plx: 29.7847 * V['semi_major_axis'] / plx * np.sin(i) / (V['period'] / 365.25 * np.sqrt(1 - e * e))
rel = lambda k: V[k + '_error'] / V[k]; de = np.nan_to_num(V['eccentricity_error'])
var = rel('semi_major_axis')**2 + rel('parallax')**2 + rel('semi_amplitude_primary')**2 + rel('period')**2 + (V['inclination_error'] * rad / np.tan(i))**2; s0, s = np.sqrt(var), np.sqrt(var + (e * de / (1 - e * e))**2)
base = (rel('semi_major_axis') <= .1) & (rel('parallax') <= .05) & (rel('semi_amplitude_primary') <= .1) & (V['inclination'] >= 30) & (V['inclination'] <= 150) & (de < .1) & np.array([t[:3] == 'SB1' for t in D['T']])
mag = lambda plx: V['phot_g_mean_mag'] - 10 + 5 * np.log10(plx); red = V['bp_rp'] > .95; w = V['parallax']; ln = lambda plx: np.log(amp(plx) / V['semi_amplitude_primary']); have = np.isfinite(bias)
with np.errstate(invalid='ignore', divide='ignore'):
    first = base & red & (mag(w) < 2.5)
    line('9', 'first rule: all giants, parallax as printed', (ln(w) / s)[first & have]); line('9', 'first rule: all giants, but parallax corrected by the archive\'s estimate of its bias', (ln(w - bias) / s)[first & have])
    light = np.sqrt(1.0361e-7 * V['semi_amplitude_primary']**3 * V['period'] * (1 - e * e)**1.5 / np.sin(i)**3 * (V['semi_major_axis'] / (w - bias))**3 / (V['period'] / 365.25)**2)
    used = base & have & red & (mag(w - bias) < 2) & (s0 < .12) & (light < .03); line('9', 'as in the paper: faint companions, parallax corrected', (ln(w - bias) / s)[used]); line('9', 'sample of the paper, parallax as printed', (ln(w) / s)[used])

# relations 12 and 13: resolved pairs. First rule: error of the angle below 15 degrees. Angles as arguments of complex numbers, errors by finite differences through the published covariances
P = rc(S / 'raw/pairs.csv'); c = lambda k: np.array([F(r[k]) for r in P]); cd = np.cos(c('dec_primary') * rad)
line_ = (c('ra_diff') * cd + 1j * c('dec_diff')) * 3.6e6; motion = c('pmra_diff') + 1j * c('pmdec_diff'); a0, a1 = (c(f'acceleration_ra_{k}') + 1j * c(f'acceleration_dec_{k}') for k in ('primary', 'diff')); r0, r1 = (np.c_[c(f'acceleration_ra_{k}_error'), c(f'acceleration_dec_{k}_error')] for k in ('primary', 'diff'))
turn = (np.conj(line_) * motion).imag; sense = np.sign(turn); speed = abs(turn) / abs(line_)**2 / rad; inward = -line_ / abs(line_); off = a1 / inward
sin_, cos_ = inward.imag, inward.real; e_along = np.hypot(r1[:, 0] * cos_, r1[:, 1] * sin_); e_across = np.hypot(r1[:, 0] * sin_, r1[:, 1] * cos_)
th = np.angle(off) * sense; plan = e_across / abs(a1) < 15 * rad; now = (speed >= 1) & (speed < 100) & (off.real / e_along > 5)
def covariance(j):
    t = [float(x) for x in re.findall(r'-?[\d.]+(?:[eE][-+]?\d+)?', P[j]['correlations'])]; f = lambda x, y: 1. if x == y else t[max(x, y) * (max(x, y) - 1) // 2 + min(x, y)]
    q = np.r_[r0[j], r1[j]]; return np.array([[f(x + 9, y + 9) * q[x] * q[y] for y in range(4)] for x in range(4)])
def error(fun, v, V_):
    h = 1e-5 * np.linalg.norm(v); g = np.array([np.angle(fun(v + d) / fun(v - d)) / (2 * h) for d in h * np.eye(4)]); return float(np.sqrt(max(g @ V_ @ g, 0)))
f12 = lambda v: v[2] + 1j * v[3]; f13 = lambda v: -(v[0] + v[2] + 1j * (v[1] + v[3])) / (v[0] + 1j * v[1])
t13 = np.angle(-(a0 + a1) / a0) * sense; p12, p13, own = np.full(len(P), np.nan), np.full(len(P), np.nan), np.full(len(P), np.nan); ab = abs(a1); share = np.hypot(r0[:, 0] * a1.real, r0[:, 1] * a1.imag) / ab**2
for j in range(len(P)):
    v = np.array([a0[j].real, a0[j].imag, a1[j].real, a1[j].imag])
    if not np.isfinite(v).all(): continue
    V_ = covariance(j); p12[j] = th[j] / error(f12, v, V_); own[j] = error(f13, v, V_); p13[j] = t13[j] / own[j]
line('12', 'first rule: every pair whose angle has an error below 15 degrees', p12[plan]); line('12', 'as in the paper: pairs turning by 1 to 100 degrees a year, pull above 5 errors', p12[now]); line('12', 'first rule, only pairs turning by less than 0.1 degree a year', p12[plan & (speed < .1)])
line('13', 'first rule: the same pairs as in 12', p13[plan]); line('13', 'first rule read another way: own angle with an error below 15 degrees', p13[own < 15 * rad]); line('13', 'as in the paper: pairs of 12 with an error of the mass share below 0.1', p13[now & (share < .1)])

# relations 10 and 11 without the limits on the errors of the times, on duration and depth that came after the plan
def clock(r):
    T0 = 2739.375; q = np.array([F(r[k]) for k in ('period', 'eccentricity', 'arg_periastron', 't_periastron')]); dq = np.array([F(r[k + '_error']) for k in ('period', 'eccentricity', 'arg_periastron', 't_periastron')]); q[2] *= rad; dq[2] *= rad; rat = F(r['frequency']) * q[0]
    t = [float(x) for x in re.findall(r'-?[\d.]+(?:[eE][-+]?\d+)?', r['correlations'])]
    if not abs(rat - 1) < .02 or len(t) < 15 or not np.isfinite(dq).all(): return
    n = (1, 3, 4, 5); f = lambda x, y: 1. if x == y else t[max(x, y) * (max(x, y) - 1) // 2 + min(x, y)]; V_ = np.array([[f(x, y) for y in n] for x in n]) * np.outer(dq, dq)
    def phase(v, u): nu = u - v[2]; E = 2 * np.arctan2(np.sqrt(1 - v[1]) * np.sin(nu / 2), np.sqrt(1 + v[1]) * np.cos(nu / 2)); return (v[3] + v[0] * (E - v[1] * np.sin(E)) / (2 * np.pi)) / q[0]   # as in build.py: time over the measured period, which stays fixed when the errors are propagated
    wr = lambda x: (x + .5) % 1 - .5; sg = lambda g: float(np.sqrt(max(g @ V_ @ g, 0))); grad = lambda fun: np.array([(fun(q + d) - fun(q - d)) for d in np.diag(np.maximum(dq * 1e-3, 1e-9))]) / (2 * np.maximum(dq * 1e-3, 1e-9))
    X = [(phase(q, u), sg(grad(lambda v: phase(v, u)))) for u in (np.pi / 2, 3 * np.pi / 2)]; O = [((F(r['reference_time']) + F(r[f'derived_{z}_ecl_phase']) / F(r['frequency']) - T0) / q[0], F(r[f'derived_{z}_ecl_phase_error']) / rat) for z in ('primary', 'secondary')]
    d = [wr(O[0][0] - x[0]) for x in X]; k = int(abs(d[0]) >= abs(d[1])); gap = wr(O[1][0] - O[0][0] - .5) * (1 if k == 0 else -1) - wr(X[1][0] - X[0][0] - .5); eX = 2 / np.pi * sg(np.array([0, np.cos(q[2]), -q[1] * np.sin(q[2]), 0])); return d[k] / np.hypot(X[k][1], O[0][1]), gap / np.hypot(eX, np.hypot(O[0][1], O[1][1]))
Q = np.array([x for x in (clock(r) for r in rc(S / 'raw/ecl_sb1.csv') if r['solution_type'].startswith('SB1')) if x], float); line('10', 'no limit on the errors of the two times', Q[:, 0]); line('11', 'no limit on errors, duration and depth of the eclipses', Q[:, 1])
# relation 14: the plan had no limit on brightness
N = [r for r in rc(S / 'raw/near.csv') if np.isfinite(F(r['rv_astrom']) + F(r['rv_spect'])) and F(r['rv_astrom_error']) > 0 and r['multiplicity'] in ('1', '')]; line('14', 'single stars of every brightness', [(F(r['rv_astrom']) - F(r['rv_spect'])) / np.hypot(F(r['rv_astrom_error']), np.nan_to_num(F(r['rv_spect_tot_error']))) for r in N])
# left out: inclination of eclipsing stars. All rows were matched on equal, half or double period; the first report sets 8 giants apart whose light varies by distortion and does not name them all (74 entries and shares of the first report).
# The plan also allows for the size of the stars, arcsin((R1 + R2) / a); the first program did not, and neither do these counts
E_ = [r for f in sorted((S / 'raw').glob('ecl_ast_*.csv')) for r in rc(f)]; pe = np.array([(F(r['inclination']) - 90) / F(r['inclination_error']) for r in E_]); ra = np.array([F(r['frequency']) * F(r['period']) for r in E_])
line('left out: inclination of eclipsing stars', 'all 82 orbit rows of 81 stars, also half and double period, no geometric allowance', pe); line('left out: inclination of eclipsing stars', 'equal periods within 2 per cent as planned, no geometric allowance', pe[abs(ra - 1) < .02])
# relation 31 under the budgets that were tried
G = rd(C / 'data/R3_gibbs_helmholtz.tsv', True); G = [r for r in G if r['d'] and r['s']]; d = np.array([F(r['H_slope']) - F(r['H_cal']) for r in G]); s1 = np.array([F(r['s']) for r in G]); dT = np.array([abs(F(r['T_gamma']) - F(r['T_cal'])) for r in G]); water = np.array([r['solvent'] == 'water' for r in G]); out = np.array([r['class_i'] == 'HB' and r['class_j'] == 'other' and r['cal_type'] == 'HE' for r in G]); s3 = np.where(water, np.hypot(s1, .27 * dT), s1)
line('31', 'first run, rule written beforehand', d / s1); line('31', 'first run, larger errors in water', d / s3); line('31', 'first run, five associating solutes left out', (d / s1)[~out]); line('31', 'first run as reported: both changes', (d / s3)[~out]); line('31', 'as in the paper: all rows, printed errors only', d / np.array([np.hypot(F(r['s_slope']), F(r['s_cal'])) for r in G]))
# check (iii): the bound had been stated for spins of 5/2 and more
sp = {(r['compound'], r['source']): F(r['S']) for r in rd(M / 'data/m1_magnets.tsv')}; T = [(sp[r['compound'], r['source']], (F(r['TN_K']) - F(r['Tmf'])) / F(r['sT'])) for r in rd(M / 'data/m1_result.tsv') if r['pull'] and np.isfinite(F(r['TN_K']) + F(r['Tmf']))]
line('(iii)', 'spin 5/2 and more, for which the bound had been stated', [p for q, p in T if q >= 2.5], True); line('(iii)', 'as in the paper: spin 3/2 and more', [p for q, p in T if q >= 1.5], True)
# relation 3: classes named in the plan
X = [l.split('\t') for l in open(b.OUT / 'A_xray.tsv', encoding='utf-8').read().split('\n')[1:] if l]; line('3', 'only the splittings L2-L3 and L1-L3 named in the plan', [F(l[2]) / F(l[3]) for l in X if l[0].split()[1] in ('L2-L3', 'L1-L3')])
# forecast: weak lines too strong in thermal neutron capture, half B; sign of the median of ln(decay/capture) per level
for nm, f in (('pairs of the first run', A / 'work/r1_pairs.tsv'), ('corrected pairs', A2 / 'work/r1_pairs.tsv')):
    lv = collections.defaultdict(list)
    for r in rd(f):
        x = {k: F(r[k]) for k in ('RArefv', 'dRAref', 'RAg', 'dRAg', 'RBref', 'dRBref', 'RBg', 'dRBg')}
        if int(hashlib.sha1(r['nuc'].encode()).hexdigest()[0], 16) < 8 or r['derived'] != '0' or {'BEAM', 'NGR'} & {r['clsA'], r['clsB']} or (r['clsA'] == 'NG') == (r['clsB'] == 'NG') or max(x['dRAref'] / x['RArefv'], x['dRAg'] / x['RAg'], x['dRBref'] / x['RBref'], x['dRBg'] / x['RBg']) > .5: continue
        qa, qb = np.log(x['RAg'] / x['RArefv']), np.log(x['RBg'] / x['RBref'])
        if qa + qb < -4: lv[r['nuc'], r['Elev']].append(qb - qa if r['clsA'] == 'NG' else qa - qb)
    m = [np.median(v) for v in lv.values()]; k = sum(v > 0 for v in m); EXTRA.append((nm, len(m), k, sum(comb(len(m), j) for j in range(k + 1)) / 2**len(m))); print(EXTRA[-1])
with open(b.OUT / 'history_counts.tsv', 'w', encoding='utf-8') as h:
    h.write('relation\trule\tn\t' + '\t'.join(f'beyond_{z}' for z in Z) + '\n'); [h.write('\t'.join(map(str, l)) + '\n') for l in LINES]
with open(b.OUT / 'history_weak_lines.tsv', 'w', encoding='utf-8') as h: h.write('pairs\tlevels\tpositive\tone_sided_p\n'); [h.write(f'{n}\t{k}\t{q}\t{p:.6f}\n') for n, k, q, p in EXTRA]
