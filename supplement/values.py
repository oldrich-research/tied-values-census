"""Single values quoted in the paper: arithmetic from printed numbers, and the orbit of HD 30339. Writes out/values.json"""
import csv, json, datetime as dt
import numpy as np
from scipy.optimize import minimize, brentq
from census import O, where, note, ref
V = {}
def say(k, v): V[k] = v; print(k, '=', json.dumps(v, default=float), flush=True)
rd = lambda f: list(csv.DictReader(open(where(f), encoding='utf-8'), delimiter='\t'))
def skip(what, *ks):
    for k in ks: V[k] = ref('values.json')[k]; V.setdefault('taken_from_reference', []).append(k)
    note(f'values.py: {what}; the printed values are taken from reference/values.json')

# tin L alpha 2 (L3-M4), eV, NIST X-ray Transition Energies, column Direct
if where('P_xraylines.tsv') is None: skip('tin and tungsten lines of Table IX (NIST X-ray Transition Energies, fetch.py xray)', 'tin printed', 'tin loops', 'tin doublet', 'tungsten printed, theory', 'tungsten loops')
else:
  X = {(r['element'], r['line']): (float(r['direct_eV']), float(r['err']), float(r['theory_eV']), float(r['err_theory'])) for r in rd('P_xraylines.tsv')}
  def loop(el, plus, minus): v = [X[el, l] for l in plus + minus]; return [round(sum(X[el, l][0] for l in plus) - sum(X[el, l][0] for l in minus), 3), round(float(np.sqrt(sum(x[1]**2 for x in v))), 3)]
  say('tin printed', X['Sn', 'L3M4'][:2]); say('tin loops', [loop('Sn', ['L2M4', 'KL2'], ['KL3']), loop('Sn', ['L2M4', 'L3M1'], ['L2M1'])])
  say('tin doublet', dict(database=round(X['Sn', 'L3M5'][0] - X['Sn', 'L3M4'][0], 3), measured_2023=8.88))
  say('tungsten printed, theory', X['W', 'L3N3']); say('tungsten loops', [loop('W', ['KN3'], ['KL3']), loop('W', ['L1N3', 'L3M4'], ['L1M4']), loop('W', ['L2N3', 'KL2'], ['KL3']), loop('W', ['L1N3', 'L3M1'], ['L1M1'])])
# 244Cm, E2 strength upward 14.58(19) e2b2, 42.965 keV, conversion 1050
t = lambda B, a=1050.: np.log(2) / (1.225e9 * .042965**5 * B * 1e4 / 5 * (1 + a)) * 1e12
say('curium half-life ps', [round(t(14.58), 1), round(t(14.58) * .19 / 14.58, 1)])
# Fe XIV: line strength 1.33797(73), 5304.336 A, E2 rate 0.0149 per s
A = 2.69735e13 * 1.33797 / (4 * 5304.336**3) + .0149; say('iron lifetime ms', [round(1e3 / A, 3), round(1e3 / A * .73 / 1337.97, 3), 'measured 16.726, longer by per cent', round(100 * (16.726 * A / 1e3 - 1), 2)])
# tooeleite Fe6(AsO3)4(SO4)(OH)4.4H2O, Z = 1
m = 6 * 55.845 + 4 * 74.9216 + 32.06 + 24 * 15.999 + 12 * 1.008; v = 8.9575 * 6.4238 * 9.7912 * np.sin(np.radians(96.032)); say('tooeleite g/cm3', round(m / (.602214076 * v), 3))
# heptane at 293 K: published 224.1 at 0.1 MPa and 214.4 at 20 MPa; drop forced by densities of other papers
H = [r for r in rd('P_heptane.tsv') if abs(float(r['T']) - 293) < .6]; dr = np.array([float(r['forced_rel_per_100MPa']) * float(r['cp_mean']) * .199 for r in H]); say('heptane drop J/(mol K)', dict(papers=len(dr), each=sorted(np.round(dr, 2).tolist()), median=round(float(np.median(dr)), 2), value_20MPa=round(224.1 + float(np.median(dr)), 1), published_drop=-9.7))
# cobalt liquids
if where('V_cobalt.tsv') is None: skip('the two cobalt liquids of Table IX (ILThermo)', 'cobalt')
else: say('cobalt', [[r['liquid'][:30], float(r['T']), round(100 * (np.exp(float(r['ln_ratio'])) - 1), 1)] for r in rd('V_cobalt.tsv') if abs(float(r['T']) - 298.15) < 1])
# HD 176865 (Gaia DR4 6421459209741707136): amplitude that the orbit of light gives, dates of the largest line separation
import separate as sp
X_ = {k: float(v) for k, v in sp.E.items() if k not in ('source_id', 'quantity')}; pl = X_['parallax'] - X_['parallax_correction']; inc = np.radians(X_['inclination']); e1 = X_['eccentricity']
Kl = 29.7847 * X_['semi_major_axis'] / pl * np.sin(inc) / (X_['period'] / 365.25 * np.sqrt(1 - e1**2)); sr = np.sqrt((X_['semi_major_axis_error'] / X_['semi_major_axis'])**2 + (X_['parallax_error'] / pl)**2 + (np.radians(X_['inclination_error']) / np.tan(inc))**2 + (X_['period_error'] / X_['period'])**2 + (e1 * X_['eccentricity_error'] / (1 - e1**2))**2)
say('HD 176865', dict(K_light=[round(Kl, 2), round(Kl * sr, 2)], K_velocity=[round(X_['semi_amplitude_primary'], 2), round(X_['semi_amplitude_primary_error'], 2)], P=round(X_['period'], 4)))
d0 = dt.datetime(2010, 1, 1); day = lambda *a: (dt.datetime(*a) - d0).total_seconds() / 86400; g = np.arange(day(2027, 2, 15), day(2027, 6, 10), .002); K12 = json.load(open(O / 'separate.json'))['all 84'][0]; q = sum(K12) * abs(sp.shape(g)); m = np.where((q[1:-1] > q[:-2]) & (q[1:-1] >= q[2:]) & (q[1:-1] > 60))[0] + 1
def when(dP=0, dT=0, dw=0): p0, t0, w0 = sp.P, sp.T0, sp.w; sp.P, sp.T0, sp.w = p0 + dP, t0 + dT, w0 + dw; h = np.arange(g[m[0]] - 4, g[m[0]] + 4, .002); r = h[np.argmax(abs(sp.shape(h)))]; sp.P, sp.T0, sp.w = p0, t0, w0; return r
b0 = when(); et = np.sqrt((when(dP=X_['period_error']) - b0)**2 + (when(dT=X_['t_periastron_error']) - b0)**2 + (when(dw=np.radians(X_['arg_periastron_error'])) - b0)**2)
sexa = lambda ra, dec: (lambda h, d: f"{int(h)}h{int(h % 1 * 60):02d}m{h * 60 % 1 * 60:04.1f}s, ${'-' if dec < 0 else '+'}{int(d)}^\\circ{int(d % 1 * 60):02d}'{d * 60 % 1 * 60:02.0f}''$")(ra / 15, abs(dec))
say('HD 176865 elements', dict(position=sexa(X_['ra'], X_['dec']), P=[X_['period'], X_['period_error']], T0=[round(sp.T0 + 2455197.5, 3), round(X_['t_periastron_error'], 3)], e=[round(e1, 4), round(X_['eccentricity_error'], 4)], omega=[round(X_['arg_periastron'], 1)], gamma=[round(X_['center_of_mass_velocity'], 2), round(X_['center_of_mass_velocity_error'], 2)]))
say('HD 176865 separations', dict(K=K12, largest=[[str(d0 + dt.timedelta(days=float(g[i])))[:16], round(float(q[i]), 1)] for i in m], error_days=round(float(et), 2), chile=[[t_, round(float(sum(K12) * abs(sp.shape(np.array([day(*t_)])))[0]), 1)] for t_ in ((2027, 3, 16, 8), (2027, 5, 9, 8))]))

# HD 30339: Kepler orbit from the 33 single velocities
R = rd('V_hd30339.tsv'); T = np.array([float(r['time_days_after_2010']) for r in R]); y = np.array([float(r['velocity_km_s']) for r in R]); s = np.array([float(r['error']) for r in R])
def basis(p, x):
    P, e, T0 = p; M = 2 * np.pi * (x - T0) / P; E = M + e * np.sin(M)
    for _ in range(80): E -= (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2)); return np.stack([np.ones_like(x), np.cos(nu) + e, np.sin(nu)], 1)
def chi(p, y=y, full=False):
    if not (0 <= p[1] < .9): return 1e9
    B = basis(p, T); c = np.linalg.lstsq(B / s[:, None], y / s, rcond=None)[0]; q = float((((y - B @ c) / s)**2).sum()); return (q, c) if full else q
go = lambda p0, y=y: minimize(chi, p0, args=(y,), method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-7, maxiter=9000, initial_simplex=[p0, *(np.array(p0) + d for d in np.diag([2e-3, .05, .3]))]))
best = min((go([P, e, T[0] + f * P]) for P in (15.072, 15.075, 15.078, 15.081) for e in (.2, .4) for f in (0, .25, .5, .75)), key=lambda r: r.fun); p = best.x; c2, c = chi(p, full=True)
day = lambda *a: (dt.datetime(*a) - dt.datetime(2010, 1, 1)).total_seconds() / 86400; g = np.arange(day(2027, 1, 10), day(2027, 1, 25), .002)
pred = lambda p, c: (lambda v: (g[np.argmax(v)], v.max()))(basis(p, g) @ c); m0 = pred(p, c); mod = basis(p, T) @ c; rng = np.random.default_rng(3); S = []
for _ in range(200): z = mod + rng.normal(0, s); b = go(p, z); cc = chi(b.x, z, True)[1]; S.append((b.x[0], b.x[1], np.hypot(cc[1], cc[2]), *pred(b.x, cc), cc[0], b.x[2]))
e_ = np.std(S, 0); K = float(np.hypot(c[1], c[2])); f = 1.0361e-7 * K**3 * p[0] * (1 - p[1]**2)**1.5; m2 = lambda i, m1=1.10: brentq(lambda m: (m * np.sin(np.radians(i)))**3 / (m1 + m)**2 - f, .01, 2)
oldv = lambda x: (lambda B: 5.94 * (np.cos(np.radians(43)) * B[:, 1] - np.sin(np.radians(43)) * B[:, 2]))(basis([15.0778, .25, 1881.199], np.array([x])))[0]; GAM = 12.208 - oldv(2003.721)  # mean velocity from the one absolute velocity printed in 2002
say('HD 30339', dict(n=len(T), chi2=round(c2, 1), dof=len(T) - 6, P=[round(p[0], 5), round(e_[0], 5)], e=[round(p[1], 4), round(e_[1], 4)], K=[round(K, 3), round(e_[2], 3)], maximum=[str(dt.datetime(2010, 1, 1) + dt.timedelta(days=float(m0[0])))[:16], round(24 * e_[3], 1), 'h', round(float(m0[1]), 2), round(e_[4], 2)], m2=[round(m2(65.61), 3), round(m2(70.18), 3), round(m2(61.04), 3)], m2_if_1p16=round(m2(65.61, 1.16), 3), gamma=[round(float(c[0]), 2), round(float(e_[5]), 2)], T0=[round(float(p[2]) + 2455197.5, 3), round(float(e_[6]), 3)], position=sexa(*(float(r['value']) for r in rd('V_hd30339_gaia.tsv') if r['quantity'] in ('ra', 'dec'))), omega=round(float(np.degrees(np.arctan2(-c[2], c[1]))), 1), old_orbit_maximum=round(GAM + 5.94 * (1 + .25 * np.cos(np.radians(43))), 1), old_orbit_mean=round(GAM, 2)))
keep = y < 30; T_, y_, s_ = T, y, s; T, y, s = T[keep], y[keep], s[keep]; r_ = minimize(lambda p: chi(p, y), p, method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-7, maxiter=9000)); say('HD 30339 without the five velocities above 30 km/s', [int((~keep).sum()), round(float(pred(r_.x, chi(r_.x, y, True)[1])[1]), 2)]); T, y, s = T_, y_, s_
# velocity foretold for other hours of 17 January 2027 (ours, nominal 2002), and where the star is up in a dark sky: approximate altitudes in degrees, star and Sun
at = lambda h: basis(p, np.array([day(2027, 1, 17, h)]))[0] @ c; say('HD 30339 by hour (UT), ours and nominal 2002', {h: [round(float(at(h)), 2), round(float(GAM + oldv(day(2027, 1, 17, h) + 5197.5)), 2)] for h in (12, 14, 16, 18)})
def alt(ra, dec, lat, lon, when_):
    D = (when_ - dt.datetime(2000, 1, 1, 12)).total_seconds() / 86400; r = np.radians; M = r(357.529 + .98560028 * D); L = r(280.459 + .98564736 * D + 1.915 * np.sin(M) + .020 * np.sin(2 * M)); ep = r(23.439 - 3.6e-7 * D); th = r((280.46061837 + 360.98564736629 * D + lon) % 360)
    a, d, T_c = r(ra), r(dec), D / 36525; a, d = a + r(T_c * (1.281 + .557 * np.sin(a) * np.tan(d))), d + r(T_c * .557 * np.cos(a))   # precession to the date
    f = lambda a, d: round(float(np.degrees(np.arcsin(np.sin(r(lat)) * np.sin(d) + np.cos(r(lat)) * np.cos(d) * np.cos(th - a)))), 0); return [f(a, d), f(np.arctan2(np.cos(ep) * np.sin(L), np.cos(L)), np.arcsin(np.sin(ep) * np.sin(L)))]
ps = {r['quantity']: float(r['value']) for r in rd('V_hd30339_gaia.tsv') if r['quantity'] in ('ra', 'dec')}
say('HD 30339 altitude, star and Sun', {n: {h: alt(ps['ra'], ps['dec'], la, lo, dt.datetime(2027, 1, 17, h)) for h in (12, 14, 16, 18)} for n, la, lo in (('Okayama', 34.577, 133.594), ('central Europe', 50, 14))})
say('HD 176865 altitude in Chile (29 S, 71 W), star and Sun', [alt(X_['ra'], X_['dec'], -29, -71, dt.datetime(*t_)) for t_ in ((2027, 3, 16, 8), (2027, 5, 9, 8))])
G_ = {r['quantity']: r['value'] for r in rd('V_hd30339_gaia.tsv')}; say('HD 30339, orbit printed by Gaia', dict(source=G_['source_id'], K=[round(float(G_['semi_amplitude_primary']), 2), round(float(G_['semi_amplitude_primary_error']), 2)], i=[round(float(G_['inclination']), 1), round(float(G_['inclination_error']), 1)], P=round(float(G_['period']), 5), e=round(float(G_['eccentricity']), 3)))
# amine solution, J/(mol K) at 353.15 K: ours, by linear interpolation between two measured mass fractions (0.3005 and 0.4000, 0.1 MPa, Concepcion et al. 2023, Table 7) to the mole fraction 0.10
Ma, Mw = 89.138, 18.015; M_ = .1 * Ma + .9 * Mw; wa = .1 * Ma / M_; ia = M_ * (4.272 + (wa - .3005) / (.4000 - .3005) * (4.093 - 4.272)); say('amine: our interpolation, J/(mol K); 123 above it by per cent', [round(float(ia), 1), round(100 * (123 / float(ia) - 1), 1)])
json.dump(V, open(O / 'values.json', 'w'), indent=1, default=float)
