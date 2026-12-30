"""HD 176865: two spectra moving in opposite phase, separated in Fourier space from 84 single spectra of Gaia DR4 (input/V_hd176865_spectra.npz).
The phases come from the published orbit; free are the two velocity amplitudes and the two unknown spectra. Writes out/separate.json"""
import json, numpy as np
from scipy.optimize import minimize
from census import O, where
c0 = 299792.458; Z = np.load(where('V_hd176865_spectra.npz')); E = {l.split('\t')[0]: l.rstrip('\n').split('\t')[1] for l in open(where('V_hd176865.tsv'))}
P, e, w, T0 = float(E['period']), float(E['eccentricity']), np.radians(float(E['arg_periastron'])), float(E['t_periastron']) + 2739.375   # days after 2010-01-01 (BJD 2455197.5)
def shape(t):
    M = 2 * np.pi * (((np.asarray(t, float) - T0) / P) % 1); x = M + e * np.sin(M)
    for _ in range(60): x = x - (x - e * np.sin(x) - M) / (1 - e * np.cos(x))
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(x / 2), np.sqrt(1 - e) * np.cos(x / 2)); return np.cos(nu + w) + e * np.cos(w)
def prepare():
    F, S, t = Z['flux'].astype(float), Z['error'].astype(float), Z['time']; lam = np.linspace(846, 870, F.shape[1]); N = 1024; g = np.linspace(np.log(847.2), np.log(868.8), N); G = []; s = []
    for f, u in zip(F, S): ok = np.isfinite(f); G.append(np.interp(np.exp(g), lam[ok], f[ok])); s.append(np.nanmedian(u))
    G = np.array(G); m = np.median(G, 0); x = np.linspace(-1, 1, N); G = np.array([f / np.polynomial.legendre.legval(x, np.polynomial.legendre.legfit(x, f / m, 4)) for f in G]) - 1
    k = np.minimum(np.arange(N), np.arange(N)[::-1]) / 40; return np.array(t), np.fft.rfft(G * (.5 - .5 * np.cos(np.pi * np.clip(k, 0, 1))), axis=1), np.array(s), (g[1] - g[0]) * c0, N
if __name__ == '__main__':
    t, D, s, dv, N = prepare(); o = shape(t); R = {}
    def fit(sel, lo=3, hi=300):
        k = np.arange(lo, hi); W = 1 / s[sel, None]; d = D[sel][:, lo:hi] * W; ph = -2j * np.pi * k * o[sel, None] / dv / N
        def chi(v, two=True):
            A = np.exp(ph * v[0]) * W; r = d - A * ((A.conj() * d).sum(0) / (abs(A)**2).sum(0))
            if not two: return float((abs(r)**2).sum())
            B = np.exp(-ph * v[1]) * W; B = B - A * ((A.conj() * B).sum(0) / (abs(A)**2).sum(0)); return float((abs(r)**2).sum() - (abs((B.conj() * r).sum(0))**2 / (abs(B)**2).sum(0)).sum())
        q = min((minimize(chi, x0, method='Nelder-Mead', options=dict(xatol=.01, fatol=1e-6 * chi(x0))) for x0 in ([22, 40], [30, 60], [40, 50])), key=lambda z: z.fun); one = minimize(lambda v: chi(v, False), [22.5], method='Nelder-Mead'); return [round(float(v), 1) for v in q.x], round(float(one.x[0]), 1), round(one.fun / q.fun, 2)
    al = np.ones(len(t), bool)
    for n, sel, lo, hi in (('all 84', al, 3, 300), ('first half', t < np.median(t), 3, 300), ('second half', t >= np.median(t), 3, 300), ('narrow lines only', al, 100, 300), ('middle frequencies', al, 12, 115)): R[n] = fit(sel, lo, hi); print(n, 'K1, K2', R[n][0], '| one star K', R[n][1], '| misfit ratio', R[n][2])
    json.dump(R, open(O / 'separate.json', 'w'), indent=1)
