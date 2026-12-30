"""The two figures of the paper, from out/ and input/.  usage: figures.py FOLDER"""
import json, sys, csv, collections
import numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import norm
from census import R, O, FULL, WITHHELD, PARTIAL, where, note, ref, num
from values import GAM, basis, p as PAR, c as CO, T as TT, y as VV, s as SS
F = sys.argv[1]; T = json.load(open(O / 'table.json')); PU = np.load(O / 'pulls.npz')
plt.rcParams.update({'font.family': 'serif', 'font.serif': ['STIXGeneral', 'DejaVu Serif'], 'mathtext.fontset': 'stix', 'font.size': 9, 'axes.linewidth': .6, 'xtick.direction': 'in', 'ytick.direction': 'in', 'pdf.fonttype': 42})
BL, OR, GR, RD = '#1f4e9c', '#c8641b', '#7a7a7a', '#b02020'
rd = lambda f: list(csv.DictReader(open(where(f), encoding='utf-8'), delimiter='\t'))
law = [k for k in R if R[k][6] == 'p' and R[k][4] == 'L']; two = [k for k in R if R[k][6] == 'p' and R[k][4] == 'T']; com = [k for k in R if R[k][6] == 'c']; own = [k for k in R if R[k][6] == 'o']
# 1 -------- (a) shares beyond z, (b) percentiles by relation
z = np.linspace(0, 10, 401); CU = {} if FULL else ref('curves.json'); sf = lambda k: np.array([np.mean(abs(PU[k]) > x) for x in z]) if k in PU else np.array(CU[k]); gone = [k for k in law + two + com if k not in PU]
if gone: note('figures.py, Fig. 1a: curves of relations ' + ', '.join(str(R[k][0]) for k in gone) + ' drawn from reference/curves.json; Fig. 1b: points for all unavailable or partial relations, including 34, from reference/table.json')
json.dump({k: sf(k).tolist() for k in WITHHELD + PARTIAL if k in law + two + com}, open(O / 'curves.json', 'w')); av = lambda ks: np.mean([sf(k) for k in ks], 0)
fig, (ax, bx) = plt.subplots(1, 2, figsize=(6.9, 3.75), gridspec_kw=dict(width_ratios=[1.12, 1]))
for k in law: ax.plot(z, np.where(sf(k) > 0, sf(k), np.nan), color=BL, lw=.45, alpha=.35)
ax.plot(z, 2 * norm.sf(z), 'k:', lw=1.1); ax.text(3.35, 1.2e-3, 'normal law', fontsize=7)
ax.plot(z, av(com), color=GR, lw=1.4, ls='-.', label='cross-checks, data bank and own fits (13)'); ax.plot(z, av(law), color=BL, lw=2.1, label='cross-checks, nominal scale (14)'); ax.plot(z, av(two), color=OR, lw=1.9, ls='--', label='repeats, nominal scale (6)')
for n, (mk, v) in {'nuclear': ('s', [.38, .16, .082, .033, .009]), 'particle': ('^', [.41, .16, .075, .024, .004])}.items(): ax.plot([1, 2, 3, 5, 10], v, mk, color='k', mfc='white', ms=4.5, lw=0, label=f'repeats, {n}, Ref. [1]', clip_on=False, zorder=5)
ax.set_yscale('log'); ax.set_ylim(1e-3, 1); ax.set_xlim(0, 10); ax.set_xlabel('$z$, nominal errors'); ax.set_ylabel('share of comparisons with $|d|/s>z$'); ax.legend(fontsize=6.3, frameon=False, loc='upper right', borderaxespad=.1, handlelength=2.6); ax.set_title('(a)', fontsize=9, loc='left')
yy = 0; tk, lb = [], []
for n, ks, col in (('cross-checks', law, BL), ('repeats', two, OR), ('data bank, own fits', com, GR), ('errors partly ours', own, RD)):
    bx.text(.265, yy + (2.4 if ks is law else 0), n, color=col, fontsize=6.4, ha='left', va='center', style='italic')
    for k in ks: t = T[k]; bx.plot([t['q68_lo'], t['q68_hi']], [yy, yy], color=col, lw=.9); bx.plot(t['q68'], yy, 'o', color=col, ms=2.9); bx.plot(t['q95'], yy, 'D', color=col, mfc='white', ms=2.7, mew=.7); tk.append(yy); lb.append(str(R[k][0])); yy += 1
    yy += .8
for v in (1, 2): bx.axvline(v, color='k', lw=.7, ls=':')
bx.set_xscale('log'); bx.set_xlim(.25, 40); bx.set_xticks([.3, 1, 2, 5, 10, 20]); bx.set_xticklabels(['0.3', '1', '2', '5', '10', '20']); bx.minorticks_off(); bx.set_yticks(tk); bx.set_yticklabels(lb, fontsize=5.4); bx.tick_params(axis='y', length=0, pad=2); bx.set_ylim(yy, -1); bx.set_xlabel('percentiles of $|d|/s$: dots 68, diamonds 95'); bx.set_ylabel('relation number', labelpad=2); bx.set_title('(b)', fontsize=9, loc='left')
fig.tight_layout(pad=.3, w_pad=1.); fig.savefig(F + '/fig1.pdf'); plt.close(fig)
# 2 -------- three examples
fig, A = plt.subplots(1, 3, figsize=(6.9, 2.35), gridspec_kw=dict(width_ratios=[.9, 1.1, 1.2])); g = collections.defaultdict(list)
for r in rd('P_flow.tsv'):
    if r['method'] == 'Flow calorimetry': g[(r['group'], r['system'], r['doi_cp'])].append((float(r['forced']) - float(r['slope_rel_per_100MPa'])) / float(r['kT_per_100MPa']))
a = sorted(np.median(v) for k, v in g.items() if k[0] == '1'); b = sorted(np.median(v) for k, v in g.items() if k[0] == '0')
ax = A[0]; ax.axhline(0, color='k', lw=.8, ls=':'); ax.plot(np.linspace(-.3, .3, len(a)), a, 'o', color=RD, ms=3); ax.plot(1 + np.linspace(-.25, .25, len(b)), b, 's', color=BL, mfc='white', ms=3); ax.set_xticks([0, 1]); ax.set_xticklabels([f'eight papers\n({len(a)} sets)', f'other papers\n({len(b)} sets)'], fontsize=8); ax.set_xlim(-.55, 1.5); ax.set_ylabel('excess fall of $c_p$ / compression'); ax.set_title('(a) flow calorimetry', fontsize=9)
L = [r for r in rd('P_glaciers.tsv') if r['calving'] == '0' and r['slip'] == '0' and np.isfinite(num(r['winter']))]; ax = A[1]; w = np.array([num(r['winter']) for r in L]); d = np.array([float(r['diff']) for r in L]); ax.axhline(0, color='k', lw=.8, ls=':'); ax.axvline(.8, color=GR, lw=.6); ax.plot(w[w < .8], d[w < .8], 'o', color=RD, ms=2.7); ax.plot(w[w >= .8], d[w >= .8], 's', color=BL, mfc='white', ms=2.7); ax.set_ylim(-1.95, 1.35); ax.set_xlim(-.3, 4); ax.set_xlabel('winter balance (m water)'); ax.set_ylabel('stakes $-$ surveys (m water/yr)'); ax.set_title('(b) glaciers', fontsize=9); assert (d > -1.95).all() and (d < 1.35).all() and (w > -.3).all() and (w < 4).all()
ax = A[2]; P0, e, T0 = PAR; ph = ((TT - T0) / P0) % 1; x = np.linspace(0, 1, 600); m = basis(PAR, T0 + x * P0) @ CO; Bo = basis(np.array([P0, .25, T0]), T0 + x * P0); om = np.radians(43); old = GAM + 5.94 * (np.cos(om) * Bo[:, 1] - np.sin(om) * Bo[:, 2])
for o in (0, 1): ax.plot(x + o, m, color=RD, lw=1.1); ax.errorbar(ph + o, VV, SS, fmt='o', color=RD, ms=2.4, lw=.6); ax.plot(x + o, old, color=BL, lw=1.1, ls='--')
ax.set_xlim(.4, 1.6); ax.set_ylim(5, 40); ax.set_xlabel('phase of the 15.08-day orbit'); ax.set_ylabel('velocity (km/s)'); ax.text(.44, 35.8, 'Gaia, 33 epochs', color=RD, fontsize=8); ax.text(.44, 24.2, 'nominal 2002', color=BL, fontsize=8); ax.set_title('(c) HD 30339', fontsize=9); fig.tight_layout(pad=.3, w_pad=.8); fig.savefig(F + '/fig2.pdf'); plt.close(fig)
