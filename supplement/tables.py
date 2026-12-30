"""Writes the tables of the paper that hold computed numbers from out/table.json and out/checks.json.  usage: tables.py FOLDER"""
import json, sys
from relations import R, SCALE
from census import O
T = json.load(open(O / 'table.json')); C = json.load(open(O / 'checks.json')); F = sys.argv[1]
U = {'ln': (100, r'\%'), 'per 100 MPa': (100, r'\%/100\,MPa'), 'periods': (1e3, r'$10^{-3}P$'), 'rad': (1e3, 'mrad')}
def g(x, sg=False):
    a = abs(x); t = f'{x:.0f}' if a >= 99.5 else f'{x:.1f}' if a >= 9.95 else f'{x:.2f}' if a >= .0995 else f'{x:.3f}'
    if float(t) == 0: return '0'
    return ('$' + ('+' if x > 0 and sg else '') + t + '$') if (sg or x < 0) else t
def pc(x): return f'{100*x:.0f}' if 100 * x >= 9.95 else f'{100*x:.1f}'
sp = lambda n: f'{n:,}'.replace(',', r'\,')
def row(k):
    r, t = R[k], T[k]; m, u = U.get(r[7], (1, r[7])); mark = {'F': '', 'A': 'a', 'P': 'b'}[r[5]]; mk = ','.join(x for x in (mark, SCALE.get(k, '')) if x); mk = f'$^{{{mk}}}$' if mk else ''
    ff = lambda v: f'{v:.1f}' if v >= 9.95 else f'{v:.2f}'
    dim = '--- & --- & --- & ---' if u == 'mixed' else f"{g(m*t['median'], True)} & {g(m*t['S'])} & {g(m*t['med_s'])} & {u}"   # two units in one relation: no median, no scatter
    return f"{r[0]}{mk} & \\cell{{{r[2]} \\textit{{({r[3]})}}}} & {sp(t['n'])} & {sp(t['groups'])} & {dim} & {pc(t['gt2'])} & {pc(t['gt3'])} & {pc(t['gt5'])} & {ff(t['q68'])} & {ff(t['q68_lo'])}--{ff(t['q68_hi'])} & {ff(t['q95'])}\\\\"
H = r"""\begin{tabular}{@{}l@{\hspace{2pt}}p{6.75cm}@{\hspace{3pt}}r@{\hspace{4pt}}r@{\hspace{4pt}}r@{\hspace{4pt}}r@{\hspace{4pt}}r@{\hspace{3pt}}l@{\hspace{4pt}}r@{\hspace{4pt}}r@{\hspace{4pt}}r@{\hspace{5pt}}r@{\hspace{4pt}}c@{\hspace{4pt}}r@{}}
\toprule
No. & Relation \textit{(what ties the two sides)} & $n$ & clusters & median & $S$ & $\tilde s$ & unit & $>\!2$ & $>\!3$ & $>\!5$ & $q_{68}$ & range & $q_{95}$\\
\midrule
"""
def write(name, groups):
    with open(f'{F}/{name}.tex', 'w') as h:
        h.write(H)
        for i, (t, ks) in enumerate(groups): h.write(('\\addlinespace[2pt]\n' if i else '') + f'\\multicolumn{{14}}{{@{{}}l}}{{\\textbf{{{t}}}}}\\\\\n' + '\n'.join(row(k) for k in ks) + '\n')
        h.write('\\bottomrule\n\\end{tabular}\n')
s = lambda o, k='LT': [q for q in R if R[q][6] in o and R[q][4] in k]
write('tab_nominal', [('Cross-checks: two different quantities', s('p', 'L')), ('Repeats: one quantity measured twice', s('p', 'T'))])
write('tab_other', [('Errors from the data bank of thermophysical measurements (95 per cent values, halved), from the WebBook and from our fits', s('c')), ('Errors partly estimated here', s('o'))])
N = {'all relations, as defined': r'\textbf{all relations, as defined}', 'version 1: transverse residual without covariance (12, 13), error of e omitted (9)': 'transverse, no covariance (12, 13); omit $e$ error (9)', 'transverse residual instead of angle in 12 and 13': 'transverse residual, not angle, in 12, 13', '14 (radial speed) counted as repeat': '14 counted as a repeat', '2 and 14 counted as repeats': '2 and 14 counted as repeats', '14 and 20 exchanged': '14 and 20 exchanged', 'only relations in the initial plans': 'only relations in the initial plans', 'initial plans plus dated additions': 'initial plans plus dated additions', 'one vote per cluster inside each relation': 'one vote per cluster in each relation', 'every comparison one vote': 'one vote per comparison, pooled', 'every cluster one vote': 'one vote per cluster, pooled', 'without 7, 8, 20 (error scale incomplete)': 'without 7, 8, 20 (incomplete errors)', 'without 2, 7, 8, 20': 'without 2, 7, 8, 20', 'errors enlarged as in our first run': 'first-run enlargements, revised data (not 9, 12, 13)', 'exact zeros dropped': 'exact ties dropped everywhere', 'timing errors in 18 halved (their definition is unclear)': 'timing errors in 18 halved', 'without relations 2, 5, 9 to 17 and 19 (relation 1 still uses ENSDF)': 'omit 2, 5, 9--17 and 19', '9, 12 and 13 selected by the rules written before the first look': '9, 12, 13: sample cuts first written', 'eclipsing stars as a 15th cross-check, the 74 of the first run': 'eclipsing stars added, 74 entries as reported', 'eclipsing stars as a 15th cross-check, the 48 that meet the written rule': 'eclipsing stars added, 48 by the period cut'}
sg = lambda x: '0.0' if abs(x) < .05 else f'${x:+.1f}$'   # no sign on a rounded zero
rows = []
for q in C['sensitivity']: n = N.get(q[0], q[0]); rows.append(f"{n} & {q[1]}:{q[2]} & {q[3]:.1f} & {q[4]:.1f} & {sg(q[5])} & {sg(q[6]-q[7])}\\\\")
with open(f'{F}/tab_sens.tex', 'w') as h: h.write('\\begin{tabular}{@{}l@{\\hspace{5pt}}c@{\\hspace{5pt}}r@{\\hspace{5pt}}r@{\\hspace{5pt}}r@{\\hspace{6pt}}r@{}}\n\\toprule\nRule & relations & cross & repeat & diff. & diff.\\\\[-1pt]\n & & $>\\!2$ & $>\\!2$ & $>\\!2$ & $>\\!3$\\\\\n\\midrule\n' + rows[0] + '\n\\addlinespace[2pt]\n' + '\n'.join(rows[1:]) + '\n\\bottomrule\n\\end{tabular}\n')
q = C['lifetime rules']; lab = [('all', 'keep all'), ('drop equal value and equal error', 'drop equal value and error'), ('drop equal value (used here)', 'drop equal value (used)'), ('collapse equal values of a level first', 'merge equal values of a level')]
with open(f'{F}/tab_ties.tex', 'w') as h: h.write('\\begin{tabular}{@{}l@{\\hspace{5pt}}r@{\\hspace{5pt}}r@{\\hspace{5pt}}r@{}}\n\\toprule\nRule & pairs & $q_{68}$ & $>\\!2$\\\\\n\\midrule\n' + '\n'.join(f"{n} & {sp(q[k][0])} & {q[k][1]:.2f} & {100*q[k][2]:.1f}\\\\" for k, n in lab) + '\n\\bottomrule\n\\end{tabular}\n')
z = C['power']; D_ = C['difference']; J_ = {'2': 1, '3': 2, '5': 3}
with open(f'{F}/tab_power.tex', 'w') as h: h.write('\\begin{tabular}{@{}l@{\\hspace{5pt}}r@{\\hspace{5pt}}r@{\\hspace{5pt}}r@{\\hspace{5pt}}r@{}}\n\\toprule\nBeyond & diff. & 50\\% & 80\\% & 8 points\\\\\n\\midrule\n' + '\n'.join(f"{k} errors & ${100*D_['value'][J_[k]]:+.1f}$ & {100*z[k]['detect50']:.1f} & {100*z[k]['detect80']:.1f} & {'$>$99' if z[k]['power_at_8'] > .99 else format(100*z[k]['power_at_8'], '.0f')}\\%\\\\" for k in '235') + '\n\\bottomrule\n\\end{tabular}\n')
V = json.load(open(O / 'values.json')); a, b, e = V['HD 30339'], V['HD 176865 elements'], V['HD 176865 separations']
with open(f'{F}/tab_eph.tex', 'w') as h: h.write('\\begin{tabular}{@{}lcccccccc@{}}\n\\toprule\nStar & right ascension, declination & $P$ (d) & $T_0$ (BJD) & $e$ & $\\omega$ & amplitudes (km/s) & mean (km/s)\\\\\n\\midrule\n' + f"HD 30339 & {a['position']} & {a['P'][0]:.5f}(30) & {a['T0'][0]:.2f}({round(100*a['T0'][1])}) & {a['e'][0]:.3f}(6) & ${a['omega']:.1f}^\\circ$ & {a['K'][0]:.2f}(8) & {a['gamma'][0]:.2f}(5)\\\\\nHD 176865 & {b['position']} & {b['P'][0]:.4f}({round(1e4*b['P'][1])}) & {b['T0'][0]:.2f}({round(100*b['T0'][1])}) & {b['e'][0]:.3f}({round(1000*b['e'][1])}) & ${b['omega'][0]:.1f}^\\circ$ & {e['K'][0]:.1f}, {e['K'][1]:.1f} & ${b['gamma'][0]:.1f}$(1)\\\\\n" + '\\bottomrule\n\\end{tabular}\n')
