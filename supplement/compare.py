"""Compares out/, tables/ and figures/ with reference/ (the results printed in the paper) and says how many entries were recomputed and agree.
Ends with an error code when an entry or a table differs. Figures are compared by bytes and only reported: another version of matplotlib changes them."""
import json
from pathlib import Path
H = Path(__file__).resolve().parent; R, O = H / 'reference', H / 'out'
def same(a, b):
    if isinstance(a, dict) and isinstance(b, dict): return set(a) - {'taken_from_reference'} == set(b) - {'taken_from_reference'} and all(same(a[k], b[k]) for k in b if k != 'taken_from_reference')
    if isinstance(a, list) and isinstance(b, list): return len(a) == len(b) and all(map(same, a, b))
    if isinstance(a, float) or isinstance(b, float): return a == b or (a != a and b != b) or abs(a - b) <= 1e-6 * max(abs(a), abs(b))
    return a == b
bad = 0
for f in ('table', 'checks', 'separate', 'values'):
    a, b = (json.load(open(d / f'{f}.json')) for d in (O, R)); t = [k for k in b if 'taken_from_reference' in a[k]] if f == 'table' else a.get('taken_from_reference', []); w = [k for k in b if k not in t and not (k in a and same(a[k], b[k]))] + [k for k in a if k not in b and k != 'taken_from_reference']; bad += len(w); print(f'{f}.json: {len(b) - len(t)} entries recomputed, {len(b) - len(t) - len(w)} equal those of the paper; {len(t)} taken over' + (f'; differ: {w}' if w else ''))
for d in ('tables', 'figures'):
    for f in sorted((R / d).iterdir()): g = H / d / f.name; e = g.exists() and f.read_bytes() == g.read_bytes(); bad += d == 'tables' and not e; print(f'{d}/{f.name}:', 'identical' if e else 'differs in bytes')
print('(entries that combine several relations use the stored shares of the missing ones, see out/NOT_RECOMPUTED.txt)')
print('all recomputed entries agree' if not bad else f'{bad} entries differ')
raise SystemExit(int(bool(bad)))
