"""Recomputes every check sum of RECEIPTS.tsv that can be tested with the texts in this folder, and looks it up in the file that kept it.  usage: python receipts.py"""
import csv, hashlib
from pathlib import Path
H = Path(__file__).resolve().parent; bad = n = 0
for r in csv.DictReader(open(H / 'RECEIPTS.tsv', encoding='utf-8'), delimiter='\t'):
    if r['can be tested here'] != 'yes': print('not testable ', r['text']); continue
    h = hashlib.sha256((H / r['text']).read_bytes()[:int(r['bytes covered from the start'])]).hexdigest(); kept = (H / r['check sum kept in']).read_text(encoding='utf-8'); ok = h == r['sha256'] and h in kept; n += 1; bad += not ok; print('agrees       ' if ok else 'DIFFERS      ', r['text'], r['bytes covered from the start'], 'bytes', r['time of the check sum (UTC, own clock)'])
print(n, 'tested,', bad, 'differ'); raise SystemExit(bad > 0)
