"""Count target PSMs at q <= 0.01 by target-decoy competition (TDC).

Usage: tdc.py tide-search.txt SCORE_COLUMN {high|low}
One row per spectrum/charge is expected (top-match 1, concat T)."""
import csv, sys
path, col, better = sys.argv[1:]
rows = list(csv.DictReader(open(path), delimiter="\t"))
rows.sort(key=lambda r: float(r[col]), reverse=(better == "high"))
t = d = 0
qs = []
for r in rows:
    if r["target/decoy"] == "target": t += 1
    else: d += 1
    qs.append(((d + 1) / max(t, 1), r["target/decoy"] == "target"))
q_min, n = float("inf"), 0
for q, is_t in reversed(qs):
    q_min = min(q_min, q)
    if is_t and q_min <= 0.01: n += 1
print(n)
