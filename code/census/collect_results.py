"""collect_results.py -- combine the finished chunks into results/ and print the census summary.

Writes results/M<ORDER>.txt (graph6 Z Zhat M method, one line per graph), results/M_lt_Zhat.txt (graphs with
M < Zhat) and results/unresolved.txt (graph6 Z Zhat UB LB).  Environment: OUT (output directory), MOD (number of
chunks), ORDER (9 or 10).
"""
import json, os, sys, glob
from collections import Counter
out = os.environ.get('OUT', '.'); MOD = int(os.environ.get('MOD', '400')); ORDER = os.environ.get('ORDER', '10')
EXPECTED = {'9': '261,080', '10': '11,716,571'}
parts = sorted(glob.glob(f'{out}/parts/*/done'))
tot = Counter(); meth = Counter(); gaps = Counter()
os.makedirs(f'{out}/results', exist_ok=True)
with open(f'{out}/results/M{ORDER}.txt', 'w') as fM, open(f'{out}/results/unresolved.txt', 'w') as fU, \
     open(f'{out}/results/M_lt_Zhat.txt', 'w') as fL:
    for d in parts:
        d = os.path.dirname(d); s = json.load(open(f'{d}/summary.json'))
        for k in ('graphs', 'unresolved', 'cert_failures', 'cert_missing'): tot[k] += s[k]
        meth.update(s['methods']); gaps.update(s['gaps'])
        for l in open(f'{d}/final.txt'):
            fM.write(l); p = l.split()
            if p[3] != '?' and int(p[3]) < int(p[2]): fL.write(l)
        fU.write(open(f'{d}/unresolved.txt').read())
print(f'parts finished: {len(parts)} / {MOD}')
print(f'graphs: {tot["graphs"]:,}' + (f'   (complete: {EXPECTED.get(ORDER, "?")} expected)' if len(parts) == MOD else ''))
print(f'unresolved: {tot["unresolved"]}   certificate failures: {tot["cert_failures"]}   missing certificates: {tot["cert_missing"]}')
print('by method:'); [print(f'  {v:>10,}  {k}') for k, v in meth.most_common()]
print('(Z - Zhat, Zhat - M):'); [print(f'  {k}: {v:,}') for k, v in sorted(gaps.items())]
print(f'results written to {out}/results/ (M{ORDER}.txt, M_lt_Zhat.txt, unresolved.txt)')
