"""finish_chunk.py -- run inside a chunk directory after all four stages.

Merges the stage outputs and re-verifies every certificate with separate code (Gram certificates by exact
arithmetic, fixed-point proofs by rerunning the exact contraction test).  A value that needed a certificate is only
accepted if its certificate passes.  Writes
  final.txt       graph6 Z Zhat M method     (M = '?' if still open)
  unresolved.txt  graph6 Z Zhat UB LB        (the open graphs, for followup/settle_open_graphs.py)
  summary.json    counts by method and by (Z - Zhat, Zhat - M), certificate failures (should be 0)
"""
import json, os, sys
from collections import Counter
from graphs import from_g6
from fixed_point_proof import certify
import numpy as np

rows = {}
for fn in ['g.ub.res0', 'open.txt.B0', 'leftB.txt.D0', 'leftD.txt.C0']:
    if os.path.exists(fn):
        for l in open(fn):
            p = l.split(); rows[p[0]] = p[:6]

# re-verify certificates (separate code path from the searches)
verified = set(); bad = []
def vint(g, V, D):
    n, E = from_g6(g); Es = {frozenset(e) for e in E}; r = len(D)
    if len(V) != n or any(len(v) != r for v in V): return False
    for i in range(n):
        for j in range(i + 1, n):
            a = sum(V[i][k] * D[k] * V[j][k] for k in range(r))
            if (a != 0) != (frozenset((i, j)) in Es): return False
    return True
def vkant(g, W, D):
    n, E = from_g6(g); W = np.array(W)
    return certify(n, E, W.shape[0], W, D, bits=40)[0] or certify(n, E, W.shape[0], W, D, bits=50)[0]
for fn in ['g.ub.cert0', 'open.txt.Bcert0', 'leftB.txt.Dcert0', 'leftD.txt.Ccert0']:
    if not os.path.exists(fn): continue
    for l in open(fn):
        rec = json.loads(l)
        if len(rec) == 3: g, kind, V, D = rec[0], 'int', rec[1], rec[2]   # stage-A format
        else: g, kind, V, D = rec
        ok = vint(g, V, D) if kind == 'int' else vkant(g, V, D)
        (verified.add(g) if ok else bad.append(g))

NEEDS_CERT = {'gram', 'gram2', 'twin', 'twinC', 'structD', 'kant', 'kantC', 'kantD'}
meth = Counter(); rel = Counter(); unres = []; final = []; missing = []
for g, p in rows.items():
    z, zh, ub, lb, st = int(p[1]), int(p[2]), int(p[3]), int(p[4]), p[5]
    if lb == ub and st in NEEDS_CERT and g not in verified:
        missing.append(g); lb = ub - 1                     # do not trust an unverified value
    if lb < ub or st == 'inconsistent':
        unres.append(f'{g} {z} {zh} {ub} {lb}\n'); final.append(f'{g} {z} {zh} ? {st}\n'); meth['unresolved'] += 1
        continue
    M = ub; meth[st] += 1; rel[f'{z - zh},{zh - M}'] += 1
    assert M <= zh <= z, g
    final.append(f'{g} {z} {zh} {M} {st}\n')
open('final.txt', 'w').writelines(final)
open('unresolved.txt', 'w').writelines(unres)
json.dump(dict(graphs=len(rows), methods=meth, gaps=rel, unresolved=len(unres),
               cert_failures=len(bad), cert_missing=len(missing)), open('summary.json', 'w'))
