"""stage3_numerically_suggested.py -- third pass, on the graphs still open after stage 2.

Up to 30 numerical solutions per graph; each is tried first for a fixed-point proof ('kantD') and then for a
numerically-suggested certificate ('structD').  Errors on one graph leave it unchanged.
Output: <input>.D<w> and <input>.Dcert<w>.
"""
import sys, json
from numerical_search import numsearch
from numerically_suggested import guided2
from fixed_point_proof import certify
from graphs import from_g6
inp, w, W = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
out = open(f'{inp}.D{w}', 'w'); cf = open(f'{inp}.Dcert{w}', 'w')

def process(g, UB, n, E):
    r = n - UB
    for seed in range(40, 70):
        try:
            s, info = numsearch(n, E, r, tries=8, seed=seed)
            if not s: continue
            Wn, D, emin = info
            ok, _ = certify(n, E, r, Wn, D, bits=50)
            if ok: return 'kantD', json.dumps([g, 'kant', Wn.tolist(), list(map(int, D))])
            got = guided2(n, E, r, Wn, D, tries=60, seed=seed)
            if got: return 'structD', json.dumps([g, 'int', got[0], got[1]])
        except Exception as e:
            print('stage 3 error', g, seed, repr(e), file=sys.stderr)
    return None, None

for ln, line in enumerate(open(inp)):
    if ln % W != w: continue
    p = line.split(); g = p[0]; UB, LB = int(p[3]), int(p[4]); n, E = from_g6(g)
    st = p[5]
    new, c = process(g, UB, n, E)
    if new: st = new; LB = UB; cf.write(c + '\n')
    out.write(f'{" ".join(p[:3])} {UB} {LB} {st}\n'); out.flush(); cf.flush()
    print(g, st, flush=True)
