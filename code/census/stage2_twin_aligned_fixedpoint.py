"""stage2_twin_aligned_fixedpoint.py -- second pass, on the graphs stage 1 left open.

For each graph, at nullity UB:
  1. twin certificate (search3), then aligned-position search (search2)          -> 'twin' / 'gram2'
  2. numerical solution + fixed-point proof (4 starting seeds)                    -> 'kant'
  3. otherwise 'deficient' (numerical solution found, but the proof failed) or 'nonum' (none found); for these the
     same searches try nullity UB - 1, to establish LB = UB - 1.
Any unexpected error on one graph marks it 'nonum' (it then goes on to stages 3 and 4) instead of stopping the chunk.
Output: <input>.B<w> (same columns as stage 1) and <input>.Bcert<w>.
"""
import sys, json
import gram_certificates
from numerical_search import numsearch
from fixed_point_proof import certify
from graphs import from_g6
inp, w, W = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
out = open(f'{inp}.B{w}', 'w'); cf = open(f'{inp}.Bcert{w}', 'w')

def tryk(n, E, r, seeds=4, tries=3):
    why = 'nonum'
    for seed in range(seeds):
        s, info = numsearch(n, E, r, tries=tries, seed=seed)
        if not s: continue
        W_, D, emin = info
        ok, res = certify(n, E, r, W_, D)
        if ok: return 'kant', (W_, D)
        why = 'deficient'
    return why, None

def process(ln, g, UB, LB, n, E, adj):
    """returns (status, LB, certificate line or None)"""
    res = gram_certificates.search3(n, adj, n - UB, tries=150, seed=ln); st3 = res is not None
    if not res: res = gram_certificates.search2(n, adj, n - UB, tries=300, seed=ln)
    if res:
        assert gram_certificates.check(n, E, *res)
        return ('twin' if st3 else 'gram2'), UB, json.dumps([g, 'int', res[0], res[1]])
    st, wd = tryk(n, E, n - UB)
    if st == 'kant':
        return 'kant', UB, json.dumps([g, 'kant', wd[0].tolist(), list(map(int, wd[1]))])
    if LB < UB - 1:
        r2 = gram_certificates.search3(n, adj, n - UB + 1, tries=100, seed=ln) or gram_certificates.search2(n, adj, n - UB + 1, tries=200, seed=ln)
        if r2: LB = UB - 1
        else:
            s2, _ = tryk(n, E, n - UB + 1, seeds=2)
            if s2 == 'kant': LB = UB - 1
    return st, LB, None

for ln, line in enumerate(open(inp)):
    if ln % W != w: continue
    p = line.split(); g = p[0]; UB, LB = int(p[3]), int(p[4]); n, E = from_g6(g)
    adj = [set() for _ in range(n)]
    for a, b in E: adj[a].add(b); adj[b].add(a)
    try:
        st, LB, c = process(ln, g, UB, LB, n, E, adj)
        if c: cf.write(c + '\n')
    except Exception as e:
        print('stage 2 error', g, repr(e), file=sys.stderr); st = 'nonum'
    out.write(f'{" ".join(p[:3])} {UB} {LB} {st}\n'); out.flush(); cf.flush()
