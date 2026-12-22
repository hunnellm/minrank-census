"""stage4_heavier_search.py -- last pass of the census on the graphs still open: longer twin-certificate search and
30 more numerical starting points for the fixed-point proof ('twinC', 'kantC').  Errors leave the graph open.
Output: <input>.C<w> and <input>.Ccert<w>.
"""
import sys, json
import gram_certificates
from numerical_search import numsearch
from fixed_point_proof import certify
from graphs import from_g6
inp = sys.argv[1]; w, W = int(sys.argv[2]), int(sys.argv[3])
out = open(f'{inp}.C{w}', 'w'); cf = open(f'{inp}.Ccert{w}', 'w')

def process(ln, g, n, E, adj, r):
    try:
        res = gram_certificates.search3(n, adj, r, tries=1500, seed=100 + ln)
        if res:
            assert gram_certificates.check(n, E, *res)
            return 'twinC', json.dumps([g, 'int', res[0], res[1]])
    except Exception as e:
        print('stage 4 error', g, repr(e), file=sys.stderr)
    for seed in range(10, 40):
        try:
            s, info = numsearch(n, E, r, tries=10, seed=seed)
            if not s: continue
            Wn, D, emin = info
            ok, why = certify(n, E, r, Wn, D, bits=50)
            if ok: return 'kantC', json.dumps([g, 'kant', Wn.tolist(), list(map(int, D))])
        except Exception as e:
            print('stage 4 error', g, seed, repr(e), file=sys.stderr)
    return None, None

for ln, line in enumerate(open(inp)):
    if ln % W != w: continue
    p = line.split(); g = p[0]; UB, LB = int(p[3]), int(p[4]); n, E = from_g6(g); r = n - UB
    adj = [set() for _ in range(n)]
    for a, b in E: adj[a].add(b); adj[b].add(a)
    st = p[5]
    new, c = process(ln, g, n, E, adj, r)
    if new: st = new; LB = UB; cf.write(c + '\n')
    out.write(f'{" ".join(p[:3])} {UB} {LB} {st}\n'); out.flush(); cf.flush()
