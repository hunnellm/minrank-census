"""stage1_formulas_deletion_gram.py -- first pass over one chunk of graphs.

Input: the output of zero_forcing_bounds (one line per graph: graph6, Z, Zhat, Zhat(G-0), ..., Zhat(G-(n-1))).
For each graph:
  1. M(G - v) for every v: equal to Zhat(G - v), except when G - v is one of the five order-9 graphs in KNOWN9;
  2. upper bound  UB = min(Zhat(G), min_v M(G - v) + 1)  and lower bound  LB = max_v M(G - v) - 1
     (|M(G) - M(G - v)| <= 1);
  3. exact value from the cut vertex / 2-separation formulas, if the graph has connectivity <= 2  -> 'formula';
  4. else, if LB = UB                                                                            -> 'del';
  5. else, the plain search for a Gram certificate (integer V, D = diag(+-1), A = V^T D V with graph G and rank
     n - UB, so M >= UB)                                                                          -> 'gram';
  6. otherwise                                                                                    -> 'open'.
Output: <input>.res<w>  lines "graph6 Z Zhat UB LB status [M]",  <input>.cert<w>  Gram certificates (JSON lines).
Usage: python3 stage1_formulas_deletion_gram.py <ub file> <w> <W>   (processes lines with index = w mod W)
"""
import sys, time, json
import networkx as nx
from graphs import from_g6
from exact_formulas import Mx, known9
import gram_certificates

inp, w, W = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
out = open(f'{inp}.res{w}', 'w'); certs = open(f'{inp}.cert{w}', 'w')
T = {'formula': 0., 'del': 0., 'gram': 0., 'open': 0.}
for ln, line in enumerate(open(inp)):
    if ln % W != w: continue
    t0 = time.time()
    p = line.split(); g = p[0]; z, zh = int(p[1]), int(p[2]); zd = list(map(int, p[3:]))
    n, E = from_g6(g)
    adj = [set() for _ in range(n)]
    for a, b in E: adj[a].add(b); adj[b].add(a)
    Md = []
    for v in range(n):
        m = zd[v]
        if m >= 3:   # the five exceptional order-9 graphs have Zhat in {4,5,7}
            H = nx.Graph(); H.add_nodes_from(u for u in range(n) if u != v)
            H.add_edges_from(e for e in E if v not in e)
            if nx.is_connected(H):
                idx = {u: i for i, u in enumerate(sorted(H.nodes()))}
                k9 = known9(n - 1, [(idx[a], idx[b]) for a, b in H.edges()])
                if k9 is not None: m = k9
        Md.append(m)
    UB = min(zh, min(Md) + 1); LB = max(Md) - 1
    M = Mx(n, E)
    if M is not None and not (LB <= M <= UB):
        print('inconsistent bounds', g, LB, M, UB, file=sys.stderr)   # should never happen
        st = 'inconsistent'; M = None; T.setdefault(st, 0.)
    elif M is not None:
        st = 'formula'; LB = UB = M
    elif LB >= UB:
        st = 'del'; M = UB
    else:
        r = n - UB
        res = gram_certificates.search(n, adj, r, tries=200, box=2, seed=ln)
        if res is not None:
            V, D = res; assert gram_certificates.check(n, E, V, D)
            st = 'gram'; M = LB = UB
            certs.write(json.dumps([g, V, D]) + '\n')
        else:
            st = 'open'; M = None
    out.write(f'{g} {z} {zh} {UB} {LB} {st}' + (f' {M}' if M is not None else '') + '\n')
    T[st] += time.time() - t0
    if ln % 5000 < W: out.flush(); certs.flush()
out.close(); certs.close()
print(w, {k: round(v, 1) for k, v in T.items()}, file=sys.stderr)
