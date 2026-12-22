"""exact_formulas.py -- exact maximum nullity M(G) from smaller graphs, when the graph decomposes.

Mx(n, E) returns M(G), or None if it cannot be computed this way:
  * disconnected graphs: sum over the components;
  * graphs of order <= KNOWN_MAX: taken as known.  M = Zhat for every connected graph of order <= 8, and for every
    connected graph of order 9 except the five graphs in KNOWN9 (both facts are computational: the order-8
    classification, and the order-9 census run by this package with ORDER=9).  Set the environment variable
    M_KNOWN_MAX=8 when running the order-9 census, so that only the order-8 facts are used;
  * a cut vertex v (G = G1 u G2, G1 n G2 = {v}):  M(G) = max(M(G1) + M(G2), M(G1-v) + M(G2-v)) - 1;
  * a 2-separation {r1, r2} (van der Holst's formula): M(G) = max of six terms - 2, see twosep().
The pieces are again evaluated by Mx, recursively (with memoization).
"""
from graphs import *
import networkx as nx, itertools
import os
KNOWN_MAX = int(os.environ.get("M_KNOWN_MAX", "9"))   # largest order whose values of M are taken as known
# the five connected graphs of order 9 with M < Zhat, with their M (from the order-9 census)
KNOWN9 = {'HCQebjK': 3, 'HCQeeZe': 3, 'HCQeeXu': 3, 'HFzf~z{': 6, 'HEhbtjk': 4}
def _inv(G):
    # cheap invariants (number of edges, degree sequence), to skip most isomorphism tests
    return (G.number_of_edges(), tuple(sorted(d for _, d in G.degree())))
_K9 = []
for _s, _m in KNOWN9.items():
    _n, _E = from_g6(_s); _H = nx.Graph(); _H.add_nodes_from(range(_n)); _H.add_edges_from(_E)
    _K9.append((_H, _m, _inv(_H)))
_K9E = {H.number_of_edges() for H, _, _ in _K9}
def known9(n, E):
    """M if the graph is one of the five order-9 exceptions, else None"""
    if n != 9 or len(E) not in _K9E: return None
    G = nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(E); k = _inv(G)
    for H, m, kh in _K9:
        if kh == k and nx.is_isomorphic(H, G): return m
    return None
def M9(n, E):
    """exact M of a connected graph of order <= 9 (census: M = Zhat except KNOWN9)"""
    m = known9(n, E)
    return m if m is not None else zhat(n, E)
EXTRA = {}
def _G(n, E):
    G = nx.Graph(); G.add_nodes_from(range(n)); G.add_edges_from(E); return G
def relabel(G):
    V = sorted(G.nodes()); idx = {v: i for i, v in enumerate(V)}
    return len(V), [(idx[a], idx[b]) for a, b in G.edges()]
_memo = {}
def Mx(n, E):
    G = _G(n, E)
    key = g6(n, E)
    if key in _memo: return _memo[key]
    r = _Mx(G); _memo[key] = r; return r
def MG(G): return Mx(*relabel(G))
def _Mx(G):
    n = G.number_of_nodes()
    if n == 0: return 0
    cs = list(nx.connected_components(G))
    if len(cs) > 1:
        t = 0
        for c in cs:
            m = MG(G.subgraph(c).copy())
            if m is None: return None
            t += m
        return t
    nn, E = relabel(G)
    if g6(nn, E) in EXTRA: return EXTRA[g6(nn, E)]
    if n <= KNOWN_MAX: return M9(nn, E)
    cut = list(nx.articulation_points(G))
    if cut:
        v = cut[0]; H = G.copy(); H.remove_node(v)
        c1 = next(iter(nx.connected_components(H)))
        V1 = set(c1) | {v}; V2 = set(G.nodes()) - set(c1)
        a = [MG(G.subgraph(V1).copy()), MG(G.subgraph(V2).copy()), MG(G.subgraph(V1 - {v}).copy()), MG(G.subgraph(V2 - {v}).copy())]
        if None in a: return None
        return max(a[0] + a[1], a[2] + a[3]) - 1
    for r1, r2 in itertools.combinations(sorted(G.nodes()), 2):
        H = G.copy(); H.remove_nodes_from([r1, r2])
        if nx.is_connected(H): continue
        c1 = next(iter(nx.connected_components(H)))
        val = twosep(G, r1, r2, set(c1))
        if val is not None: return val
    return None
def _multiM(n, edges):
    """M of a multigraph: a pair joined by two or more parallel edges may have any entry (zero or not), so take
    the maximum over keeping or deleting each such pair; loops are ignored (they do not restrict the diagonal)."""
    cnt = {}
    for a, b in edges:
        if a == b: continue
        e = (min(a, b), max(a, b)); cnt[e] = cnt.get(e, 0) + 1
    simple = [e for e, c in cnt.items() if c == 1]; multi = [e for e, c in cnt.items() if c > 1]
    best = None
    for mask in range(1 << len(multi)):
        Es = simple + [multi[i] for i in range(len(multi)) if mask >> i & 1]
        m = Mx(n, Es)
        if m is None: return None
        best = m if best is None else max(best, m)
    return best
def twosep(G, r1, r2, C1):
    """2-separation formula (van der Holst).  R = {r1, r2} separates the component C1 from the rest.
    G1 = G[C1 + R] (with the edge r1r2 if present), G2 = G - C1 (without it).  Six pairs of pieces:
    (G1, G2), (G1 + r1r2, G2 + r1r2), (G1, G2 with r1 = r2 identified), (G1 - r1, G2 - r1), (G1 - r2, G2 - r2),
    (G1 - R, G2 - R); identified/added edges can create parallel edges, handled by _multiM.
    M(G) = max over the six of M(first) + M(second), minus 2."""
    V1 = C1 | {r1, r2}; V2 = set(G.nodes()) - C1
    E1 = [e for e in G.edges() if set(e) <= V1 and set(e) != {r1, r2}]
    if G.has_edge(r1, r2): E1.append((r1, r2))
    E2 = [e for e in G.edges() if set(e) <= V2 and set(e) != {r1, r2}]
    def piece(V, Es, drop=(), ident=False, addedge=False):
        V = [v for v in sorted(V) if v not in drop]
        if ident:
            mp = {}; k = 0
            for v in V:
                if v == r2: continue
                mp[v] = k; k += 1
            mp[r2] = mp[r1]
            es = [(mp[a], mp[b]) for a, b in Es]
            return _multiM(k, es)
        idx = {v: i for i, v in enumerate(V)}
        es = [(idx[a], idx[b]) for a, b in Es if a in idx and b in idx]
        if addedge: es.append((idx[r1], idx[r2]))
        return _multiM(len(V), es)
    terms = []
    for f in [lambda V, Es: piece(V, Es),
              lambda V, Es: piece(V, Es, addedge=True),
              lambda V, Es: piece(V, Es, ident=True),
              lambda V, Es: piece(V, Es, drop=(r1,)),
              lambda V, Es: piece(V, Es, drop=(r2,)),
              lambda V, Es: piece(V, Es, drop=(r1, r2))]:
        a = f(V1, E1); b = f(V2, E2)
        if a is None or b is None: return None
        terms.append(a + b)
    return max(terms) - 2
