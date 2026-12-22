"""unique_cover_rule.py -- enhanced zero forcing with the unique cover rule added, over all 2^n loop configurations.

Rules, for a loop configuration L (u in L <=> a_uu != 0):
  loop rule : any vertex u with exactly one white vertex w in N(u) (+ u itself if u in L) forces w;
  cover rule: if a component C of the white subgraph has exactly one spanning cover by loops (at L),
              edges and cycles of length >= 3, then det A[C] is a single nonzero monomial, and since
              A[C] x_C = 0 for a null vector x vanishing on the blue set, x_C = 0: all of C turns blue.
Both are sound for every real symmetric A with graph G and zero/nonzero diagonal given by L, so
  M(G) <= Zhat_c(G) = max_L (least size of a forcing set).
zhat_rule(n, E, k) is True iff every loop configuration has a forcing set of size k under both rules, i.e.
M(G) <= k.  The unique cover rule generalizes Lin's rule for odd cycles.
"""
import itertools, sys
from functools import lru_cache

def make(n, E):
    adj = [0] * n
    for a, b in E: adj[a] |= 1 << b; adj[b] |= 1 << a
    return adj

def covers(adj, L, W, memo):
    """number of spanning covers of W by loops (at L), edges, cycles (>=3), capped at 2"""
    if W == 0: return 1
    if W in memo: return memo[W]
    u = (W & -W).bit_length() - 1
    r = 0
    if L >> u & 1: r += covers(adj, L, W & ~(1 << u), memo)
    nb = adj[u] & W
    x = nb
    while x and r < 2:
        v = (x & -x).bit_length() - 1; x &= x - 1
        r += covers(adj, L, W & ~(1 << u) & ~(1 << v), memo)
    if r < 2:
        # cycles through u (u is the least vertex of W); count each undirected cycle once
        stack = [(v, (1 << u) | (1 << v), v) for v in range(u + 1, 32) if nb >> v & 1]
        while stack and r < 2:
            last, path, second = stack.pop()
            ext = adj[last] & W
            if (ext >> u & 1) and bin(path).count('1') >= 3 and last > second:
                r += covers(adj, L, W & ~path, memo)
            y = ext & ~path
            while y:
                v = (y & -y).bit_length() - 1; y &= y - 1
                stack.append((v, path | (1 << v), second))
    r = min(r, 2); memo[W] = r; return r

def closure(adj, n, S, L, memo, cover=True):
    full = (1 << n) - 1
    while S != full:
        ch = False
        for u in range(n):
            w = (adj[u] | ((L >> u & 1) << u)) & ~S
            if w and not w & (w - 1): S |= w; ch = True
        if ch: continue
        if not cover: break
        Wt = full & ~S
        while Wt:
            C = Wt & -Wt
            while True:
                o = C; y = C
                while y:
                    v = (y & -y).bit_length() - 1; y &= y - 1
                    C |= adj[v] & Wt
                if C == o: break
            Wt &= ~C
            if covers(adj, L, C, memo) == 1: S |= C; ch = True
        if not ch: break
    return S

def zhat_rule(n, E, k, cover=True):
    """True iff every loop configuration has a forcing set of size k (so the parameter is <= k)"""
    adj = make(n, E); full = (1 << n) - 1
    seeds = [sum(1 << b for b in B) for B in itertools.combinations(range(n), k)]
    last = seeds[0]
    for L in range(1 << n):
        memo = {}
        if closure(adj, n, last, L, memo, cover) == full: continue
        for S in seeds:
            if closure(adj, n, S, L, memo, cover) == full: last = S; break
        else:
            return False, L
    return True, None

def param(n, E, cover=True):
    k = 0
    while not zhat_rule(n, E, k, cover)[0]: k += 1
    return k
