"""gram_certificates.py -- Gram certificates: integer matrices V (r x n) and D = diag(+-1) such that A = V^T D V has
graph G, i.e. v_i^T D v_j = 0 exactly for the non-edges ij.  Then rank A <= r, so M(G) >= n - r.  All arithmetic is
exact (integers and fractions).
  search   -- the plain search: place vectors one at a time, in random order, each a small random integer combination
              of a basis of the space D-orthogonal to the earlier non-neighbors; retry until every edge entry is nonzero.
  search2  -- the aligned-position search: sometimes take v_i in the span of a few earlier vectors as well.
  search3  -- twin certificates: twins share one vector (D-isotropic for non-adjacent twins, non-isotropic for
              adjacent twins).
  check    -- independent exact check of a certificate (used again, by separate code, in finish_chunk.py).
"""
import random
from fractions import Fraction

def nullspace(rows, r):
    """integer basis of {x in Q^r : row . x = 0 for every row}"""
    M = [[Fraction(x) for x in row] for row in rows]
    piv = []; R = 0
    for c in range(r):
        p = next((i for i in range(R, len(M)) if M[i][c] != 0), None)
        if p is None: continue
        M[R], M[p] = M[p], M[R]
        inv = 1 / M[R][c]; M[R] = [x * inv for x in M[R]]
        for i in range(len(M)):
            if i != R and M[i][c] != 0:
                f = M[i][c]; M[i] = [a - f * b for a, b in zip(M[i], M[R])]
        piv.append(c); R += 1
        if R == len(M): break
    free = [c for c in range(r) if c not in piv]
    basis = []
    for f in free:
        x = [Fraction(0)] * r; x[f] = Fraction(1)
        for i, c in enumerate(piv): x[c] = -M[i][f]
        d = 1
        for v in x: d = d * v.denominator // _gcd(d, v.denominator)
        basis.append([int(v * d) for v in x])
    return basis

def _gcd(a, b):
    while b: a, b = b, a % b
    return a

def dot(u, D, v): return sum(a * d * b for a, d, b in zip(u, D, v))

def search(n, adj, r, tries=200, box=2, seed=1, sigs=None):
    """adj: list of neighbor sets. returns (vecs, D) or None"""
    rng = random.Random(seed)
    if sigs is None: sigs = list(range(r + 1))            # number of -1's in D
    for t in range(tries):
        q = sigs[t % len(sigs)] if t % 2 else 0               # alternate PSD and signed tries
        D = [1] * (r - q) + [-1] * q
        order = list(range(n)); rng.shuffle(order)
        vecs = {}; ok = True
        for i in order:
            non = [j for j in vecs if j not in adj[i]]
            nb = [j for j in vecs if j in adj[i]]
            if non:
                rows = [[d * a for d, a in zip(D, vecs[j])] for j in non]
                B = nullspace(rows, r)
                if not B: ok = False; break
            else:
                B = [[int(k == c) for c in range(r)] for k in range(r)]
            found = False
            for _ in range(40):
                v = [0] * r
                for b in B:
                    c = rng.randint(-box, box)
                    if c: v = [x + c * y for x, y in zip(v, b)]
                if not any(v): continue
                if all(dot(v, D, vecs[j]) != 0 for j in nb):
                    vecs[i] = v; found = True; break
            if not found: ok = False; break
        if ok: return [vecs[i] for i in range(n)], D
    return None

def check(n, E, V, D):
    """independent exact check: off-diagonal pattern of V^T D V is exactly G"""
    Es = set(map(frozenset, E)); r = len(D)
    for i in range(n):
        for j in range(i + 1, n):
            a = sum(V[i][k] * D[k] * V[j][k] for k in range(r))
            if (a != 0) != (frozenset((i, j)) in Es): return False
    return True

def _rank(rows, r):
    if not rows: return 0
    return r - len(nullspace(rows, r)) if rows else 0

def search2(n, adj, r, tries=400, box=2, seed=1, pspan=0.6):
    """greedy with special-position choices: v_i is sometimes taken in
    nullspace(non-neighbors) intersected with span(random subset of placed vectors)"""
    rng = random.Random(seed)
    for t in range(tries):
        q = 0 if t % 3 == 0 else rng.randint(0, r)
        D = [1] * (r - q) + [-1] * q
        order = list(range(n)); rng.shuffle(order)
        if t % 4 == 1: order.sort(key=lambda i: len(adj[i]))          # sparse vertices first
        vecs = {}; ok = True
        for i in order:
            non = [j for j in vecs if j not in adj[i]]
            nb = [j for j in vecs if j in adj[i]]
            rows = [[d * a for d, a in zip(D, vecs[j])] for j in non]
            B = nullspace(rows, r) if rows else [[int(k == c) for c in range(r)] for k in range(r)]
            if not B: ok = False; break
            cands = []
            placed = list(vecs)
            if placed and rng.random() < pspan:
                for _ in range(4):
                    S = rng.sample(placed, rng.randint(1, min(len(placed), r - 1 if r > 1 else 1)))
                    # x = sum a_b B_b = sum c_s v_s  ->  nullspace of [B^T | -S^T]
                    cols = B + [[-x for x in vecs[s]] for s in S]
                    rowsM = [[c[k] for c in cols] for k in range(r)]
                    K = nullspace(rowsM, len(cols))
                    sub = []
                    for kv in K:
                        x = [sum(kv[a] * B[a][k] for a in range(len(B))) for k in range(r)]
                        if any(x): sub.append(x)
                    if sub: cands.append(sub)
            cands.append(B)
            found = False
            for basis in cands:
                for _ in range(25):
                    v = [0] * r
                    m = rng.randint(1, len(basis))
                    for b in rng.sample(basis, m):
                        c = rng.choice([-box, -1, 1, box]) if box > 1 else rng.choice([-1, 1])
                        v = [x + c * y for x, y in zip(v, b)]
                    if not any(v): continue
                    g = 0
                    for x in v: g = _gcd(g, abs(x))
                    v = [x // g for x in v]
                    if all(dot(v, D, vecs[j]) != 0 for j in nb):
                        vecs[i] = v; found = True; break
                if found: break
            if not found: ok = False; break
        if ok: return [vecs[i] for i in range(n)], D
    return None

def twin_classes(n, adj):
    op, cl = {}, {}
    for u in range(n):
        op.setdefault(frozenset(adj[u]), []).append(u)
        cl.setdefault(frozenset(adj[u] | {u}), []).append(u)
    return [c for c in op.values() if len(c) > 1], [c for c in cl.values() if len(c) > 1]

def _isotropic_in(U, D, rng, tries=3000, box=2):
    """random isotropic integer vector in span(U) w.r.t. D (or None)"""
    r = len(D)
    Q = lambda x: dot(x, D, x)
    seed = None
    for _ in range(tries):
        c = [rng.randint(-box, box) for _ in U]
        x = [sum(c[a] * U[a][k] for a in range(len(U))) for k in range(r)]
        if any(x) and Q(x) == 0: seed = x; break
    if seed is None: return None
    # randomize along lines through the seed: z + t y isotropic for t = -2B(z,y)/Q(y)
    for _ in range(20):
        c = [rng.randint(-box, box) for _ in U]
        y = [sum(c[a] * U[a][k] for a in range(len(U))) for k in range(r)]
        qy = Q(y); b = dot(seed, D, y)
        if qy == 0 or b == 0: continue
        # x = qy*z - 2b*y  (scaled to stay integral)
        x = [qy * a - 2 * b * yy for a, yy in zip(seed, y)]
        if any(x):
            g = 0
            for t in x: g = _gcd(g, abs(t))
            return [t // g for t in x]
    return seed

def search3(n, adj, r, tries=300, box=2, seed=1):
    """twin-aware greedy: each open twin class gets one isotropic vector shared by all its
    members; closed twin classes are sometimes copied too."""
    rng = random.Random(seed)
    opn, cls = twin_classes(n, adj)
    if not opn and not cls: return None
    for t in range(tries):
        q = rng.randint(1, max(1, r - 1)) if opn else rng.randint(0, r)
        q = min(q, r)
        D = [1] * (r - q) + [-1] * q
        rep = {}
        for c in opn:
            for u in c[1:]: rep[u] = (c[0], 'o')
        if cls and rng.random() < 0.5:
            for c in cls:
                for u in c[1:]:
                    if u not in rep: rep[u] = (c[0], 'c')
        reps = [c[0] for c in opn]; rng.shuffle(reps)
        rest = [u for u in range(n) if u not in rep and u not in reps]; rng.shuffle(rest)
        order = reps + rest
        isoreq = set(c[0] for c in opn)
        vecs = {}; ok = True
        for i in order:
            non = [j for j in vecs if j not in adj[i]]
            nb = [j for j in vecs if j in adj[i]]
            rows = [[d * a for d, a in zip(D, vecs[j])] for j in non]
            B = nullspace(rows, r) if rows else [[int(k == c) for c in range(r)] for k in range(r)]
            if not B: ok = False; break
            found = False
            for _ in range(30):
                if i in isoreq:
                    v = _isotropic_in(B, D, rng)
                    if v is None: break
                else:
                    v = [0] * r
                    for b in rng.sample(B, rng.randint(1, len(B))):
                        c = rng.choice([-box, -1, 1, box])
                        v = [x + c * y for x, y in zip(v, b)]
                    if not any(v): continue
                if all(dot(v, D, vecs[j]) != 0 for j in nb):
                    vecs[i] = v; found = True; break
            if not found: ok = False; break
        if not ok: continue
        for u, (p, kind) in rep.items():
            vecs[u] = list(vecs[p])
        V = [vecs[i] for i in range(n)]
        # full exact check (copies of closed twins need Q(rep) != 0, checked here)
        Es = set()
        for a in range(n):
            for b in adj[a]: Es.add(frozenset((a, b)))
        if all((dot(V[a], D, V[b]) != 0) == (frozenset((a, b)) in Es) for a in range(n) for b in range(a + 1, n)):
            return V, D
    return None
