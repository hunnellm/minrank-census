"""numerically_suggested.py -- numerically-suggested certificates.

A numerical solution W (r x n, D) shows which special structure a certificate needs: which vectors are D-isotropic
(a_ii = 0) and which vectors lie in the span of a few earlier ones.  guided2 copies that structure with exact integer
vectors (isotropic vectors where the numerical ones are, spans intersected where the numerical vectors are
dependent), then checks the result exactly.  The output is an ordinary Gram certificate.
"""
import itertools, random, numpy as np
from gram_certificates import nullspace, dot, check, _isotropic_in, _gcd
def _intersect(B1, B2, r):
    if B1 is None: return B2
    cols = B1 + [[-x for x in b] for b in B2]
    K = nullspace([[c[k] for c in cols] for k in range(r)], len(cols))
    out = []
    for kv in K:
        x = [sum(kv[a] * B1[a][k] for a in range(len(B1))) for k in range(r)]
        if any(x): out.append(x)
    return out
def _nrank(M, tol=1e-7):
    if M.shape[1] == 0: return 0
    try: s = np.linalg.svd(M, compute_uv=False)
    except np.linalg.LinAlgError: return -1        # unknown: treated as 'no dependency found'
    return int((s > tol * max(1, s[0])).sum())
def structure(W, D, n, maxs=3):
    A = W.T @ np.diag(D) @ W
    iso = {i for i in range(n) if abs(A[i, i]) < 1e-7 * max(1, np.abs(A).max())}
    return iso
def guided2(n, E, r, W, D, tries=200, seed=0, maxs=3):
    rng = random.Random(seed); D = [int(x) for x in D]
    adj = [set() for _ in range(n)]
    for a, b in E: adj[a].add(b); adj[b].add(a)
    iso = structure(W, D, n)
    for t in range(tries):
        order = list(range(n)); rng.shuffle(order)
        if t % 2: order.sort(key=lambda i: i not in iso)          # isotropic vertices first
        vecs = {}; done = []; ok = True
        for i in order:
            w = W[:, i]
            non = [j for j in done if j not in adj[i]]
            U = nullspace([[d * a for d, a in zip(D, vecs[j])] for j in non], r) if non else [[int(k == c) for c in range(r)] for k in range(r)]
            for s in range(1, min(len(done), r - 1, maxs) + 1):
                for S in itertools.combinations(done, s):
                    WS = W[:, list(S)]
                    if _nrank(WS) < s: continue
                    if _nrank(np.column_stack([WS, w])) == s:
                        U = _intersect(U, [vecs[j] for j in S], r)
                        if not U: break
                if not U: break
            if not U: ok = False; break
            nb = [j for j in done if j in adj[i]]
            found = False
            for _ in range(30):
                if i in iso:
                    v = _isotropic_in(U, D, rng, tries=800)
                    if v is None: break
                else:
                    v = [0] * r
                    for b in rng.sample(U, rng.randint(1, len(U))):
                        c = rng.choice([-2, -1, 1, 2]); v = [x + c * y for x, y in zip(v, b)]
                    if not any(v): continue
                if all(dot(v, D, vecs[j]) != 0 for j in nb):
                    vecs[i] = v; found = True; break
            if not found: ok = False; break
            done.append(i)
        if ok:
            V = [vecs[i] for i in range(n)]
            if check(n, E, V, D): return V, D
    return None
