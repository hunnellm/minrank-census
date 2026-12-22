"""numerical_search.py -- numerical search for a real symmetric A with graph G and rank <= r.

Writes A = V^T D V (V real r x n, D = diag(+-1), every signature tried) and minimizes the entries at the non-edges
(least squares, vectors normalized), from random starting points.  A solution counts if all non-edge entries are
below 1e-11 and all edge entries above 1e-4.  The result is only a guide: it is turned into a proof by
fixed_point_proof.py or numerically_suggested.py, or used as evidence that M(G) is probably smaller.
"""
import numpy as np
from scipy.optimize import least_squares
def numsearch(n, E, r, tries=30, seed=0, sig=None):
    rng = np.random.default_rng(seed)
    Es = set(map(frozenset, E))
    non = [(i, j) for i in range(n) for j in range(i + 1, n) if frozenset((i, j)) not in Es]
    ed = [(i, j) for i in range(n) for j in range(i + 1, n) if frozenset((i, j)) in Es]
    if not non: return True, 0
    I = np.array([a for a, b in non]); J = np.array([b for a, b in non])
    sigs = range(r + 1) if sig is None else [sig]
    best = None
    for t in range(tries):
        for q in sigs:
            D = np.array([1.] * (r - q) + [-1.] * q)
            def f(x):
                V = x.reshape(r, n)
                nv = np.linalg.norm(V, axis=0) + 1e-300
                W = V / nv
                return np.einsum('ki,k,ki->i', W[:, I], D, W[:, J])
            x0 = rng.standard_normal(r * n)
            try:
                s = least_squares(f, x0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=3000)
            except (np.linalg.LinAlgError, ValueError, FloatingPointError, ZeroDivisionError):
                continue                      # e.g. 'SVD did not converge': count as a failed try
            if not np.all(np.isfinite(s.x)) or not np.all(np.isfinite(s.fun)): continue
            res = np.max(np.abs(s.fun))
            V = s.x.reshape(r, n); W = V / np.linalg.norm(V, axis=0)
            emin = min(abs(W[:, a] @ (D * W[:, b])) for a, b in ed)
            if res < 1e-11 and emin > 1e-4: return True, (W, D, emin)
            if best is None or res < best: best = res
    return False, best
