"""fixed_point_proof.py -- fixed-point proof that an exact real solution exists near a numerical one.

Unknowns: m entries of V (one per non-edge equation), the other entries fixed at dyadic rationals.  Equations
f_ij(V) = sum_k D_k V_ki V_kj = 0 for the non-edges ij.  With x0 dyadic, Y ~ J(x0)^-1 rational and radius rho:
    kappa = ||I - Y J(x0)||_inf + ||Y||_inf * L * rho,   L = 2r  (Lipschitz bound for J on the box)
If kappa < 1 and ||Y f(x0)||_inf <= (1 - kappa) rho, the map x -> x - Y f(x) sends the box B(x0, rho) into itself
and is a contraction (Newton-Kantorovich / Krawczyk type), so f has a zero in the box.  Every edge entry is then
bounded away from 0 on the box (checked exactly), so the matrix has graph G and rank <= r.
All tests are done in exact rational arithmetic; floating point is used only to choose x0 and Y.
"""
from fractions import Fraction as F
import numpy as np
from scipy.linalg import qr

def dy(x, bits=40):
    return F(int(round(x * 2 ** bits)), 2 ** bits)

def certify(n, E, r, W, D, bits=40):
    try:
        return _certify(n, E, r, W, D, bits)
    except (np.linalg.LinAlgError, ValueError, FloatingPointError, ZeroDivisionError, OverflowError):
        return False, 'numerical failure'

def _certify(n, E, r, W, D, bits=40):
    Es = set(map(frozenset, E))
    non = [(i, j) for i in range(n) for j in range(i + 1, n) if frozenset((i, j)) not in Es]
    ed = [(i, j) for i in range(n) for j in range(i + 1, n) if frozenset((i, j)) in Es]
    m = len(non); D = [int(d) for d in D]
    idx = lambda k, i: k * n + i
    # numerical Jacobian, choose m well-conditioned unknown columns
    Jn = np.zeros((m, r * n))
    for e, (i, j) in enumerate(non):
        for k in range(r):
            Jn[e, idx(k, i)] += D[k] * W[k, j]; Jn[e, idx(k, j)] += D[k] * W[k, i]
    if m == 0: return True, 'no non-edges'
    _, R, P = qr(Jn, pivoting=True)
    if abs(R[m - 1, m - 1]) < 1e-8 * abs(R[0, 0]): return False, 'jacobian rank-deficient'
    cols = sorted(P[:m])
    # Newton-polish the numerical point on the chosen unknowns (others fixed at dyadic values)
    x = np.array([float(dy(v, bits)) for v in W.flatten()])
    def fval(xx):
        V = xx.reshape(r, n); return np.array([sum(D[k] * V[k, i] * V[k, j] for k in range(r)) for i, j in non])
    for _ in range(8):
        V = x.reshape(r, n)
        J = np.zeros((m, m))
        for e, (i, j) in enumerate(non):
            for c, col in enumerate(cols):
                k, v = divmod(col, n)
                if v == i: J[e, c] += D[k] * V[k, j]
                if v == j: J[e, c] += D[k] * V[k, i]
        x[cols] -= np.linalg.solve(J, fval(x))
    # exact rational data
    X0 = [dy(v, bits) for v in x]
    V0 = [[X0[idx(k, i)] for i in range(n)] for k in range(r)]
    f0 = [sum(D[k] * V0[k][i] * V0[k][j] for k in range(r)) for i, j in non]
    J0 = [[F(0)] * m for _ in range(m)]
    for e, (i, j) in enumerate(non):
        for c, col in enumerate(cols):
            k, v = divmod(col, n)
            if v == i: J0[e][c] += D[k] * V0[k][j]
            if v == j: J0[e][c] += D[k] * V0[k][i]
    Jf = np.array([[float(a) for a in row] for row in J0])
    Yf = np.linalg.inv(Jf)
    Y = [[dy(a, bits) for a in row] for row in Yf]
    # ||I - Y J0||_inf, ||Y||_inf, ||Y f0||_inf  (exact)
    YJ = [[sum(Y[a][b] * J0[b][c] for b in range(m) if J0[b][c]) for c in range(m)] for a in range(m)]
    t1 = max(sum(abs((1 if a == c else 0) - YJ[a][c]) for c in range(m)) for a in range(m))
    ny = max(sum(abs(y) for y in row) for row in Y)
    Yf0 = max(abs(sum(Y[a][b] * f0[b] for b in range(m))) for a in range(m))
    # J(x) - J(x0): entry (e,c) is D_k * (dx of the partner entry) -> |.| <= rho; row e has
    # at most 2 nonzero entries per k among unknowns, so ||J(x)-J(x0)||_inf <= L rho, L = 2r
    L = 2 * r
    for rho in [F(1, 2 ** p) for p in range(4, 34, 2)]:
        kappa = t1 + ny * L * rho
        if kappa < 1 and Yf0 <= (1 - kappa) * rho:
            # edge entries: |a_ij(x) - a_ij(x0)| <= sum_k (|V0_ki| + |V0_kj| + rho) * rho
            # (only unknown entries move; bound is valid since moves are <= rho)
            for i, j in ed:
                a0 = sum(D[k] * V0[k][i] * V0[k][j] for k in range(r))
                dev = sum((abs(V0[k][i]) + abs(V0[k][j]) + rho) * rho for k in range(r))
                if abs(a0) <= dev: break
            else:
                return True, dict(rho=rho, kappa=float(kappa), bits=bits)
    return False, 'contraction test failed'
