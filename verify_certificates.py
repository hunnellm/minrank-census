"""Check the lower bounds of the census from its certificates. It shares no code with the programs in code/.

    python3 verify_certificates.py PARTS

PARTS has one folder for each chunk, with final.txt or final.txt.gz (graph6 Z Zhat M method) and four files of
certificates. For a graph g of order n with maximum nullity M there are two kinds of certificate.

Integer certificates [g, V, D] or [g, "int", V, D]. V[i] is an integer vector for the vertex i, and D has entries 1 and -1.
The matrix with entries sum_k D[k] V[i][k] V[j][k] must have graph g, and D must have length n - M, so its nullity is at
least M. Only the standard library is used, with exact integers.

Fixed-point certificates [g, "kant", W, D]. W is a numerical solution. The program chooses unknowns, rounds to multiples of
2^-44, and proves with exact integers that a map x -> x - Y f(x) sends a small box to itself and is a contraction. So there
is a real solution in the box, and it has the edges of g. This part needs numpy, only to choose the unknowns and Y.

Every graph whose method needs a certificate must have one. The methods formula, del, cover, grobner and rational have none.
"""
import sys, os, json, gzip
from collections import Counter
from multiprocessing import Pool

FILES = ['g.ub.cert0', 'open.txt.Bcert0', 'leftB.txt.Dcert0', 'leftD.txt.Ccert0']
INTEGER = {'gram', 'gram2', 'twin', 'twinC', 'structD'}
FIXED = {'kant', 'kantC', 'kantD'}
B = 44


def lines(path):
    if os.path.exists(path): return open(path)
    if os.path.exists(path + '.gz'): return gzip.open(path + '.gz', 'rt')
    raise SystemExit('missing: ' + path)


def pairs(g):
    """n and the list of (i, j, is an edge) with i < j, in the order of graph6."""
    n = ord(g[0]) - 63
    bits = [(ord(c) - 63) >> k & 1 for c in g[1:] for k in (5, 4, 3, 2, 1, 0)]
    return n, [(i, j, bits[j * (j - 1) // 2 + i]) for j in range(1, n) for i in range(j)]


def integer(g, V, D, M):
    n, P = pairs(g); r = len(D)
    if len(V) != n or r != n - M or any(len(v) != r for v in V) or any(d not in (1, -1) for d in D): return False
    if not all(type(x) is int for v in V for x in v): return False
    U = [[d * x for d, x in zip(D, v)] for v in V]
    return all((sum(a * b for a, b in zip(U[i], V[j])) != 0) == bool(e) for i, j, e in P)


def fixed(g, W, D, M):
    import numpy as np
    n, P = pairs(g); W = np.array(W, float); r = len(D)
    if r != n - M or W.shape != (r, n) or any(d not in (1, -1) for d in D): return False
    non = [(i, j) for i, j, e in P if not e]; edges = [(i, j) for i, j, e in P if e]; m = len(non)
    def f(V): return np.array([sum(D[k] * V[k, i] * V[k, j] for k in range(r)) for i, j in non])
    def jac(V):
        J = np.zeros((m, r * n))
        for e, (i, j) in enumerate(non):
            for k in range(r): J[e, k * n + i] += D[k] * V[k, j]; J[e, k * n + j] += D[k] * V[k, i]
        return J
    # the unknowns: m columns of the Jacobian chosen greedily; the other entries of W are fixed
    Q = jac(W); cols = []
    for _ in range(m):
        c = int(np.argmax((Q ** 2).sum(0))); cols.append(c)
        q = Q[:, c] / np.linalg.norm(Q[:, c]); Q -= np.outer(q, q @ Q); Q[:, c] = 0
    x = W.flatten()
    for _ in range(6): x[cols] -= np.linalg.solve(jac(x.reshape(r, n))[:, cols], f(x.reshape(r, n)))
    # from here on everything is an integer: x = X / S, Y = Y / S
    S = 1 << B; X = [int(round(v * S)) for v in x]
    Y = [[int(round(a * S)) for a in row] for row in np.linalg.inv(jac(x.reshape(r, n))[:, cols])]
    def v(k, i): return X[k * n + i]
    def entry(i, j): return sum(D[k] * v(k, i) * v(k, j) for k in range(r))
    f0 = [entry(i, j) for i, j in non]; at = {c: a for a, c in enumerate(cols)}
    J0 = [[0] * m for _ in range(m)]
    for e, (i, j) in enumerate(non):
        for k in range(r):
            if k * n + i in at: J0[e][at[k * n + i]] += D[k] * v(k, j)
            if k * n + j in at: J0[e][at[k * n + j]] += D[k] * v(k, i)
    t = max(sum(abs(S * S * (a == c) - sum(Y[a][b] * J0[b][c] for b in range(m) if J0[b][c])) for c in range(m)) for a in range(m))
    y = max(sum(map(abs, row)) for row in Y); yf = max(abs(sum(Y[a][b] * f0[b] for b in range(m))) for a in range(m))
    # In the box of radius rho = 2^-p the Jacobian moves by at most 2 r rho in the infinity norm.
    # kappa = |I - Y J| + |Y| 2 r rho = num / den; needed: kappa < 1 and |Y f| <= (1 - kappa) rho.
    for p in range(4, 40):
        num = t * (1 << p) + y * S * 2 * r; den = S * S * (1 << p)
        if num < den and yf * den * (1 << p) <= (den - num) * S ** 3:
            rho = S >> p
            if all(abs(entry(i, j)) > sum((abs(v(k, i)) + abs(v(k, j)) + rho) * rho for k in range(r)) for i, j in edges): return True
    return False


def chunk(folder):
    rows = {}
    for l in lines(os.path.join(folder, 'final.txt')):
        g, z, zh, M, method = l.split(); rows[g] = (None if M == '?' else int(M), method)
    count = Counter(graphs=len(rows)); passed = {'integer': set(), 'fixed': set()}; bad = []
    for name in FILES:
        for l in lines(os.path.join(folder, name)):
            rec = json.loads(l); g, V, D = rec[0], rec[-2], rec[-1]
            kind = 'fixed' if len(rec) == 4 and rec[1] == 'kant' else 'integer'
            M = rows.get(g, (None, ''))[0]
            try: ok = M is not None and (fixed if kind == 'fixed' else integer)(g, V, D, M)
            except (ArithmeticError, ValueError): ok = False
            count[kind] += 1
            if ok: passed[kind].add(g)
            else: bad.append(g)
    missing = [g for g, (M, s) in rows.items() if s in INTEGER and g not in passed['integer'] or s in FIXED and g not in passed['fixed']]
    return count, bad, missing


if __name__ == '__main__':
    parts = sys.argv[1]; folders = sorted(os.path.join(parts, k) for k in os.listdir(parts) if k.isdigit())
    count = Counter(); bad = []; missing = []
    with Pool() as pool:
        for c, b, m in pool.imap_unordered(chunk, folders): count += c; bad += b; missing += m
    print('%d chunks, %d graphs' % (len(folders), count['graphs']))
    print('%d integer certificates and %d fixed-point certificates' % (count['integer'], count['fixed']))
    print('%d certificates failed, %d graphs without a certificate they need' % (len(bad), len(missing)), (bad + missing)[:10])
    sys.exit(1 if bad or missing else 0)
