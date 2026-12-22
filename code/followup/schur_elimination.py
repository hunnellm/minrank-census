"""schur_elimination.py -- eliminating unknowns with a Schur complement (report, Section 9.5), for any pivot block
(rows R, columns C, not necessarily R = C).
With P = A[R, C] (determinant a single monomial m), rank A = r  iff  m * A[Rb, Cb] = S := A[Rb, C] adj(P) A[R, Cb].
For each position (i, j) of the block A[Rb, Cb]:
  entry 0 -> S_ij = 0;  entry 1 -> S_ij = m;
  unknown x that also occurs in rows R or columns C -> S_ij - m x = 0 (x kept);
  unknown x occurring only in the block -> eliminated at its first position (x = S_ij / m, condition S_ij != 0);
      at its second position (the symmetric one) -> S_ij - S_first = 0.
Nonzero conditions: one variable u_k per eliminated unknown (u_k S_k = 1) and tt * (product of kept unknowns) = 1.
Decides exactly the statement of grobner_bordered_minors.case and grobner_extra_variable.py.  Singular errors are never answers."""
import sys, os, itertools, random, subprocess, tempfile, time
import networkx as nx
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from grobner_bordered_minors import from_g6, n_matchings
SING = os.environ.get('SINGULAR', 'Singular')

def entries(n, E, L, tree, norm):
    Es = set(map(frozenset, E))
    def ent(a, b):
        if a == b: return '0' if not L >> a & 1 else ('1' if a == norm else 'd%d' % a)
        if frozenset((a, b)) not in Es: return '0'
        if frozenset((a, b)) in tree: return '1'
        return 'e%d_%d' % (min(a, b), max(a, b))
    return ent

def pivot_sets(n, E, L, r, limit=4000, seed=0):
    """all (R, C) with single-monomial determinant (up to `limit`), principal ones included"""
    Es = set(map(frozenset, E))
    pat = lambda a, b: (a == b and (L >> a & 1)) or (a != b and frozenset((a, b)) in Es)
    combos = list(itertools.combinations(range(n), r)); out = []
    for R in combos:
        for C in combos:
            if C < R: continue                    # (C, R) is the transpose: same system
            if n_matchings(pat, R, C) == 1: out.append((R, C))
            if len(out) >= limit: return out
    return out

def score(n, E, L, R, C, tree):
    """(eliminated unknowns, -equations) for ranking pivots"""
    ent = entries(n, E, L, tree, None)
    Rb = [v for v in range(n) if v not in R]; Cb = [v for v in range(n) if v not in C]
    outside = {ent(a, b) for a in R for b in range(n)} | {ent(a, b) for a in range(n) for b in C}
    elim = {ent(i, j) for i in Rb for j in Cb} - outside - {'0', '1'}
    eqs = len(Rb) * len(Cb) - len(elim)
    return (len(elim), -eqs)

def tree_for(G, R, C):
    H = nx.Graph(); H.add_nodes_from(G)
    for a, b in G.edges():
        inside = (a not in R and b not in C) or (b not in R and a not in C)
        H.add_edge(a, b, weight=10 if inside else 1)
    return {frozenset(e) for e in nx.minimum_spanning_tree(H).edges()}

def script(n, E, L, r, R, C, tree):
    looped = [u for u in range(n) if L >> u & 1 and (u in R or u in C)]
    norm = looped[0] if looped else None
    ent = entries(n, E, L, tree, norm)
    Rb = [v for v in range(n) if v not in R]; Cb = [v for v in range(n) if v not in C]
    outside = ({ent(a, b) for a in R for b in range(n)} | {ent(a, b) for a in range(n) for b in C}) - {'0', '1'}
    keep = sorted(outside)
    blockvars = sorted({ent(i, j) for i in Rb for j in Cb} - outside - {'0', '1'})
    us = ['u%d' % k for k in range(len(blockvars))]
    lines = ['LIB "matrix.lib";', 'option(redSB);', 'ring rr=0,(%s),dp;' % ','.join(keep + us + ['tt']),
             'matrix P[%d][%d] = %s;' % (r, r, ','.join(ent(a, b) for a in R for b in C)),
             'matrix X[%d][%d] = %s;' % (len(Rb), r, ','.join(ent(a, b) for a in Rb for b in C)),
             'matrix Y[%d][%d] = %s;' % (r, len(Cb), ','.join(ent(a, b) for a in R for b in Cb)),
             'poly m = det(P);', 'matrix Adj[%d][%d];' % (r, r)]
    for i in range(r):
        for j in range(r):
            rows = ','.join(str(x + 1) for x in range(r) if x != j); cols = ','.join(str(x + 1) for x in range(r) if x != i)
            lines.append('Adj[%d,%d] = %sdet(submat(P, intvec(%s), intvec(%s)));' % (i + 1, j + 1, '-' if (i + j) % 2 else '', rows, cols))
    lines += ['if (P * Adj != m * unitmat(%d)) { print("ERROR adjugate"); quit; }' % r, 'matrix S = X * Adj * Y;', 'ideal I;']
    first = {}
    for a, i in enumerate(Rb):
        for b, j in enumerate(Cb):
            e = ent(i, j); s = 'S[%d,%d]' % (a + 1, b + 1)
            if e == '0': lines.append('I = I, %s;' % s)
            elif e == '1': lines.append('I = I, %s - m;' % s)
            elif e in outside: lines.append('I = I, %s - m * %s;' % (s, e))
            elif e in first: lines.append('I = I, %s - %s;' % (s, first[e]))
            else:
                first[e] = s; lines.append('I = I, u%d * %s - 1;' % (blockvars.index(e), s))
    lines.append('I = I, tt * %s - 1;' % ('*'.join(keep) if keep else '1'))
    lines += ['ideal J = slimgb(I);', 'if (size(reduce(1, J)) == 0) { print("UNIT"); } else { print("NONUNIT"); }', 'quit;']
    return '\n'.join(lines) + '\n'

def run(src, timeout):
    with tempfile.NamedTemporaryFile('w', suffix='.sing', delete=False, dir='.') as f: f.write(src); fn = f.name
    t0 = time.time(); p = subprocess.Popen([SING, '-q', fn], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, start_new_session=True)
    try:
        out, err = p.communicate(timeout=timeout)
        if '? ' in out or '? ' in err or 'ERROR' in out: res = 'ERROR'
        else: res = 'NONUNIT' if 'NONUNIT' in out else ('UNIT' if 'UNIT' in out else 'ERROR')
    except subprocess.TimeoutExpired:
        os.killpg(p.pid, 9); p.communicate(); res = 'TIMEOUT'
    os.unlink(fn); return res, time.time() - t0

def attempts(n, E, L, r, k=6):
    G = nx.Graph(E); cand = []
    for R, C in pivot_sets(n, E, L, r):
        tree = tree_for(G, R, C)
        cand.append((score(n, E, L, R, C, tree), R, C, tree))
    cand.sort(key=lambda x: x[0], reverse=True)
    return [(R, C, tree) for _, R, C, tree in cand[:k]]

def main(g6, r, Lbits, per=60, k=6, verbose=True):
    n, E = from_g6(g6); L = int(Lbits, 2)
    for R, C, tree in attempts(n, E, L, r, k):
        res, t = run(script(n, E, L, r, R, C, tree), per)
        if verbose: print('  R=%s C=%s: %s %.1fs' % (R, C, res, t), flush=True)
        if res in ('UNIT', 'NONUNIT'):
            print('%s L=%s FINAL %s via schur_elimination R=%s C=%s' % (g6, Lbits, res, R, C), flush=True); return res, (R, C)
    print('%s L=%s FINAL OPEN' % (g6, Lbits), flush=True); return 'OPEN', None

if __name__ == '__main__':
    a = sys.argv; main(a[1], int(a[2]), a[3], int(a[4]) if len(a) > 4 else 60, int(a[5]) if len(a) > 5 else 6)
