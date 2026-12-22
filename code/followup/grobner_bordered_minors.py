"""grobner_bordered_minors.py -- the basic Groebner computation (report, Section 9.3), and shared helpers.

Question, for a graph G, a loop configuration L and a rank r: is there a complex symmetric matrix A with graph G,
nonzero diagonal exactly at L, and rank r?
  * loop sets L (L = support of the diagonal) with Z(G, L) <= n - r - 1 need nothing: nul(A) <= Z(G, L) by forcing;
  * for every other L: scale the entries on a BFS spanning tree to 1 (D A D, D diagonal invertible, preserves rank and
    pattern); unknowns are the other edge entries and the diagonal entries at L, all required nonzero (saturation by
    their product).  Pick an r x r submatrix A[R, C] whose determinant is a single monomial in the unknowns, hence
    nonzero.  Then rank A = r iff every (r+1) x (r+1) minor A[R+a, C+b] vanishes (bordering).  If the ideal of these
    minors, saturated by the product of the unknowns, is the unit ideal, no complex matrix with graph G and loop set L
    has rank r.  Rank < r is excluded separately (nullity > Zhat).
case() writes the minimal primes of a non-unit ideal to nonunit_<name>.txt (used by rational_matrix.py).
The faster forms are in grobner_extra_variable.py and schur_elimination.py; settle_open_graphs.py runs them.
Helpers used by the other files: from_g6, zloop (Z(G, L), zero forcing with loop configuration L), n_matchings.
Usage: python3 grobner_bordered_minors.py graph6 r [timeout_per_case]
"""
import sys, itertools, subprocess, tempfile, os, time
import json
import networkx as nx

SING = os.environ.get('SINGULAR', 'Singular')
G6NAME = 'graph'

def from_g6(s):
    n = ord(s[0]) - 63; bits = []
    for c in s[1:]:
        x = ord(c) - 63; bits += [(x >> k) & 1 for k in range(5, -1, -1)]
    E = []; k = 0
    for j in range(1, n):
        for i in range(j):
            if bits[k]: E.append((i, j))
            k += 1
    return n, E

def zloop(n, adj, L):
    full = (1 << n) - 1
    def clos(S):
        ch = True
        while ch and S != full:
            ch = False
            for u in range(n):
                w = (adj[u] | ((L >> u & 1) << u)) & ~S
                if w and not w & (w - 1): S |= w; ch = True
        return S
    for k in range(n + 1):
        for B in itertools.combinations(range(n), k):
            if clos(sum(1 << b for b in B)) == full: return k

def n_matchings(pat, R, C, cap=2):
    """number of perfect matchings of the bipartite pattern R x C (capped)"""
    R = list(R); C = list(C); m = len(R)
    memo = {}
    def f(i, used):
        if i == m: return 1
        key = (i, used)
        if key in memo: return memo[key]
        t = 0
        for j, c in enumerate(C):
            if not used >> j & 1 and pat(R[i], c):
                t += f(i + 1, used | 1 << j)
                if t >= cap: break
        memo[key] = min(t, cap); return memo[key]
    return f(0, 0)

def case(n, E, adj, L, r, tree, timeout):
    Es = set(map(frozenset, E))
    pat = lambda a, b: (a == b and (L >> a & 1)) or (a != b and frozenset((a, b)) in Es)
    # an r x r submatrix with a single-monomial determinant (prefer principal, then any)
    pick = None
    for R in itertools.combinations(range(n), r):
        if n_matchings(pat, R, R) == 1: pick = (R, R); break
    if pick is None:
        for R in itertools.combinations(range(n), r):
            for C in itertools.combinations(range(n), r):
                if n_matchings(pat, R, C) == 1: pick = (R, C); break
            if pick: break
    if pick is None: return 'NOPICK', 0
    R, C = pick
    def ent(a, b):
        if a == b: return 'd%d' % a if L >> a & 1 else '0'
        if frozenset((a, b)) not in Es: return '0'
        if frozenset((a, b)) in tree: return '1'
        return 'e%d_%d' % (min(a, b), max(a, b))
    vs = ['d%d' % u for u in range(n) if L >> u & 1] + ['e%d_%d' % tuple(sorted(e)) for e in map(tuple, E) if frozenset(e) not in tree]
    lines = ['LIB "elim.lib";', 'option(redSB);', 'ring rr=0,(%s),dp;' % ','.join(vs),
             'matrix A[%d][%d] = %s;' % (n, n, ','.join(ent(a, b) for a in range(n) for b in range(n))),
             'ideal I;']
    seen = set()
    for a in range(n):
        if a in R: continue
        for b in range(n):
            if b in C: continue
            rows = sorted(R + (a,)); cols = sorted(C + (b,))
            key = frozenset([(tuple(rows), tuple(cols)), (tuple(cols), tuple(rows))])
            if key in seen: continue
            seen.add(key)
            lines.append('I = I, det(submat(A, intvec(%s), intvec(%s)));' % (','.join(str(x + 1) for x in rows), ','.join(str(x + 1) for x in cols)))
    lines += ['poly v = %s;' % '*'.join(vs), 'ideal J = std(sat(I, v));',
              'if (size(reduce(1, J)) == 0) { print("UNIT"); quit; }',
              'print("NONUNIT"); print("DIM " + string(dim(J)));',
              'LIB "primdec.lib"; list P = minAssGTZ(J); int i;',
              'for (i = 1; i <= size(P); i++) { print("PRIME " + string(i) + " DIM " + string(dim(std(P[i])))); print(P[i]); print("ENDPRIME"); }',
              'quit;']
    with tempfile.NamedTemporaryFile('w', suffix='.sing', delete=False, dir='.') as f:
        f.write('\n'.join(lines) + '\n'); fn = f.name
    t0 = time.time()
    p = subprocess.Popen([SING, '-q', fn], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, start_new_session=True)
    err = ''
    try:
        out, err = p.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        os.killpg(p.pid, 9); p.communicate(); out = 'TIMEOUT'
    os.unlink(fn)
    if '? ' in out or '? ' in err: res = 'ERROR'          # a Singular error is never counted as an answer
    else: res = 'UNIT' if 'UNIT' in out and 'NONUNIT' not in out else ('NONUNIT' if 'NONUNIT' in out else ('TIMEOUT' if out == 'TIMEOUT' else 'ERROR'))
    if res == 'NONUNIT':
        with open('nonunit_%s.txt' % G6NAME, 'a') as f:
            f.write('L=%s pivot R=%s C=%s\n%s\n' % (bin(L)[2:].zfill(n), R, C, out))
    return res, time.time() - t0

def main(g6, r, timeout=300, limit=None):
    global G6NAME
    G6NAME = ''.join(c if c.isalnum() else '_' for c in g6)
    n, E = from_g6(g6); G = nx.Graph(E)
    adj = [0] * n
    for a, b in E: adj[a] |= 1 << b; adj[b] |= 1 << a
    tree = {frozenset(e) for e in nx.bfs_tree(G, 0).to_undirected().edges()}
    need = [L for L in range(1 << n) if zloop(n, adj, L) >= n - r]
    print(g6, 'rank to refute', r, '| loop sets with Z(G,L) >=', n - r, ':', len(need), flush=True)
    tally = {}
    for i, L in enumerate(need[:limit] if limit else need):
        res, t = case(n, E, adj, L, r, tree, timeout)
        tally[res] = tally.get(res, 0) + 1
        print("  case %d/%d L=%s %s %.1fs" % (i + 1, len(need), bin(L)[2:].zfill(n), res, t), flush=True)
    print(g6, 'RESULT', tally, flush=True)
    with open('result_%s.json' % G6NAME, 'w') as f: json.dump(dict(g6=g6, r=r, cases=len(need), tally=tally), f)
    return tally

if __name__ == '__main__':
    g6 = sys.argv[1]; r = int(sys.argv[2])
    to = int(sys.argv[3]) if len(sys.argv) > 3 else 300
    lim = int(sys.argv[4]) if len(sys.argv) > 4 else None
    main(g6, r, to, lim)
