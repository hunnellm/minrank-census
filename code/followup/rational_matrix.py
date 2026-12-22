"""rational_matrix.py -- look for an exact rational matrix of rank r with graph G (report, Section 9.6).

Used when the Groebner computation for a loop configuration L is NOT the unit ideal, so complex matrices of rank r
exist.  The minimal primes of the ideal (computed by grobner_bordered_minors.case, saturation form, with the tree
from vertex 0 scaled to 1) describe the solutions.  For each prime of dimension d, fix d unknowns at small rationals
and solve for the rest with sympy; a solution with every unknown rational and nonzero gives a rational matrix with
graph G and rank r, which is then scaled to an integer matrix and checked independently (pattern from the graph6
string, rank in exact arithmetic).  If no rational point turns up, the question over R stays open (as for
ICzvbp}xo, where the solutions are not real at all: see real_obstruction_example.py).
Usage: python3 rational_matrix.py graph6 r Lbits [Lbits ...]
"""
import sys, os, re, random, json
import sympy as sp, networkx as nx
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grobner_bordered_minors as gbm

def primes_for(g6, r, Lbits, timeout=3600):
    """run the saturation form for one loop configuration; return [(dim, [generators])] (empty if unit)"""
    n, E = gbm.from_g6(g6); G = nx.Graph(E); adj = [0] * n
    for a, b in E: adj[a] |= 1 << b; adj[b] |= 1 << a
    tree = {frozenset(e) for e in nx.bfs_tree(G, 0).to_undirected().edges()}
    gbm.G6NAME = 'rm_' + g6.encode().hex()
    fn = 'nonunit_%s.txt' % gbm.G6NAME
    if os.path.exists(fn): os.remove(fn)
    res, _ = gbm.case(n, E, adj, int(Lbits, 2), r, tree, timeout)
    if res != 'NONUNIT': return res, []
    txt = open(fn).read(); os.remove(fn)
    pr = re.findall(r'PRIME \d+ DIM (\d+)\n(.*?)ENDPRIME', txt, re.S)
    return res, [(int(d), [p.strip() for p in body.replace('\n', '').split(',') if p.strip()]) for d, body in pr]

def matrix(g6, Lbits, vals):
    """the matrix with tree entries 1 and the given values of the unknowns; and whether its pattern is G"""
    n, E = gbm.from_g6(g6); G = nx.Graph(E); Es = set(map(frozenset, E))
    tree = {frozenset(e) for e in nx.bfs_tree(G, 0).to_undirected().edges()}
    L = int(Lbits, 2); A = sp.zeros(n, n)
    for a in range(n):
        if L >> a & 1: A[a, a] = vals['d%d' % a]
    for a, b in E:
        a, b = min(a, b), max(a, b)
        A[a, b] = A[b, a] = 1 if frozenset((a, b)) in tree else vals['e%d_%d' % (a, b)]
    ok = all((A[i, j] != 0) == (frozenset((i, j)) in Es) for i in range(n) for j in range(n) if i != j)
    return A, ok

def search(g6, r, Lbits, primes, tries=400, seed=1):
    rng = random.Random(seed)
    for dim, eqs in primes:
        P = [sp.sympify(e) for e in eqs]
        vs = sorted(set().union(*[p.free_symbols for p in P]), key=str)
        for _ in range(tries):
            free = rng.sample(vs, dim)
            sub = {v: sp.Rational(rng.choice([-3, -2, -1, 1, 2, 3]), rng.choice([1, 1, 2, 3])) for v in free}
            Q = [sp.expand(p.subs(sub)) for p in P]
            if any(q.is_number and q != 0 for q in Q): continue
            Q = [q for q in Q if not q.is_number]
            rest = [v for v in vs if v not in sub]
            try: sols = sp.solve(Q, rest, dict=True)
            except Exception: continue
            for s in sols:
                full = {**sub, **s}
                if len(full) < len(vs) or not all(full[v].is_rational and full[v] != 0 for v in vs): continue
                A, ok = matrix(g6, Lbits, {str(k): v for k, v in full.items()})
                if ok and A.rank() == r: return A
    return None

def certify(g6, A, r):
    """scale to integers and check independently: symmetric, off-diagonal pattern = G, rank r"""
    den = sp.ilcm(*[sp.fraction(x)[1] for x in A]); B = (A * den).applyfunc(sp.Integer)
    n, E = gbm.from_g6(g6); Es = {frozenset(e) for e in E}
    ok = B == B.T and all((B[i, j] != 0) == (frozenset((i, j)) in Es) for i in range(n) for j in range(n) if i != j) and B.rank() == r
    return ok, [[int(x) for x in B.row(i)] for i in range(n)]

def find(g6, r, Ls):
    """try each loop configuration in Ls; return an integer matrix (list of rows) of rank r with graph G, or None"""
    for Lb in Ls:
        res, primes = primes_for(g6, r, Lb)
        if res != 'NONUNIT': continue
        A = search(g6, r, Lb, primes)
        if A is not None:
            ok, B = certify(g6, A, r)
            if ok: return dict(g6=g6, L=Lb, rank=r, A=B)
    return None

if __name__ == '__main__':
    got = find(sys.argv[1], int(sys.argv[2]), sys.argv[3:])
    print(json.dumps(got) if got else 'no rational point found')
