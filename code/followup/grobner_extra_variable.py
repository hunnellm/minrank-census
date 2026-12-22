"""grobner_extra_variable.py -- the faster form of the Groebner computation (report, Section 9.4).

Same question as grobner_bordered_minors.case: is there a complex symmetric matrix with graph G, nonzero diagonal exactly at L, and
rank r?  The question is posed in several equivalent
ways, and each is tried with its own time limit until one finishes:

  * spanning tree: BFS trees from different roots (its entries are scaled to 1 by A -> D A D);
  * one more normalization: after the tree is fixed, D A D with the remaining one-parameter family multiplies a
    diagonal entry by t^2, so over C one looped diagonal entry can also be set to 1 (one variable fewer);
  * pivot: different r x r submatrices whose determinant is a single monomial;
  * algorithm: add a variable tt and the equation tt * (product of unknowns) = 1 (instead of saturating, as grobner_bordered_minors.py
    does, which was the slow step), then slimgb or std.  ("sat", the saturation form, is kept in script() for comparison.)
The answer does not depend on these choices: each variant decides the same statement exactly (over Q, no modular
shortcuts).  Usage:  python3 grobner_extra_variable.py graph6 r Lbits [seconds_per_variant] [max_variants]
Prints one line per variant and a final line "<graph6> L=<bits> FINAL <UNIT|NONUNIT|OPEN> via <variant>".
"""
import sys, os, itertools, subprocess, tempfile, time, random
import networkx as nx
from grobner_bordered_minors import from_g6, n_matchings

SING = os.environ.get('SINGULAR', 'Singular')

def pivots(n, pat, r, limit=6, seed=0):
    """up to `limit` r x r submatrices with a single-monomial determinant: principal ones first, then others"""
    out = []
    for R in itertools.combinations(range(n), r):
        if n_matchings(pat, R, R) == 1: out.append((R, R))
        if len(out) >= limit: return out
    rng = random.Random(seed); rows = list(itertools.combinations(range(n), r)); rng.shuffle(rows)
    for R in rows:
        cols = list(itertools.combinations(range(n), r)); rng.shuffle(cols)
        for C in cols:
            if R != C and n_matchings(pat, R, C) == 1: out.append((R, C)); break
        if len(out) >= limit: break
    return out

def script(n, E, L, r, tree, R, C, alg, norm):
    Es = set(map(frozenset, E))
    def ent(a, b):
        if a == b:
            if not L >> a & 1: return '0'
            return '1' if a == norm else 'd%d' % a
        if frozenset((a, b)) not in Es: return '0'
        if frozenset((a, b)) in tree: return '1'
        return 'e%d_%d' % (min(a, b), max(a, b))
    vs = ['d%d' % u for u in range(n) if L >> u & 1 and u != norm] + \
         ['e%d_%d' % tuple(sorted(e)) for e in map(tuple, E) if frozenset(e) not in tree]
    ring_vars = vs + (['tt'] if alg.startswith('rab') else [])
    lines = ['LIB "elim.lib";', 'option(redSB);', 'ring rr=0,(%s),dp;' % ','.join(ring_vars),
             'matrix A[%d][%d] = %s;' % (n, n, ','.join(ent(a, b) for a in range(n) for b in range(n))), 'ideal I;']
    seen = set()
    for a in range(n):
        if a in R: continue
        for b in range(n):
            if b in C: continue
            rows = tuple(sorted(R + (a,))); cols = tuple(sorted(C + (b,)))
            key = frozenset([(rows, cols), (cols, rows)])
            if key in seen: continue
            seen.add(key)
            lines.append('I = I, det(submat(A, intvec(%s), intvec(%s)));' % (','.join(str(x + 1) for x in rows), ','.join(str(x + 1) for x in cols)))
    v = '*'.join(vs) if vs else '1'
    if alg == 'sat':
        lines += ['poly v = %s;' % v, 'ideal J = std(sat(I, v));']
    else:
        gb = 'slimgb' if alg == 'rab-slimgb' else 'std'
        lines += ['ideal J = %s(I + ideal(tt * %s - 1));' % (gb, v)]
    lines += ['if (size(reduce(1, J)) == 0) { print("UNIT"); } else { print("NONUNIT"); }', 'quit;']
    return '\n'.join(lines) + '\n'

def run(src, timeout):
    with tempfile.NamedTemporaryFile('w', suffix='.sing', delete=False, dir='.') as f:
        f.write(src); fn = f.name
    t0 = time.time()
    p = subprocess.Popen([SING, '-q', fn], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, start_new_session=True)
    try:
        out, err = p.communicate(timeout=timeout)
        if '? ' in out or '? ' in err: res = 'ERROR'            # a Singular error must never count as an answer
        else: res = 'NONUNIT' if 'NONUNIT' in out else ('UNIT' if 'UNIT' in out else 'ERROR')
    except subprocess.TimeoutExpired:
        os.killpg(p.pid, 9); p.communicate(); res = 'TIMEOUT'
    os.unlink(fn)
    return res, time.time() - t0

def variants(n, E, L, r):
    G = nx.Graph(E); Es = set(map(frozenset, E))
    pat = lambda a, b: (a == b and (L >> a & 1)) or (a != b and frozenset((a, b)) in Es)
    looped = [u for u in range(n) if L >> u & 1]
    piv = pivots(n, pat, r)
    roots = sorted(range(n), key=lambda u: -G.degree(u))       # high-degree roots first: shallow trees
    out = []
    for k in range(max(len(piv), n)):
        root = roots[k % n]
        tree = {frozenset(e) for e in nx.bfs_tree(G, root).to_undirected().edges()}
        R, C = piv[k % len(piv)]
        norm = looped[0] if looped else None
        out.append(dict(root=root, tree=tree, R=R, C=C, alg='rab-slimgb', norm=norm))
        out.append(dict(root=root, tree=tree, R=R, C=C, alg='rab-std', norm=norm))
    return out

def main(g6, r, Lbits, per=900, maxv=12):
    n, E = from_g6(g6); L = int(Lbits, 2)
    final, via = 'OPEN', '-'
    for i, v in enumerate(variants(n, E, L, r)[:maxv]):
        src = script(n, E, L, r, v['tree'], v['R'], v['C'], v['alg'], v['norm'])
        res, t = run(src, per)
        tag = 'root=%d R=%s C=%s alg=%s norm=d%s' % (v['root'], v['R'], v['C'], v['alg'], v['norm'])
        print('  variant %d %s %s %.1fs' % (i + 1, tag, res, t), flush=True)
        if res in ('UNIT', 'NONUNIT'):
            final, via = res, tag; break
    print('%s L=%s FINAL %s via %s' % (g6, Lbits, final, via), flush=True)
    return final

if __name__ == '__main__':
    a = sys.argv
    main(a[1], int(a[2]), a[3], int(a[4]) if len(a) > 4 else 900, int(a[5]) if len(a) > 5 else 12)
