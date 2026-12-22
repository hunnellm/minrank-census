"""real_obstruction_example.py -- the graph ICzvbp}xo: maximum nullity 6 over R, but 7 over C (report, Prop. 9.2).

Z = Zhat = 7, and the census certified nullity 6.  Only the loop configuration L = {0, 3, 4, 7, 8, 9} has
Z(G, L) >= 7, and for it the ideal at rank 3 is NOT the unit ideal: complex matrices of nullity 7 exist.  This script
reproduces the argument that no real one does:
  1. scale the BFS tree from vertex 0 to 1, take the principal 3 x 3 pivot on {0, 1, 4}, bordered minors, saturation;
  2. the ideal has dimension 1 and a single minimal prime;
  3. that prime contains t^2 + t + 1 with t = e3_6 * e2_8 (the entries a_36 and a_28 of the scaled matrix), which has
     no real root.  The tree scaling can be done over R, so no real symmetric matrix with graph G has rank 3, and
     M(G) = 6.
No forcing rule can detect this: forcing bounds hold over every field, and over C the bound 7 is attained.
Usage: python3 real_obstruction_example.py      (needs Singular; prints the conclusion)
"""
import os, sys, subprocess
import networkx as nx
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grobner_bordered_minors as gbm

g6 = 'ICzvbp}xo'
n, E = gbm.from_g6(g6); G = nx.Graph(E); adj = [0] * n
for a, b in E: adj[a] |= 1 << b; adj[b] |= 1 << a
need = [L for L in range(1 << n) if gbm.zloop(n, adj, L) >= 7]
assert need == [int('1110011001', 2)], need
tree = {frozenset(e) for e in nx.bfs_tree(G, 0).to_undirected().edges()}
gbm.G6NAME = 'ICzvbp_xo'
fn = 'nonunit_%s.txt' % gbm.G6NAME
if os.path.exists(fn): os.remove(fn)
res, t = gbm.case(n, E, adj, need[0], 3, tree, 600)
assert res == 'NONUNIT', res
out = open(fn).read(); os.remove(fn)
primes = out.split('PRIME ')[1:]
assert 'DIM 1' in out and len(primes) == 1, 'expected one minimal prime of dimension 1'
P = primes[0].split('\n', 1)[1].split('ENDPRIME')[0].replace('\n', '')
vs = ['d%d' % u for u in range(n) if need[0] >> u & 1] + ['e%d_%d' % tuple(sorted(e)) for e in map(tuple, E) if frozenset(e) not in tree]
scr = 'ring rr=0,(%s),dp; ideal P = %s; P = std(P); poly t = e3_6*e2_8; print(reduce(t^2+t+1, P)); quit;' % (','.join(vs), P.strip().rstrip(','))
o = subprocess.run([gbm.SING, '-q'], input=scr, capture_output=True, text=True).stdout.strip()
assert o == '0', 't^2 + t + 1 is not in the prime'
print('ICzvbp}xo: complex matrices of rank 3 exist, but t^2 + t + 1 = 0 with t = a_36 a_28 has no real root,')
print('so no real matrix with this graph has rank 3: M = 6 over R (7 over C).')
