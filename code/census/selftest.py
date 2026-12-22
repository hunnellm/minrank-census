"""selftest.py -- quick checks before a run (about a minute):
  * Z and Zhat of E_1..E_7, the seven connected graphs of order 8 with Zhat < Z;
  * the matcher for the five order-9 exceptions (on random relabelings);
  * a regression test for a loop configuration that an earlier version of the Zhat code skipped;
  * Zhat against brute force (every loop configuration, every forcing set) on 150 random graphs;
  * geng at order 8: 11,117 connected graphs, exactly 7 with Zhat < Z.
Usage: python3 selftest.py <path to geng>
"""
import sys, subprocess, random
import exact_formulas
from graphs import from_g6, zhat, zf
E8 = {'G}iA@?': (3, 2), 'GrcmR?': (4, 3), 'GzcmR?': (4, 3), 'GrsmR?': (4, 3),
      'GzkmR?': (4, 3), 'GzsmR?': (4, 3), 'Gz{mR?': (4, 3)}
for s, (z, zh) in E8.items():
    n, E = from_g6(s); assert (zf(n, E), zhat(n, E)) == (z, zh), s
for s, m in exact_formulas.KNOWN9.items():
    n, E = from_g6(s); p = list(range(n)); random.shuffle(p)
    assert exact_formulas.known9(n, [(p[a], p[b]) for a, b in E]) == m, s
# regression test for the skipped-configuration bug: this 7-vertex labeling needs L = 79
E7 = [(0, 3), (0, 4), (0, 5), (0, 6), (3, 4), (3, 5), (3, 6), (4, 1), (1, 5), (1, 6), (6, 2)]
assert zhat(7, E7) == 4, 'Zhat bug: skipped loop configuration'
# brute force (every loop configuration, every forcing set) on random relabeled graphs
import itertools
def zhat_bf(n, E):
    adj = [0] * n
    for a, b in E: adj[a] |= 1 << b; adj[b] |= 1 << a
    full = (1 << n) - 1; best = 0
    for L in range(1 << n):
        def clos(S):
            ch = True
            while ch and S != full:
                ch = False
                for u in range(n):
                    w = (adj[u] | ((L >> u & 1) << u)) & ~S
                    if w and not w & (w - 1): S |= w; ch = True
            return S
        k = next(k for k in range(n + 1) if any(clos(sum(1 << v for v in B)) == full for B in itertools.combinations(range(n), k)))
        best = max(best, k)
    return best
rng = random.Random(7)
for _ in range(150):
    n = rng.randint(3, 7); E = [(a, b) for a in range(n) for b in range(a + 1, n) if rng.random() < 0.45]
    assert zhat(n, E) == zhat_bf(n, E), (n, E)
out = subprocess.run([sys.argv[1], '-c', '-q', '8'], capture_output=True, text=True).stdout.split()
gaps = [s for s in out if zf(*from_g6(s)) > zhat(*from_g6(s))]
assert len(out) == 11117 and len(gaps) == 7, (len(out), len(gaps))
print('self-test passed (E_1..E_7, KNOWN9, Zhat regression + 150 brute-force checks, geng order 8: 11117 graphs, 7 with Zhat < Z)')
