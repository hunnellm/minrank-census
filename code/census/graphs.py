"""graphs.py -- graph6 input/output and the zero forcing numbers Z(G) and Zhat(G).

Z and Zhat are computed by the small C library built from zero_forcing_lib.c (run_census.sh builds it as
bin/zero_forcing_lib.so); this module loads it with ctypes.
  from_g6(s)  -> (n, E)      decode a graph6 string; vertices 0..n-1, E a list of pairs (i, j) with i < j
  g6(n, E)    -> str         encode
  zf(n, E)    -> Z(G)        standard zero forcing number
  zhat(n, E)  -> Zhat(G)     enhanced zero forcing number: the largest, over all loop configurations L, of the
                             least size of a forcing set under the loop rule.  M(G) <= Zhat(G) <= Z(G).
"""
import os, ctypes
_here = os.path.dirname(os.path.abspath(__file__))
_lib = ctypes.CDLL(os.path.join(_here, 'bin', 'zero_forcing_lib.so'))
_lib.zhat_adj.argtypes = _lib.z_adj.argtypes = [ctypes.c_int, ctypes.POINTER(ctypes.c_int)]
def from_g6(s):
    n = ord(s[0]) - 63; bits = []
    for c in s[1:]:
        x = ord(c) - 63
        bits += [(x >> k) & 1 for k in range(5, -1, -1)]
    E = []; k = 0
    for j in range(1, n):
        for i in range(j):
            if bits[k]: E.append((i, j))
            k += 1
    return n, E
def g6(n, E):
    A = [[0] * n for _ in range(n)]
    for i, j in E: A[i][j] = A[j][i] = 1
    bits = [A[i][j] for j in range(1, n) for i in range(j)]
    while len(bits) % 6: bits.append(0)
    out = chr(63 + n)
    for t in range(0, len(bits), 6):
        v = 0
        for b in bits[t:t + 6]: v = v * 2 + b
        out += chr(63 + v)
    return out
def _adj(n, E):
    a = (ctypes.c_int * max(n, 1))()
    for i, j in E: a[i] |= 1 << j; a[j] |= 1 << i
    return a
def zhat(n, E):
    return _lib.zhat_adj(n, _adj(n, E)) if n else 0
def zf(n, E):
    return _lib.z_adj(n, _adj(n, E)) if n else 0
