/* zero_forcing_lib.c -- exact zero forcing numbers Z(G) and Zhat(G) for graphs on at most 16 vertices,
   as a shared library for graphs.py (ctypes).  Build: cc -O3 -shared -fPIC -o bin/zero_forcing_lib.so zero_forcing_lib.c

   Graphs are given by adjacency bitmasks: adj[i] has bit j set iff ij is an edge.
   * Z (standard zero forcing): a blue vertex with exactly one white neighbor forces it.  Z = least size of a blue
     set that forces everything; found by trying k = 0, 1, 2, ...
   * Zhat (enhanced zero forcing): for a loop configuration L (L = set of vertices with nonzero diagonal entry),
     the loop rule lets ANY vertex u force w if w is the only white vertex in N(u), counting u itself when u is in L.
     Zhat = max over all 2^n loop configurations of the least size of a forcing set.  Found by descending from Z:
     Zhat >= s + 1 iff some L has no forcing set of size s.
   M(G) <= Zhat(G) <= Z(G) for every graph.
   Note: an earlier version visited only 2^n - 1 of the 2^n loop configurations in failing(); the loop below visits
   all of them (selftest.py has a regression test). */
#include <stdio.h>
#include <string.h>
#include <stdlib.h>

static int n, full, adj[32];

static inline int clos(int S, int L) {            /* loop rule, any vertex may force */
  int ch = 1;
  while (ch && S != full) { ch = 0;
    for (int u = 0; u < n; u++) {
      int w = (adj[u] | (((L >> u) & 1) << u)) & ~S;
      if (w && !(w & (w - 1))) { S |= w; ch = 1; } } }
  return S; }

static inline int closstd(int S) {                /* standard rule, blue vertices force */
  int ch = 1;
  while (ch && S != full) { ch = 0;
    for (int u = 0; u < n; u++) if ((S >> u) & 1) {
      int w = adj[u] & ~S;
      if (w && !(w & (w - 1))) { S |= w; ch = 1; } } }
  return S; }

/* is there a forcing set of size <= s, using picks of index >= minw */
static int can(int S, int L, int s, int minw) {
  S = clos(S, L);
  if (S == full) return 1;
  if (s == 0) return 0;
  for (int w = minw; w < n; w++) if (!((S >> w) & 1))
    if (can(S | (1 << w), L, s - 1, w + 1)) return 1;
  return 0; }

static int canstd(int S, int s, int minw) {
  S = closstd(S);
  if (S == full) return 1;
  if (s == 0) return 0;
  for (int w = minw; w < n; w++) if (!((S >> w) & 1))
    if (canstd(S | (1 << w), s - 1, w + 1)) return 1;
  return 0; }

static int Zstd(void) { int k = 0; while (!canstd(0, k, 0)) k++; return k; }

/* exists a loop configuration with no forcing set of size s ?  (then Zhat >= s+1) */
static int failing(int s) {
  int N = 1 << n, mask = N - 1;
  if (!can(0, 0, s, 0)) return 1;
  if (!can(0, mask, s, 0)) return 1;
  unsigned mult = 0x9E3779B1u | 1;                 /* odd stride: permutation of [0,2^n) */
  for (int i = 1; i < N; i++) {             /* all nonzero L (fixed: N - 1 skipped L = -mult mod N) */
    int L = (int)(((unsigned)i * mult) & mask);
    if (!can(0, L, s, 0)) return 1; }
  return 0; }

static int Zhat(int z) {                           /* exact Zhat, descending from Z */
  int k = z;
  while (k > 0 && !failing(k - 1)) k--;
  return k; }




int zhat_adj(int nn, const int *a) {               /* exact Zhat of a graph on nn <= 16 vertices */
  n = nn; full = (1 << n) - 1;
  for (int i = 0; i < n; i++) adj[i] = a[i];
  return Zhat(Zstd()); }
int z_adj(int nn, const int *a) {
  n = nn; full = (1 << n) - 1;
  for (int i = 0; i < n; i++) adj[i] = a[i];
  return Zstd(); }
