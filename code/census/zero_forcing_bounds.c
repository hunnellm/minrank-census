/* zero_forcing_bounds.c -- for every graph on stdin (graph6, one per line; at most 16 vertices) print
       graph6  Z(G)  Zhat(G)  Zhat(G - 0)  Zhat(G - 1) ...  Zhat(G - (n-1))
   These are the inputs to stage 1 (upper bound UB = min(Zhat, min_v M(G-v) + 1), lower bound max_v M(G-v) - 1).
   The forcing code is the same as in zero_forcing_lib.c (see there for the definitions).
   Build: cc -O3 -o bin/zero_forcing_bounds zero_forcing_bounds.c */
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




static void parse(char *p){ n=*p++-63; full=(1<<n)-1; memset(adj,0,sizeof adj);
  int k=0,x=0; for(int j=1;j<n;j++)for(int i=0;i<j;i++){ if(k==0){x=*p++-63;k=6;} k--;
  if(x>>k&1){adj[i]|=1<<j;adj[j]|=1<<i;} } }
int main(void){ char line[256];
  while(fgets(line,256,stdin)){ line[strcspn(line,"\n")]=0; if(!*line)continue;
    parse(line); int m=n, base[32]; memcpy(base,adj,sizeof base);
    int z=Zstd(), zh=Zhat(z); printf("%s %d %d",line,z,zh);
    for(int v=0;v<m;v++){ /* delete v */
      n=m-1; full=(1<<n)-1; memset(adj,0,sizeof adj);
      for(int a=0,ia=0;a<m;a++){ if(a==v)continue; int ib=0;
        for(int b=0;b<m;b++){ if(b==v)continue; if(base[a]>>b&1) adj[ia]|=1<<ib; ib++; } ia++; }
      int z2=Zstd(); printf(" %d",Zhat(z2)); }
    n=m; putchar('\n'); }
  return 0; }
