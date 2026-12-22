/* blocks.c -- block events for rigidity percolation on the triangular lattice T (2026-12-05).
 * T in affine coords (a,b); neighbours (a,b)+-(1,0),(0,1),(-1,1).
 *
 * Design B (1-independent bond renormalisation on Z^2, squares of side L):
 *   Q = S_u u S_v = [0,2L]x[0,L].  A square owns horizontal/vertical edges whose lower-left end is in [x0,x1-1]x[y0,y1-1]
 *   (so it owns its bottom and left sides, not top/right) and all diagonals of its unit cells.
 *   Event E_B: one rigid component W of the open owned edges of Q contains, for each of the two squares S=[x0,x0+L]x[0,L]:
 *     H(S): a path in W, all vertices in [x0,x0+L]x[1,L-1], from a=x0 to a=x0+L   (inner horizontal crossing)
 *     V(S): a path in W, all vertices in [x0+1,x0+L-1]x[0,L], from b=0 to b=L    (inner vertical crossing)
 * Design A (independent hexagon tiles, triangular block lattice, site threshold 1/2):
 *   hexagon max(|a|,|b|,|a+b|)<=L, L even. Owns all non-rim edges and, on each of its 6 sides, the half of the side
 *   next to the side's counter-clockwise-start corner. Event E_A: one rigid component contains the designated set X:
 *   per side a fixed pair {mid, neighbour of mid toward a fixed corner} (same pair seen from both tiles).
 *
 * usage:  blocks mc   B|A L N seed p1 p2 ...     -> Monte Carlo estimate of P(event) at each p
 *         blocks enum B|A L                       -> exact counts N_k (k open edges among m owned) for all 2^m configs
 *         blocks info B|A L                       -> print n, m, edges
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include "pebble.h"

static int L, n, m, design;
static int ea[20000], eb[20000];         /* owned edges */
static int va[MAXV], vb[MAXV];         /* vertex coords */
static int vid[200][200]; static int OFF = 100;
static int X[64], nX;                  /* designated set (design A) */

static int getv(int a, int b) { int *p = &vid[a + OFF][b + OFF]; if (*p < 0) { *p = n; va[n] = a; vb[n] = b; n++; } return *p; }

static void build_B(void) {
  for (int a = 0; a <= 2 * L; a++) for (int b = 0; b <= L; b++) getv(a, b);
  for (int a = 0; a <= 2 * L - 1; a++) for (int b = 0; b <= L - 1; b++) {
    ea[m] = getv(a, b); eb[m] = getv(a + 1, b); m++;       /* horizontal */
    ea[m] = getv(a, b); eb[m] = getv(a, b + 1); m++;       /* vertical   */
    ea[m] = getv(a + 1, b); eb[m] = getv(a, b + 1); m++;   /* diagonal   */
  }
  /* edges on line b=0 with a=2L? (a,b)-(a+1,b) needs a<=2L-1: ok. vertical at a=0..2L-1 only: right side a=2L not owned. */
}
static int inhex(int a, int b) { int c = a + b; return abs(a) <= L && abs(b) <= L && abs(c) <= L; }
/* side index of a rim edge (both ends on same side line), or -1. sides: 0:a=L 1:a+b=L 2:b=L 3:a=-L 4:a+b=-L 5:b=-L (ccw order) */
static int side_of(int a, int b) { int s = -1;
  if (a == L) s = 0; if (a + b == L && s < 0) s = 1; if (b == L && s < 0) s = 2; if (a == -L && s < 0) s = 3; if (a + b == -L && s < 0) s = 4; if (b == -L && s < 0) s = 5; return s; }
static int on_side(int a, int b, int s) { switch (s) { case 0: return a == L; case 1: return a + b == L; case 2: return b == L; case 3: return a == -L; case 4: return a + b == -L; default: return b == -L; } }
/* corners in ccw order: side s runs from corner C[s] to C[s+1] */
static int Ca[6], Cb[6];
static void build_A(void) {
  /* corners ccw: (L,-L) -> side a=L -> (L,0) -> side a+b=L -> (0,L) -> side b=L -> (-L,L) -> side a=-L -> (-L,0) -> side a+b=-L -> (0,-L) -> side b=-L -> (L,-L) */
  int ca[6] = {L, L, 0, -L, -L, 0}, cb[6] = {-L, 0, L, L, 0, -L};
  for (int i = 0; i < 6; i++) { Ca[i] = ca[i]; Cb[i] = cb[i]; }
  for (int a = -L; a <= L; a++) for (int b = -L; b <= L; b++) if (inhex(a, b)) getv(a, b);
  int d[3][2] = {{1, 0}, {0, 1}, {-1, 1}};
  for (int a = -L; a <= L; a++) for (int b = -L; b <= L; b++) if (inhex(a, b)) for (int k = 0; k < 3; k++) {
    int a2 = a + d[k][0], b2 = b + d[k][1]; if (!inhex(a2, b2)) continue;
    int rim = -1; for (int s = 0; s < 6; s++) if (on_side(a, b, s) && on_side(a2, b2, s)) rim = s;
    if (rim >= 0) { /* own the half next to corner C[rim] (ccw start) : distance (in steps) of edge midpoint from C[rim] < L/2 */
      int s = rim; int da1 = abs(a - Ca[s]) + abs(b - Cb[s]) + abs(a + b - Ca[s] - Cb[s]); /* = 2*dist */
      int da2 = abs(a2 - Ca[s]) + abs(b2 - Cb[s]) + abs(a2 + b2 - Ca[s] - Cb[s]);
      int far = (da1 > da2 ? da1 : da2) / 2; /* index of the farther end from start corner */
      if (far > L / 2) continue;           /* not ours */
    }
    ea[m] = getv(a, b); eb[m] = getv(a2, b2); m++;
  }
  /* designated pair per side: vertices at distance L/2 and L/2+? from the ccw-start corner C[s] of the side as seen by the
     tile that owns the side's '+' role.  To be the same set seen from both tiles we fix it by geometry: the pair is
     {mid, mid's neighbour toward the corner C[s] for s in {0,1,2}, toward C[s+1] for s in {3,4,5}}. Under the
     translation to the neighbour tile, side s (s<3) becomes side s+3 and its corner C[s] becomes C[s+3+1]. */
  nX = 0;
  for (int s = 0; s < 6; s++) {
    int c0a = Ca[s], c0b = Cb[s], c1a = Ca[(s + 1) % 6], c1b = Cb[(s + 1) % 6];
    int ua = (c1a - c0a) / L, ub = (c1b - c0b) / L;      /* unit step along side */
    int h = L / 2;
    int ma = c0a + h * ua, mb = c0b + h * ub;
    int ta, tb; if (s < 3) { ta = ma - ua; tb = mb - ub; } else { ta = ma + ua; tb = mb + ub; }
    X[nX++] = getv(ma, mb); X[nX++] = getv(ta, tb);
  }
  /* dedupe */
  int k = 0; for (int i = 0; i < nX; i++) { int dup = 0; for (int j = 0; j < k; j++) if (X[j] == X[i]) dup = 1; if (!dup) X[k++] = X[i]; } nX = k;
}

/* ---------- evaluation ---------- */
static PG G;
static unsigned char inW[MAXV], open_[20000], seen[MAXV];
static int rhead[MAXV], rnext[2 * MAXV], rto[2 * MAXV], q[MAXV], indep[20000], lab[20000];
static int adjh[MAXV], adjn[40000], adjt[40000];

static int path_in(const unsigned char *W, int (*instrip)(int), int (*src)(int), int (*dst)(int)) {
  int qh = 0, qt = 0;
  for (int i = 0; i < n; i++) seen[i] = 0;
  for (int i = 0; i < n; i++) if (W[i] && instrip(i) && src(i)) { seen[i] = 1; q[qt++] = i; }
  while (qh < qt) { int x = q[qh++]; if (dst(x)) return 1;
    for (int e = adjh[x]; e >= 0; e = adjn[e]) { int y = adjt[e]; if (!seen[y] && W[y] && instrip(y)) { seen[y] = 1; q[qt++] = y; } } }
  return 0;
}
static int X0;
static int sH(int i) { return va[i] >= X0 && va[i] <= X0 + L && vb[i] >= 1 && vb[i] <= L - 1; }
static int sV(int i) { return va[i] >= X0 + 1 && va[i] <= X0 + L - 1 && vb[i] >= 0 && vb[i] <= L; }
static int hS(int i) { return va[i] == X0; } static int hT(int i) { return va[i] == X0 + L; }
static int vS(int i) { return vb[i] == 0; }  static int vT(int i) { return vb[i] == L; }

static int eval_cfg(const unsigned char *op) {
  pg_init(&G, n);
  int ni = 0;
  for (int e = 0; e < m; e++) if (op[e]) { if (pg_insert(&G, ea[e], eb[e])) indep[ni++] = e; }
  for (int e = 0; e < m; e++) lab[e] = 0;
  for (int t = 0; t < ni; t++) {
    int e = indep[t]; if (lab[e]) continue;
    int sz = pg_component(&G, ea[e], eb[e], inW, rhead, rnext, rto, q);
    for (int f = 0; f < ni; f++) if (inW[ea[indep[f]]] && inW[eb[indep[f]]]) lab[indep[f]] = 1;
    if (design == 'A') {
      if (sz < nX) continue;
      int ok = 1; for (int i = 0; i < nX; i++) if (!inW[X[i]]) { ok = 0; break; }
      if (ok) return 1;
    } else {
      if (sz < 2 * L + 1) continue;
      /* adjacency of component edges (open edges with both ends in W) */
      for (int i = 0; i < n; i++) adjh[i] = -1;
      int na = 0;
      for (int f = 0; f < m; f++) if (op[f] && inW[ea[f]] && inW[eb[f]]) {
        adjt[na] = eb[f]; adjn[na] = adjh[ea[f]]; adjh[ea[f]] = na++;
        adjt[na] = ea[f]; adjn[na] = adjh[eb[f]]; adjh[eb[f]] = na++; }
      int ok = 1;
      for (int s = 0; s < 2 && ok; s++) { X0 = s * L;
        if (!path_in(inW, sH, hS, hT)) ok = 0; else if (!path_in(inW, sV, vS, vT)) ok = 0; }
      if (ok) return 1;
    }
  }
  return 0;
}

static uint64_t rng_s[2];
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static uint64_t xr(void) { uint64_t s0 = rng_s[0], s1 = rng_s[1], r = s0 + s1; s1 ^= s0; rng_s[0] = rotl(s0, 55) ^ s1 ^ (s1 << 14); rng_s[1] = rotl(s1, 36); return r; }
static double urand(void) { return (xr() >> 11) * (1.0 / 9007199254740992.0); }

#ifndef NO_MAIN
int main(int argc, char **argv) {
  if (argc < 4) { fprintf(stderr, "usage: blocks mc|enum|info A|B L ...\n"); return 2; }
  design = argv[2][0]; L = atoi(argv[3]);
  for (int i = 0; i < 200; i++) for (int j = 0; j < 200; j++) vid[i][j] = -1;
  if (design == 'B') build_B(); else { if (L % 2) { fprintf(stderr, "design A needs even L\n"); return 2; } build_A(); }
  if (argv[1][0] == 'i') {
    printf("design %c L=%d n=%d m=%d\n", design, L, n, m);
    for (int e = 0; e < m; e++) printf("e%d (%d,%d)-(%d,%d)\n", e, va[ea[e]], vb[ea[e]], va[eb[e]], vb[eb[e]]);
    if (design == 'A') { printf("X:"); for (int i = 0; i < nX; i++) printf(" (%d,%d)", va[X[i]], vb[X[i]]); printf("\n"); }
    return 0;
  }
  if (argv[1][0] == 'e' && argv[1][1] == 'v') { /* eval: read lines of m 0/1 chars, print event value */
    static char line[8192];
    while (fgets(line, sizeof line, stdin)) { for (int e = 0; e < m; e++) open_[e] = line[e] == '1'; printf("%d\n", eval_cfg(open_)); fflush(stdout); }
    return 0;
  }
  if (argv[1][0] == 'm') {
    long N = atol(argv[4]); rng_s[0] = 0x9E3779B97F4A7C15ULL ^ atol(argv[5]); rng_s[1] = 0xD1B54A32D192ED03ULL + atol(argv[5]); for (int i = 0; i < 20; i++) xr();
    for (int k = 6; k < argc; k++) { double p = atof(argv[k]); long hit = 0;
      for (long t = 0; t < N; t++) { for (int e = 0; e < m; e++) open_[e] = urand() < p; hit += eval_cfg(open_); }
      double f = (double)hit / N; printf("%c L=%d m=%d p=%.4f P=%.5f +- %.5f (N=%ld)\n", design, L, m, p, f, 2 * __builtin_sqrt(f * (1 - f) / N), N); fflush(stdout); }
    return 0;
  }
  /* exact enumeration over all 2^m configurations: counts by number of open edges */
  if (m > 40) { fprintf(stderr, "m=%d too large for enum\n", m); return 2; }
  static uint64_t cnt[64]; uint64_t tot = 1ULL << m;
  for (uint64_t mask = 0; mask < tot; mask++) {
    for (int e = 0; e < m; e++) open_[e] = (mask >> e) & 1;
    if (eval_cfg(open_)) cnt[__builtin_popcountll(mask)]++;
  }
  printf("design %c L %d m %d\n", design, L, m);
  for (int k = 0; k <= m; k++) printf("%d %llu\n", k, (unsigned long long)cnt[k]);
  return 0;
}
#endif
