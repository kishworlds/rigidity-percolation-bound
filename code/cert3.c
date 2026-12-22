/* cert3.c -- same decomposition as cert2.c, but writes the WHOLE decomposition tree as a compact stream so that
 * check4.c can replay it and re-verify every good cylinder independently (no O(N^2) disjointness check needed:
 * disjointness follows from the replayed tree).  Record per explore() call, in DFS order:
 *   'P' (pruned, mass<eps)   'B' (bad)   'G' k w_1..w_k (edge indices, 1 byte each) + vertex mask of the witness
 *   component (ceil(n/8) bytes).  Header line: "CERT3 B L m n p0 eps\n".  Output is piped through gzip.
 * usage: cert3 B L p0 eps outfile.gz
 *
 * (original header of cert2.c follows)
 * cert2.c -- rigorous LOWER bound on P_p(E) for an increasing block event E by a witness decomposition (2026-12-05).
 * explore(O,C):  U = undecided.  if mass < eps -> undecided.  if !E(O u U) -> bad.
 *   else find W subset U, minimal (greedy) with E(O u W).  The cylinder (O u W open, C closed) is GOOD (E increasing).
 *   The rest of the cylinder splits into disjoint cylinders (O u {w1..w_{i-1}} open, C u {w_i} closed), explored recursively.
 * Good cylinders are disjoint, so  P_p(E) >= sum_good p^|open| (1-p)^|closed|  for every p.  Output: cnt[o][c] (exact integers).
 * Optional cylinder file (hex bitsets) lets check_cert.py re-verify every good cylinder independently.
 * usage: cert2 A|B L p0 eps [cylfile]   (m <= 256) */
#define NO_MAIN
#include "blocks.c"
#include <math.h>
#define NW 4
typedef struct { uint64_t w[NW]; } BS;
static inline int bget(const BS *s, int e) { return (s->w[e >> 6] >> (e & 63)) & 1; }
static inline void bset(BS *s, int e) { s->w[e >> 6] |= 1ULL << (e & 63); }
static inline int bcnt(const BS *s) { int c = 0; for (int i = 0; i < NW; i++) c += __builtin_popcountll(s->w[i]); return c; }
static unsigned char cfg[20000];
static uint64_t cnt[260][260];
static double p0, eps, lp, lq, good, bad, und; static long nodes, nevals, ngood;
static FILE *cyl;
static int evalset(const BS *open) { nevals++; for (int e = 0; e < m; e++) cfg[e] = bget(open, e); return eval_cfg(cfg); }

static void explore(BS O, BS C, double lm) {
  nodes++;
  double mass = exp(lm);
  if (mass < eps) { und += mass; fputc('P', cyl); return; }
  BS S; for (int i = 0; i < NW; i++) S.w[i] = 0;
  for (int e = 0; e < m; e++) if (!bget(&C, e)) bset(&S, e);       /* S = O u U */
  if (!evalset(&S)) { bad += mass; fputc('B', cyl); return; }
  /* restrict to the witness component: drop undecided edges not inside it (event depends only on E[W]) */
  BS T = O; int cand[260], nc = 0;
  for (int e = 0; e < m; e++) if (bget(&S, e) && !bget(&O, e) && inW[ea[e]] && inW[eb[e]]) { bset(&T, e); cand[nc++] = e; }
  /* greedy minimisation over undecided candidates */
  int Wl[260], nw = 0;
  for (int k = 0; k < nc; k++) { int e = cand[k];
    T.w[e >> 6] &= ~(1ULL << (e & 63));
    if (!evalset(&T)) { bset(&T, e); Wl[nw++] = e; } }
  /* T = O u W is good */
  good += mass * pow(p0, nw); ngood++;
  int no = bcnt(&O) + nw, ncl = bcnt(&C); cnt[no][ncl]++;
  if (!evalset(&T)) { fprintf(stderr, "internal: witness not good\n"); exit(3); }   /* sets inW */
  { fputc('G', cyl); fputc(nw, cyl); for (int i = 0; i < nw; i++) fputc(Wl[i], cyl);
    unsigned char mk[64] = {0}; for (int v = 0; v < n; v++) if (inW[v]) mk[v >> 3] |= 1 << (v & 7); fwrite(mk, 1, (n + 7) / 8, cyl); }
  /* children: w_1..w_{i-1} open, w_i closed */
  BS O2 = O; double l2 = lm;
  for (int i = 0; i < nw; i++) {
    BS C2 = C; bset(&C2, Wl[i]);
    explore(O2, C2, l2 + lq);
    bset(&O2, Wl[i]); l2 += lp;
  }
  if (nodes % 1000000 == 0) { fprintf(stderr, "nodes %ld evals %ld good %.6f bad %.6f und %.6f\n", nodes, nevals, good, bad, und); }
}
int main(int argc, char **argv) {
  if (argc < 6) { fprintf(stderr, "usage: cert3 B L p0 eps outfile.gz\n"); return 2; }
  design = argv[1][0]; L = atoi(argv[2]); p0 = atof(argv[3]); eps = atof(argv[4]);
  { char cmd[4096]; snprintf(cmd, sizeof cmd, "gzip -1 > '%s'", argv[5]); cyl = popen(cmd, "w"); }
  for (int i = 0; i < 200; i++) for (int j = 0; j < 200; j++) vid[i][j] = -1;
  if (design == 'B') build_B(); else build_A();
  if (m > 64 * NW) { fprintf(stderr, "m=%d too big\n", m); return 2; }
  if (m > 255 || n > 512) { fprintf(stderr, "too big for 1-byte edge ids\n"); return 2; }
  fprintf(cyl, "CERT3 %c %d %d %d %s %s\n", design, L, m, n, argv[3], argv[4]);
  lp = log(p0); lq = log(1 - p0);
  BS z; for (int i = 0; i < NW; i++) z.w[i] = 0;
  explore(z, z, 0.0);
  printf("design %c L %d m %d p0 %.6f eps %.3g nodes %ld evals %ld goodcyl %ld good %.8f bad %.8f undecided %.8f\n", design, L, m, p0, eps, nodes, nevals, ngood, good, bad, und);
  for (int o = 0; o <= m; o++) for (int c = 0; c <= m; c++) if (cnt[o][c]) printf("cnt %d %d %llu\n", o, c, (unsigned long long)cnt[o][c]);
  if (pclose(cyl) != 0) { fprintf(stderr, "gzip failed\n"); return 4; }
  return 0;
}
