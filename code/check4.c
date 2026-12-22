/* check4.c -- independent checker for cert3 certificates, design B (2026-12-05).
 * Does NOT include blocks.c / pebble.h: it rebuilds the geometry itself and proves rigidity by linear algebra.
 * Replays the decomposition tree from the stream: node (O,C) starts at (empty,empty);
 *   'P' / 'B'  : leaf, contributes nothing to the lower bound (no check needed);
 *   'G' k w_1..w_k mask : checks w_i are distinct and undecided at this node; T = O u {w_i};  checks that the edges of T
 *        inside the vertex set V(mask) have rigidity-matrix rank 2|V|-3 modulo the prime q = 2^31-1 at fixed pseudo-random
 *        integer points (rank mod q <= rank over Q <= generic rank <= 2|V|-3, so equality proves generic rigidity), and that
 *        this rigid graph contains the four inner crossings of the event.  Then children (O u {w_<i}, C u {w_i}) follow.
 * Because the checker itself builds the children, all certified cylinders (T open, C closed) are pairwise disjoint.
 * Output: cnt o c N  (number of certified cylinders with o open and c closed edges) -> LB(p) = sum N p^o (1-p)^c.
 * usage: check4 cert.gz */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#define Q 2147483647ULL
static int L, m, n, ea[300], eb[300], va[600], vb[600];
static uint64_t X[600], Y[600];
static FILE *in;
static int rd(void) { int c = getc(in); if (c == EOF) { fprintf(stderr, "unexpected EOF\n"); exit(5); } return c; }
static uint64_t pw(uint64_t a, uint64_t e) { uint64_t r = 1; a %= Q; while (e) { if (e & 1) r = r * a % Q; a = a * a % Q; e >>= 1; } return r; }
static long ngood, nP, nB; static uint64_t cnt[300][300];
static uint64_t M[300][130];
static int rank_mod(int rows, int cols) {
  int rk = 0;
  for (int c = 0; c < cols && rk < rows; c++) {
    int piv = -1; for (int i = rk; i < rows; i++) if (M[i][c]) { piv = i; break; }
    if (piv < 0) continue;
    if (piv != rk) for (int j = 0; j < cols; j++) { uint64_t t = M[rk][j]; M[rk][j] = M[piv][j]; M[piv][j] = t; }
    uint64_t inv = pw(M[rk][c], Q - 2);
    for (int i = rk + 1; i < rows; i++) if (M[i][c]) { uint64_t f = M[i][c] * inv % Q;
      for (int j = c; j < cols; j++) if (M[rk][j]) M[i][j] = (M[i][j] + (Q - f) * M[rk][j]) % Q; }
    rk++;
  }
  return rk;
}
static int inV[600], col[600], adjc[600], adj[600][8], seen[600], qu[600];
static int crossing(int x0, int horiz) {
  int qh = 0, qt = 0; for (int i = 0; i < n; i++) seen[i] = 0;
  #define INS(i) (horiz ? (va[i] >= x0 && va[i] <= x0 + L && vb[i] >= 1 && vb[i] <= L - 1) : (va[i] >= x0 + 1 && va[i] <= x0 + L - 1 && vb[i] >= 0 && vb[i] <= L))
  #define SRC(i) (horiz ? va[i] == x0 : vb[i] == 0)
  #define DST(i) (horiz ? va[i] == x0 + L : vb[i] == L)
  for (int i = 0; i < n; i++) if (inV[i] && INS(i) && SRC(i)) { seen[i] = 1; qu[qt++] = i; }
  while (qh < qt) { int x = qu[qh++]; if (DST(x)) return 1;
    for (int k = 0; k < adjc[x]; k++) { int y = adj[x][k]; if (!seen[y] && INS(y)) { seen[y] = 1; qu[qt++] = y; } } }
  return 0;
}
static unsigned char O[300], C[300];
static int nO, nC;
static void node(void) {
  int t = rd();
  if (t == 'P') { nP++; return; }
  if (t == 'B') { nB++; return; }
  if (t != 'G') { fprintf(stderr, "bad tag %d\n", t); exit(5); }
  int k = rd(), w[300];
  for (int i = 0; i < k; i++) { w[i] = rd(); if (w[i] >= m || O[w[i]] || C[w[i]]) { fprintf(stderr, "witness edge not undecided\n"); exit(6); }
    for (int j = 0; j < i; j++) if (w[j] == w[i]) { fprintf(stderr, "repeated witness edge\n"); exit(6); } }
  unsigned char mk[80]; for (int i = 0; i < (n + 7) / 8; i++) mk[i] = rd();
  int nv = 0; for (int v = 0; v < n; v++) { inV[v] = (mk[v >> 3] >> (v & 7)) & 1; if (inV[v]) col[v] = nv++; adjc[v] = 0; }
  for (int i = 0; i < k; i++) O[w[i]] = 2;   /* temporarily open */
  int rows = 0;
  for (int e = 0; e < m; e++) if (O[e] && inV[ea[e]] && inV[eb[e]]) {
    int u = ea[e], v = eb[e];
    for (int j = 0; j < 2 * nv; j++) M[rows][j] = 0;
    uint64_t dx = (X[u] + Q - X[v]) % Q, dy = (Y[u] + Q - Y[v]) % Q;
    M[rows][2 * col[u]] = dx; M[rows][2 * col[u] + 1] = dy; M[rows][2 * col[v]] = (Q - dx) % Q; M[rows][2 * col[v] + 1] = (Q - dy) % Q;
    rows++; adj[u][adjc[u]++] = v; adj[v][adjc[v]++] = u;
  }
  if (nv < 3 || rank_mod(rows, 2 * nv) != 2 * nv - 3) { fprintf(stderr, "witness not rigid (nv=%d)\n", nv); exit(7); }
  for (int s = 0; s < 2; s++) if (!crossing(s * L, 1) || !crossing(s * L, 0)) { fprintf(stderr, "crossing missing\n"); exit(8); }
  for (int i = 0; i < k; i++) O[w[i]] = 0;
  ngood++; cnt[nO + k][nC]++;
  /* children */
  int added = 0;
  for (int i = 0; i < k; i++) {
    C[w[i]] = 1; nC++; node(); C[w[i]] = 0; nC--;
    O[w[i]] = 1; nO++; added++;
  }
  for (int i = 0; i < k; i++) O[w[i]] = 0; nO -= added;
}
int main(int argc, char **argv) {
  char cmd[4096]; snprintf(cmd, sizeof cmd, "gzip -dc '%s'", argv[1]); in = popen(cmd, "r");
  char d; int mm, nn; char p0s[64], eps[64];
  if (fscanf(in, "CERT3 %c %d %d %d %63s %63s", &d, &L, &mm, &nn, p0s, eps) != 6 || d != 'B') { fprintf(stderr, "bad header\n"); return 5; }
  getc(in);
  /* geometry, built here: vertices a=0..2L, b=0..L (index a*(L+1)+b); edges for a<2L, b<L: (a,b)-(a+1,b), (a,b)-(a,b+1), (a+1,b)-(a,b+1) */
  n = (2 * L + 1) * (L + 1);
  for (int a = 0; a <= 2 * L; a++) for (int b = 0; b <= L; b++) { va[a * (L + 1) + b] = a; vb[a * (L + 1) + b] = b; }
  m = 0;
  for (int a = 0; a < 2 * L; a++) for (int b = 0; b < L; b++) {
    ea[m] = a * (L + 1) + b; eb[m++] = (a + 1) * (L + 1) + b;
    ea[m] = a * (L + 1) + b; eb[m++] = a * (L + 1) + b + 1;
    ea[m] = (a + 1) * (L + 1) + b; eb[m++] = a * (L + 1) + b + 1;
  }
  if (m != mm || n != nn) { fprintf(stderr, "geometry mismatch m %d/%d n %d/%d\n", m, mm, n, nn); return 5; }
  uint64_t s = 0x2026120512345ULL;
  for (int v = 0; v < n; v++) { s = s * 6364136223846793005ULL + 1442695040888963407ULL; X[v] = (s >> 33) % Q;
                                 s = s * 6364136223846793005ULL + 1442695040888963407ULL; Y[v] = (s >> 33) % Q; }
  node();
  if (getc(in) != EOF) { fprintf(stderr, "trailing data\n"); return 5; }
  pclose(in);
  printf("check4: L=%d m=%d n=%d p0=%s eps=%s : certified good cylinders %ld (pruned %ld, bad %ld) -- all rigid (rank mod 2^31-1) with the 4 crossings\n", L, m, n, p0s, eps, ngood, nP, nB);
  for (int o = 0; o <= m; o++) for (int c = 0; c <= m; c++) if (cnt[o][c]) printf("cnt %d %d %llu\n", o, c, (unsigned long long)cnt[o][c]);
  return 0;
}
