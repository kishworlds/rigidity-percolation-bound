/* pebble.h -- (2,3) pebble game for generic 2D rigidity (Laman), plus rigid components.
 * 2026-12-05. Generic sizes (up to MAXV vertices).
 * Each vertex holds 2 pebbles; an independent edge is directed and covers one pebble of its tail.
 * free(v) = 2 - outdeg(v).  Edge uv is independent of the current set iff 4 pebbles can be gathered on {u,v}.
 * Rigid component of an independent edge uv: gather 2 on u and 1 on v; then w is in the component
 * iff w cannot reach (along out-edges) a vertex other than u,v holding a free pebble.            */
#ifndef PEBBLE_H
#define PEBBLE_H
#include <string.h>
#ifndef MAXV
#define MAXV 5200
#endif
typedef struct {
  int n;
  int out[MAXV][2];
  unsigned char od[MAXV];
  /* scratch */
  int stk[MAXV], par[MAXV], mark[MAXV], stamp;
} PG;

static inline void pg_init(PG *g, int n) { g->n = n; memset(g->od, 0, n); memset(g->mark, 0, sizeof(int) * n); g->stamp = 0; }

static inline void pg_deledge(PG *g, int a, int b) { /* remove a->b */
  if (g->out[a][0] == b) { g->out[a][0] = g->out[a][1]; } g->od[a]--;
}
static inline void pg_addedge(PG *g, int a, int b) { g->out[a][g->od[a]++] = b; }

/* try to bring one free pebble to w, taking it from some x not in {ex1,ex2}. DFS along out-edges. */
static int pg_find(PG *g, int w, int ex1, int ex2) {
  int st = ++g->stamp, sp = 0;
  g->mark[w] = st; g->par[w] = -1; g->stk[sp++] = w;
  while (sp) {
    int x = g->stk[--sp];
    for (int i = 0; i < g->od[x]; i++) {
      int y = g->out[x][i];
      if (g->mark[y] == st) continue;
      g->mark[y] = st; g->par[y] = x;
      if (y != ex1 && y != ex2 && g->od[y] < 2) { /* free pebble at y: reverse path w..y */
        int c = y;
        while (g->par[c] != -1) { int p = g->par[c]; pg_deledge(g, p, c); pg_addedge(g, c, p); c = p; }
        return 1;
      }
      g->stk[sp++] = y;
    }
  }
  return 0;
}
/* gather pebbles on u (up to 2) and v (up to 2); return total free on u,v */
static int pg_gather(PG *g, int u, int v, int wu, int wv) {
  while (2 - g->od[u] < wu && pg_find(g, u, u, v)) ;
  while (2 - g->od[v] < wv && pg_find(g, v, u, v)) ;
  return (2 - g->od[u]) + (2 - g->od[v]);
}
/* insert edge; returns 1 if independent (kept), 0 if redundant */
static int pg_insert(PG *g, int u, int v) {
  if (pg_gather(g, u, v, 2, 2) == 4) { pg_addedge(g, u, v); return 1; }
  return 0;
}
/* are u,v rigidly connected (edge uv in the closure)? */
static int pg_rigid_pair(PG *g, int u, int v) {
  if (u == v) return 1;
  return pg_gather(g, u, v, 2, 2) < 4;
}
/* component of independent edge uv: writes inW[w]=1 for members. radj: reverse adjacency built here.
 * Uses BFS from free-pebble vertices along reversed out-edges.  O(n + #indep edges). */
static int pg_component(PG *g, int u, int v, unsigned char *inW, int *rhead, int *rnext, int *rto, int *q) {
  pg_gather(g, u, v, 2, 1);
  int n = g->n, ne = 0;
  for (int i = 0; i < n; i++) rhead[i] = -1;
  for (int a = 0; a < n; a++) for (int k = 0; k < g->od[a]; k++) { int b = g->out[a][k]; rto[ne] = a; rnext[ne] = rhead[b]; rhead[b] = ne++; }
  int qh = 0, qt = 0;
  for (int i = 0; i < n; i++) { inW[i] = 1; }
  for (int i = 0; i < n; i++) if (i != u && i != v && g->od[i] < 2) { inW[i] = 0; q[qt++] = i; }
  while (qh < qt) { int b = q[qh++]; for (int e = rhead[b]; e >= 0; e = rnext[e]) { int a = rto[e]; if (inW[a]) { inW[a] = 0; q[qt++] = a; } } }
  inW[u] = inW[v] = 1;
  int c = 0; for (int i = 0; i < n; i++) c += inW[i];
  return c;
}
#endif
