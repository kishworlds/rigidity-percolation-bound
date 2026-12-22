/* pgtest.c -- read graphs from stdin: "n m u1 v1 ... um vm", print rank and, for every vertex pair, rigid-connectivity bit.
   Used by validate.py to compare the pebble game against the rank of the rigidity matrix (mod p, random coordinates). */
#include <stdio.h>
#include "pebble.h"
static PG G;
int main(void) {
  int n, m;
  while (scanf("%d %d", &n, &m) == 2) {
    int U[4096], V[4096]; for (int i = 0; i < m; i++) scanf("%d %d", &U[i], &V[i]);
    pg_init(&G, n); int r = 0; for (int i = 0; i < m; i++) r += pg_insert(&G, U[i], V[i]);
    printf("%d", r);
    for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) printf(" %d", pg_rigid_pair(&G, a, b));
    printf("\n"); fflush(stdout);
  }
  return 0;
}
