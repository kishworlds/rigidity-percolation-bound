/* disjoint.c -- check that the cylinders (T open, C closed) of a cert2 file are pairwise disjoint (2026-12-05).
   Two cylinders intersect iff T1&C2 == 0 and T2&C1 == 0.  O(N^2). usage: disjoint cylfile */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
int main(int argc, char **argv) {
  FILE *f = fopen(argv[1], "r"); if (!f) return 2;
  long cap = 1 << 16, N = 0; uint64_t (*T)[4] = malloc(cap * 32), (*C)[4] = malloc(cap * 32);
  char ts[80], cs[80], ws[4096];
  while (fscanf(f, "%64s %64s %4095s", ts, cs, ws) == 3) {
    if (N == cap) { cap *= 2; T = realloc(T, cap * 32); C = realloc(C, cap * 32); }
    for (int i = 0; i < 4; i++) { char b[17]; memcpy(b, ts + 16 * (3 - i), 16); b[16] = 0; T[N][i] = strtoull(b, 0, 16);
                                  memcpy(b, cs + 16 * (3 - i), 16); b[16] = 0; C[N][i] = strtoull(b, 0, 16); }
    N++;
  }
  long bad = 0;
  for (long i = 0; i < N; i++) for (long j = i + 1; j < N; j++) {
    int sep = 0; for (int k = 0; k < 4; k++) if ((T[i][k] & C[j][k]) | (T[j][k] & C[i][k])) { sep = 1; break; }
    if (!sep) { if (bad < 5) fprintf(stderr, "overlap %ld %ld\n", i, j); bad++; }
  }
  printf("cylinders %ld, overlapping pairs %ld\n", N, bad);
  return bad != 0;
}
