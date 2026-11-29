/*
 * sfc_test.c — sanity checks for the space-filling-curve orderings.
 *
 * 1. Every ordering is a permutation of the cells.
 * 2. On a 2^b cube, consecutive Hilbert cells are face neighbors
 *    (Manhattan distance exactly 1) — the defining Hilbert property.
 * 3. Morton order matches a direct bit-interleave on small examples.
 * 4. Report the mean jump length between consecutive cells for each
 *    ordering, the locality figure of merit used in the README.
 */
#include <stdio.h>
#include <stdlib.h>

#include "../src/sfc.h"

static int fails = 0;
#define CHECK(cond, ...) \
  do { if (!(cond)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); fails++; } } while (0)

static void coords(int c, const int lc[3], int *x, int *y, int *z) {
  *x = c / (lc[1] * lc[2]);
  *y = (c / lc[2]) % lc[1];
  *z = c % lc[2];
}

static double mean_jump(enum sfc_type t, const int lc[3], int *maxjump) {
  int n = lc[0] * lc[1] * lc[2];
  int *order = malloc(sizeof(int) * n), *seen = calloc(n, sizeof(int));
  sfc_cell_order(t, lc, order, NULL);
  for (int k = 0; k < n; k++) seen[order[k]]++;
  for (int c = 0; c < n; c++) CHECK(seen[c] == 1, "%s: cell %d seen %d times", sfc_name(t), c, seen[c]);
  double sum = 0;
  *maxjump = 0;
  for (int k = 1; k < n; k++) {
    int x0, y0, z0, x1, y1, z1;
    coords(order[k - 1], lc, &x0, &y0, &z0);
    coords(order[k], lc, &x1, &y1, &z1);
    int d = abs(x1 - x0) + abs(y1 - y0) + abs(z1 - z0);
    sum += d;
    if (d > *maxjump) *maxjump = d;
  }
  free(order);
  free(seen);
  return sum / (n - 1);
}

int main(void) {
  /* Morton spot checks: key bits are ...x1y1z1x0y0z0 */
  CHECK(morton_key(0, 0, 1) == 1, "morton z");
  CHECK(morton_key(0, 1, 0) == 2, "morton y");
  CHECK(morton_key(1, 0, 0) == 4, "morton x");
  CHECK(morton_key(1, 1, 1) == 7, "morton 111");
  CHECK(morton_key(2, 0, 0) == 32, "morton x=2");

  /* Hilbert adjacency on power-of-two cubes */
  for (int b = 1; b <= 5; b++) {
    int L = 1 << b, lc[3] = {L, L, L}, mj;
    mean_jump(SFC_HILBERT, lc, &mj);
    CHECK(mj == 1, "hilbert %d^3: max jump %d (expected 1)", L, mj);
  }

  /* Locality report on grids used in the benchmarks */
  int grids[][3] = {{8, 8, 8}, {11, 11, 11}, {16, 16, 16}, {29, 29, 29}};
  printf("%-10s %-8s %10s %8s\n", "grid", "order", "mean_jump", "max_jump");
  for (unsigned g = 0; g < sizeof grids / sizeof grids[0]; g++) {
    for (int t = SFC_ROW; t <= SFC_HILBERT; t++) {
      int mj;
      double m = mean_jump(t, grids[g], &mj);
      printf("%2dx%2dx%-4d %-8s %10.3f %8d\n", grids[g][0], grids[g][1], grids[g][2],
             sfc_name(t), m, mj);
    }
  }

  if (fails) { printf("%d check(s) failed\n", fails); return 1; }
  printf("all checks passed\n");
  return 0;
}
