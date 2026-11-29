/* sfc.c — Morton and Hilbert curve keys, cell ordering. */
#include "sfc.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Spread the low 21 bits of v so there are two zero bits between each. */
static uint64_t spread3(uint64_t v) {
  v &= 0x1fffff;
  v = (v | v << 32) & 0x1f00000000ffffULL;
  v = (v | v << 16) & 0x1f0000ff0000ffULL;
  v = (v | v << 8) & 0x100f00f00f00f00fULL;
  v = (v | v << 4) & 0x10c30c30c30c30c3ULL;
  v = (v | v << 2) & 0x1249249249249249ULL;
  return v;
}

uint64_t morton_key(unsigned x, unsigned y, unsigned z) {
  return spread3(x) << 2 | spread3(y) << 1 | spread3(z);
}

/*
 * J. Skilling, "Programming the Hilbert curve", AIP Conf. Proc. 707 (2004).
 * Converts axes coordinates to the "transpose" form of the Hilbert index,
 * whose bits are then interleaved into a single key.
 */
uint64_t hilbert_key(unsigned x, unsigned y, unsigned z, int bits) {
  unsigned X[3] = {x, y, z};
  unsigned M = 1u << (bits - 1), P, Q, t;

  for (Q = M; Q > 1; Q >>= 1) { /* inverse undo */
    P = Q - 1;
    for (int i = 0; i < 3; i++) {
      if (X[i] & Q) {
        X[0] ^= P;
      } else {
        t = (X[0] ^ X[i]) & P;
        X[0] ^= t;
        X[i] ^= t;
      }
    }
  }
  for (int i = 1; i < 3; i++) X[i] ^= X[i - 1]; /* Gray encode */
  t = 0;
  for (Q = M; Q > 1; Q >>= 1)
    if (X[2] & Q) t ^= Q - 1;
  for (int i = 0; i < 3; i++) X[i] ^= t;

  uint64_t key = 0;
  for (int b = bits - 1; b >= 0; b--)
    for (int i = 0; i < 3; i++) key = key << 1 | ((X[i] >> b) & 1u);
  return key;
}

typedef struct { uint64_t key; int c; } keyed_t;

static int cmp_keyed(const void *a, const void *b) {
  const keyed_t *p = a, *q = b;
  if (p->key < q->key) return -1;
  if (p->key > q->key) return 1;
  return p->c - q->c;
}

void sfc_cell_order(enum sfc_type type, const int lc[3], int *order, int *rank) {
  int n = lc[0] * lc[1] * lc[2];
  int maxl = lc[0];
  if (lc[1] > maxl) maxl = lc[1];
  if (lc[2] > maxl) maxl = lc[2];
  int bits = 1;
  while ((1 << bits) < maxl) bits++;

  keyed_t *kc = malloc(sizeof(keyed_t) * n);
  for (int x = 0; x < lc[0]; x++)
    for (int y = 0; y < lc[1]; y++)
      for (int z = 0; z < lc[2]; z++) {
        int c = (x * lc[1] + y) * lc[2] + z;
        uint64_t key;
        switch (type) {
          case SFC_MORTON: key = morton_key(x, y, z); break;
          case SFC_HILBERT: key = hilbert_key(x, y, z, bits); break;
          default: key = (uint64_t)c; break;
        }
        kc[c].key = key;
        kc[c].c = c;
      }
  qsort(kc, n, sizeof(keyed_t), cmp_keyed);
  for (int k = 0; k < n; k++) {
    order[k] = kc[k].c;
    if (rank) rank[kc[k].c] = k;
  }
  free(kc);
}

const char *sfc_name(enum sfc_type type) {
  switch (type) {
    case SFC_MORTON: return "morton";
    case SFC_HILBERT: return "hilbert";
    default: return "row";
  }
}

int sfc_parse(const char *s) {
  if (!strcmp(s, "row")) return SFC_ROW;
  if (!strcmp(s, "morton")) return SFC_MORTON;
  if (!strcmp(s, "hilbert")) return SFC_HILBERT;
  return -1;
}
