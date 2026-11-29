/* sfc.h — 3D space-filling-curve keys for cell ordering. */
#ifndef SFC_H
#define SFC_H

#include <stdint.h>

enum sfc_type { SFC_ROW = 0, SFC_MORTON = 1, SFC_HILBERT = 2 };

/* Morton (Z-order) key: interleave bits of x, y, z (up to 21 bits each). */
uint64_t morton_key(unsigned x, unsigned y, unsigned z);

/* Hilbert key on a 2^bits cube (Skilling's transpose algorithm). */
uint64_t hilbert_key(unsigned x, unsigned y, unsigned z, int bits);

/*
 * Fill order[0..n-1] with the indices of an lc[0] x lc[1] x lc[2] cell grid
 * (row-major index c = (x*lc1 + y)*lc2 + z) in the visiting order of the
 * chosen curve. Non-power-of-two grids are handled by computing keys on the
 * enclosing 2^b cube and sorting the cells that exist.
 * rank (optional, may be NULL) receives the inverse: rank[c] = position of c.
 */
void sfc_cell_order(enum sfc_type type, const int lc[3], int *order, int *rank);

const char *sfc_name(enum sfc_type type);
int sfc_parse(const char *s); /* returns -1 on unknown name */

#endif
