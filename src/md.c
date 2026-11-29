/*
 * md.c — Lennard-Jones molecular dynamics with linked-list cells.
 *
 * Reduced LJ units, FCC initial lattice, velocity-Verlet integration,
 * periodic boundary conditions. Structure follows the CSCI 596 class code
 * (md.c / pmd.c), written as a single-process code so that the cell
 * traversal order and atom memory layout can be studied in isolation.
 *
 * Usage: ./md [options]
 *   -u N      unit cells per dimension (atoms = 4*N^3), default 10
 *   -s N      number of MD steps, default 100
 *   -a N      print energies every N steps, default 10
 *   -d RHO    density, default 0.8
 *   -t T      initial temperature, default 1.0
 *   -x 0|1    shuffle initial atom order (mimic diffused system), default 1
 *   -r SEED   random seed, default 12345
 *   -o ORDER  cell traversal order: row | morton | hilbert, default row
 *   -k N      reorder atoms in memory by cell order every N steps
 *             (0 = never), default 0
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "sfc.h"

#ifdef _OPENMP
#include <omp.h>
#endif

#define RCUT 2.5
#define DELTAT 0.005

/* ---- parameters ---- */
static int InitUcell = 10, StepLimit = 100, StepAvg = 10, Shuffle = 1;
static double Density = 0.8, InitTemp = 1.0;
static unsigned int Seed = 12345;
static enum sfc_type Order = SFC_ROW;
static int SortInterval = 0;

/* ---- system state ---- */
static int nAtom;
static double (*r)[3], (*rv)[3], (*ra)[3];
static double Region[3];
static double potEnergy, kinEnergy, totEnergy, temperature;

/* ---- cells ---- */
static int lc[3], nCell;
static double rc[3];
static int *head, *lscl;
static int *cellOrder; /* cellOrder[k] = index of k-th cell visited */
static int *cellRank;  /* cellRank[c]  = position of cell c in traversal */

static double now(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static double urand(void) { return rand() / (RAND_MAX + 1.0); }

static void *xmalloc(size_t n) {
  void *p = malloc(n);
  if (!p) { fprintf(stderr, "out of memory\n"); exit(1); }
  return p;
}

static void parse_args(int argc, char **argv) {
  for (int i = 1; i < argc - 1; i += 2) {
    const char *k = argv[i], *v = argv[i + 1];
    if (!strcmp(k, "-u")) InitUcell = atoi(v);
    else if (!strcmp(k, "-s")) StepLimit = atoi(v);
    else if (!strcmp(k, "-a")) StepAvg = atoi(v);
    else if (!strcmp(k, "-d")) Density = atof(v);
    else if (!strcmp(k, "-t")) InitTemp = atof(v);
    else if (!strcmp(k, "-x")) Shuffle = atoi(v);
    else if (!strcmp(k, "-r")) Seed = (unsigned)atoi(v);
    else if (!strcmp(k, "-k")) SortInterval = atoi(v);
    else if (!strcmp(k, "-o")) {
      int o = sfc_parse(v);
      if (o < 0) { fprintf(stderr, "unknown order %s\n", v); exit(1); }
      Order = (enum sfc_type)o;
    }
    else { fprintf(stderr, "unknown option %s\n", k); exit(1); }
  }
}

/* FCC lattice with random velocities, zero total momentum. */
static void init_conf(void) {
  static const double gap0[4][3] = {
      {0.0, 0.0, 0.0}, {0.0, 0.5, 0.5}, {0.5, 0.0, 0.5}, {0.5, 0.5, 0.0}};
  double gap = pow(4.0 / Density, 1.0 / 3.0);
  for (int a = 0; a < 3; a++) Region[a] = gap * InitUcell;

  nAtom = 4 * InitUcell * InitUcell * InitUcell;
  r = xmalloc(sizeof(double[3]) * nAtom);
  rv = xmalloc(sizeof(double[3]) * nAtom);
  ra = xmalloc(sizeof(double[3]) * nAtom);

  int n = 0;
  for (int i = 0; i < InitUcell; i++)
    for (int j = 0; j < InitUcell; j++)
      for (int k = 0; k < InitUcell; k++)
        for (int m = 0; m < 4; m++, n++) {
          r[n][0] = gap * (i + gap0[m][0]);
          r[n][1] = gap * (j + gap0[m][1]);
          r[n][2] = gap * (k + gap0[m][2]);
        }

  /* Shuffle storage order so memory order is unrelated to position. */
  if (Shuffle) {
    for (int i = nAtom - 1; i > 0; i--) {
      int j = (int)(urand() * (i + 1));
      for (int a = 0; a < 3; a++) {
        double t = r[i][a]; r[i][a] = r[j][a]; r[j][a] = t;
      }
    }
  }

  double vSum[3] = {0, 0, 0}, v2 = 0;
  double vMag = sqrt(3.0 * InitTemp);
  for (int i = 0; i < nAtom; i++) {
    double z = 2 * urand() - 1, phi = 2 * M_PI * urand(), s = sqrt(1 - z * z);
    rv[i][0] = vMag * s * cos(phi);
    rv[i][1] = vMag * s * sin(phi);
    rv[i][2] = vMag * z;
    for (int a = 0; a < 3; a++) vSum[a] += rv[i][a];
  }
  for (int i = 0; i < nAtom; i++)
    for (int a = 0; a < 3; a++) {
      rv[i][a] -= vSum[a] / nAtom;
      v2 += rv[i][a] * rv[i][a];
    }
  /* rescale to exact initial temperature */
  double scale = sqrt(3.0 * InitTemp * nAtom / v2);
  for (int i = 0; i < nAtom; i++)
    for (int a = 0; a < 3; a++) rv[i][a] *= scale;
}

static void init_cells(void) {
  for (int a = 0; a < 3; a++) {
    lc[a] = (int)(Region[a] / RCUT);
    if (lc[a] < 3) { fprintf(stderr, "system too small for cells\n"); exit(1); }
    rc[a] = Region[a] / lc[a];
  }
  nCell = lc[0] * lc[1] * lc[2];
  head = xmalloc(sizeof(int) * nCell);
  lscl = xmalloc(sizeof(int) * nAtom);
  cellOrder = xmalloc(sizeof(int) * nCell);
  cellRank = xmalloc(sizeof(int) * nCell);
  sfc_cell_order(Order, lc, cellOrder, cellRank);
}

static inline int cell_of(const double *ri, int *cxyz) {
  for (int a = 0; a < 3; a++) {
    int ca = (int)(ri[a] / rc[a]);
    if (ca >= lc[a]) ca = lc[a] - 1;
    if (ca < 0) ca = 0;
    cxyz[a] = ca;
  }
  return (cxyz[0] * lc[1] + cxyz[1]) * lc[2] + cxyz[2];
}

static void build_cells(void) {
  int cxyz[3];
  for (int c = 0; c < nCell; c++) head[c] = -1;
  /* Insert in reverse so each cell's list is in ascending atom index. */
  for (int i = nAtom - 1; i >= 0; i--) {
    int c = cell_of(r[i], cxyz);
    lscl[i] = head[c];
    head[c] = i;
  }
}

/*
 * Reorder atoms in memory so that atoms are stored in the order their cells
 * are visited. Counting sort by cell rank: O(nAtom + nCell). Positions,
 * velocities and accelerations are permuted together (ra is needed by the
 * next half kick).
 */
static double (*tmp3)[3];
static int *sortCnt, *sortKey;

static void permute3(double (*a)[3], const int *dest) {
  for (int i = 0; i < nAtom; i++) {
    int d = dest[i];
    tmp3[d][0] = a[i][0]; tmp3[d][1] = a[i][1]; tmp3[d][2] = a[i][2];
  }
  memcpy(a, tmp3, sizeof(double[3]) * nAtom);
}

static void sort_atoms(void) {
  int cxyz[3];
  if (!tmp3) {
    tmp3 = xmalloc(sizeof(double[3]) * nAtom);
    sortCnt = xmalloc(sizeof(int) * (nCell + 1));
    sortKey = xmalloc(sizeof(int) * nAtom);
  }
  memset(sortCnt, 0, sizeof(int) * (nCell + 1));
  for (int i = 0; i < nAtom; i++) {
    sortKey[i] = cellRank[cell_of(r[i], cxyz)];
    sortCnt[sortKey[i] + 1]++;
  }
  for (int k = 0; k < nCell; k++) sortCnt[k + 1] += sortCnt[k];
  /* sortKey[i] becomes the destination index of atom i (stable) */
  for (int i = 0; i < nAtom; i++) sortKey[i] = sortCnt[sortKey[i]]++;
  permute3(r, sortKey);
  permute3(rv, sortKey);
  permute3(ra, sortKey);
}

/*
 * Force computation. Each atom i accumulates only its own force from all j
 * in the 27 surrounding cells (no Newton's-third-law update of j). This
 * doubles the pair work but makes the loop free of write conflicts, which is
 * what allows the OpenMP version later on.
 */
static void compute_accel(void) {
  const double rrCut = RCUT * RCUT;
  const double rc2i = 1.0 / rrCut, rc6i = rc2i * rc2i * rc2i;
  const double eCut = 4.0 * rc6i * (rc6i - 1.0);
  double lpe = 0.0;

  build_cells();

  /* Static schedule: thread t gets a contiguous block of the traversal,
   * which for Morton/Hilbert order is a spatially compact region. */
#pragma omp parallel for schedule(static) reduction(+ : lpe)
  for (int k = 0; k < nCell; k++) {
    int c = cellOrder[k];
    int cx = c / (lc[1] * lc[2]);
    int cy = (c / lc[2]) % lc[1];
    int cz = c % lc[2];
    for (int i = head[c]; i >= 0; i = lscl[i]) {
      double fx = 0, fy = 0, fz = 0;
      const double xi = r[i][0], yi = r[i][1], zi = r[i][2];
      for (int dx = -1; dx <= 1; dx++)
        for (int dy = -1; dy <= 1; dy++)
          for (int dz = -1; dz <= 1; dz++) {
            /* periodic image shift of the neighbor cell */
            int nx = cx + dx, ny = cy + dy, nz = cz + dz;
            double sx = 0, sy = 0, sz = 0;
            if (nx < 0) { nx += lc[0]; sx = -Region[0]; } else if (nx >= lc[0]) { nx -= lc[0]; sx = Region[0]; }
            if (ny < 0) { ny += lc[1]; sy = -Region[1]; } else if (ny >= lc[1]) { ny -= lc[1]; sy = Region[1]; }
            if (nz < 0) { nz += lc[2]; sz = -Region[2]; } else if (nz >= lc[2]) { nz -= lc[2]; sz = Region[2]; }
            int c1 = (nx * lc[1] + ny) * lc[2] + nz;
            const double xs = xi - sx, ys = yi - sy, zs = zi - sz;
            for (int j = head[c1]; j >= 0; j = lscl[j]) {
              if (j == i) continue;
              double drx = xs - r[j][0], dry = ys - r[j][1], drz = zs - r[j][2];
              double rr = drx * drx + dry * dry + drz * drz;
              if (rr < rrCut) {
                double ri2 = 1.0 / rr, ri6 = ri2 * ri2 * ri2;
                double fcVal = 48.0 * ri2 * ri6 * (ri6 - 0.5);
                fx += fcVal * drx;
                fy += fcVal * dry;
                fz += fcVal * drz;
                lpe += 0.5 * (4.0 * ri6 * (ri6 - 1.0) - eCut);
              }
            }
          }
      ra[i][0] = fx; ra[i][1] = fy; ra[i][2] = fz;
    }
  }
  potEnergy = lpe;
}

static void half_kick(void) {
#pragma omp parallel for schedule(static)
  for (int i = 0; i < nAtom; i++)
    for (int a = 0; a < 3; a++) rv[i][a] += 0.5 * DELTAT * ra[i][a];
}

static void drift(void) {
#pragma omp parallel for schedule(static)
  for (int i = 0; i < nAtom; i++)
    for (int a = 0; a < 3; a++) {
      double x = r[i][a] + DELTAT * rv[i][a];
      x -= Region[a] * floor(x / Region[a]); /* wrap into [0, Region) */
      if (x >= Region[a]) x -= Region[a];
      r[i][a] = x;
    }
}

static void eval_props(void) {
  double v2 = 0;
#pragma omp parallel for schedule(static) reduction(+ : v2)
  for (int i = 0; i < nAtom; i++)
    for (int a = 0; a < 3; a++) v2 += rv[i][a] * rv[i][a];
  kinEnergy = 0.5 * v2 / nAtom;
  potEnergy /= nAtom;
  totEnergy = kinEnergy + potEnergy;
  temperature = kinEnergy * 2.0 / 3.0;
}

int main(int argc, char **argv) {
  parse_args(argc, argv);
  srand(Seed);
  init_conf();
  init_cells();

  printf("# atoms %d  cells %d x %d x %d  order %s  sort_every %d\n", nAtom,
         lc[0], lc[1], lc[2], sfc_name(Order), SortInterval);
#ifdef _OPENMP
  printf("# threads %d\n", omp_get_max_threads());
#else
  printf("# threads 1 (built without OpenMP)\n");
#endif
  printf("# step  temperature  potential  total\n");

  double tForce = 0, tSort = 0, t0 = now(), t;
  if (SortInterval > 0) { t = now(); sort_atoms(); tSort += now() - t; }
  t = now(); compute_accel(); tForce += now() - t;
  eval_props();
  printf("%6d %12.6f %12.6f %12.6f\n", 0, temperature, potEnergy, totEnergy);

  for (int step = 1; step <= StepLimit; step++) {
    half_kick();
    drift();
    if (SortInterval > 0 && step % SortInterval == 0) {
      t = now(); sort_atoms(); tSort += now() - t;
    }
    t = now(); compute_accel(); tForce += now() - t;
    half_kick();
    if (step % StepAvg == 0) {
      eval_props();
      printf("%6d %12.6f %12.6f %12.6f\n", step, temperature, potEnergy, totEnergy);
    }
  }
  double tTotal = now() - t0;
  printf("# time_total %.4f s  time_force %.4f s  time_sort %.4f s  per_step %.6f s\n",
         tTotal, tForce, tSort, tTotal / StepLimit);
  return 0;
}
