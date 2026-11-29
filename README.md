# Space-Filling-Curve Cell Ordering for Linked-List-Cell Molecular Dynamics

CSCI 596 (Scientific Computing and Visualization) — Final Project

## Problem

Linked-list-cell molecular dynamics (MD), as in the class code `pmd.c`, computes
short-range forces by visiting every cell and its 26 neighbors. The usual way
to visit cells is a triple loop in **row-major** (x → y → z) order. Atoms are
stored in arrays indexed by an atom ID that, after the system has diffused for a
while, has **no relation to where the atom is in space**.

That means the inner force loop jumps around memory: neighboring atoms in space
are far apart in memory, and consecutive cells in the traversal touch
unrelated cache lines. On modern CPUs, the force loop becomes memory-bound
instead of compute-bound.

## Method

1. **Space-filling-curve (SFC) cell traversal.** Visit cells along a
   **Morton (Z-order)** or **Hilbert** curve instead of row-major order. Both
   curves map 3D cell coordinates to a 1D key that keeps spatially close cells
   close in the traversal, so neighbor cells loaded for one cell are likely
   still in cache for the next.
2. **Atom reordering.** Every *k* steps, sort the atom arrays (positions,
   velocities, accelerations) by the SFC key of the cell each atom lives in.
   Atoms in the same cell and in nearby cells then become contiguous in memory.
3. **OpenMP parallel force loop.** Split the SFC-ordered list of cells into
   contiguous chunks per thread, so each thread works on a spatially compact
   region.

## Experiments

* Lennard-Jones liquid in reduced units, FCC initial lattice, velocity-Verlet
  integration, periodic boundaries.
* The initial atom order is randomly shuffled to mimic a system that has
  diffused for a long time (an FCC lattice is otherwise already in perfect
  row-major order and would hide the effect).
* Compare wall-clock time per step for:
  `row` (no reordering), `row + sort`, `morton + sort`, `hilbert + sort`,
  for system sizes from 4,000 to ~440,000 atoms and 1–N OpenMP threads.
* Correctness: total energy must be conserved and must match across all
  orderings, since reordering only changes *which order* the same pairs are summed.

## Expected results

* Large speedup from atom reordering once the working set no longer fits in
  the L2 cache.
* A further, smaller gain from Hilbert over Morton over row-major traversal,
  because Hilbert has no long "jumps" between consecutive cells.
* Identical physics (energy curves overlap) for all orderings.

## Repository layout

```
src/        C source for the MD code and SFC routines
scripts/    benchmark and plotting scripts
results/    raw benchmark data and figures
```

## Status

Work in progress. See the commit history for step-by-step development.
