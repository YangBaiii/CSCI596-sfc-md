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

## Results

Measured on a 2-core Intel Xeon @ 2.1 GHz (2 MB L2 per core, 260 MB L3),
GCC 13 `-O3 -march=native -fopenmp`. Best of 3 runs; data in
[`results/bench.csv`](results/bench.csv) and
[`results/bench_large.csv`](results/bench_large.csv).

![Traversal curves](results/curves_8x8x8.png)

![Speedup, 1 thread](results/speedup_1t.png)

| atoms | row, no reorder (s/step) | row + reorder | Morton + reorder | Hilbert + reorder |
|------:|------:|------:|------:|------:|
| 4,000 | 0.0096 | 1.17× | 1.08× | 1.12× |
| 55,296 | 0.152 | 1.61× | 1.37× | 1.37× |
| 442,368 | 1.557 | 1.61× | 1.87× | 1.68× |
| 1,492,992 | 5.408 | 1.89× | 1.95× | **2.00×** |

(1 thread; speedups relative to row-major traversal without reordering.)

**Findings**

1. **Atom reordering is the main win.** Sorting atoms by cell every 10 steps
   (an O(N) counting sort costing < 1% of runtime) speeds up the force loop
   by 1.2× at 4k atoms and up to 1.9× at 1.5M atoms. The gain grows with
   system size as the atom arrays fall out of cache.
2. **Curve choice matters only for very large systems.** Up to ~10⁵ atoms
   row-major traversal is as good as or slightly better than Morton/Hilbert.
   With reordered atoms, row-major order only needs three planes of cells in
   cache at once (≈ 0.7 MB at 256k atoms), which still fits in the 2 MB L2.
   At 1.5M atoms that working set exceeds L2, and Hilbert becomes the
   fastest order (≈ 5% over row-major + reorder, 2.0× overall).
3. **Physics is unchanged.** Traversal order alone gives bit-identical
   energies. Reordering changes floating-point summation order, so
   trajectories eventually diverge (MD is chaotic), but total energy is
   conserved equally well for every ordering:

![Energy](results/energy.png)

4. **OpenMP scales well on top.** With 2 threads all configurations run
   1.7–2.1× faster, and the reordering gain is preserved
   ([`results/speedup_2t.png`](results/speedup_2t.png)).

## Build and run

```bash
make            # builds ./md and ./sfc_test
make test       # checks the curve orderings

# 55k atoms, Hilbert traversal, reorder atoms every 10 steps, 2 threads
OMP_NUM_THREADS=2 ./md -u 24 -s 100 -a 10 -o hilbert -k 10

scripts/bench.sh 2         # full benchmark (1-2 threads), ~10 min
python3 scripts/plot.py    # regenerate figures in results/
```

`md` options: `-u` unit cells per side (atoms = 4u³), `-s` steps, `-a`
print interval, `-o row|morton|hilbert`, `-k` reorder interval (0 = off),
`-x 0|1` shuffle initial atom order, `-d` density, `-t` temperature,
`-r` seed.

## Repository layout

```
src/md.c          LJ MD with linked-list cells, ordering, reordering, OpenMP
src/sfc.[ch]      Morton and Hilbert keys, cell ordering
tests/sfc_test.c  curve correctness and locality checks
scripts/          bench.sh, plot.py, curves.py (Python mirror for plots)
results/          benchmark CSVs, energy traces, figures
```

## Next steps

* Port the ordering and reordering into the MPI code `pmd.c`, where each
  rank's subdomain (plus cached boundary atoms) gets the same treatment.
* Use Newton's third law with a half-shell neighbor stencil and compare
  with the conflict-free full-shell OpenMP loop.
* Measure L1/L2 miss rates with hardware counters (`perf stat`) to confirm
  the cache explanation directly.
* Run on a machine with smaller caches (e.g. USC CARC nodes) where the
  Morton/Hilbert crossover should appear at smaller system sizes.

## References

* D. C. Rapaport, *The Art of Molecular Dynamics Simulation*, 2nd ed., 2004.
* J. Skilling, "Programming the Hilbert curve", *AIP Conf. Proc.* 707, 381 (2004).
* J. Mellor-Crummey, D. Whalley, K. Kennedy, "Improving memory hierarchy
  performance for irregular applications using data and computation
  reorderings", *Int. J. Parallel Programming* 29, 217 (2001).
