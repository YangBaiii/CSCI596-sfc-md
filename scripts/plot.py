#!/usr/bin/env python3
"""Plot benchmark results and the cell traversal curves.

Usage: python3 scripts/plot.py
Reads results/bench.csv (and results/energy_*.txt if present) and writes
PNG figures into results/.
"""
import csv
import glob
import os
import sys
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")

LABELS = {
    "row_nosort": "row-major, no reorder",
    "row_sort": "row-major + reorder",
    "morton_sort": "Morton + reorder",
    "hilbert_sort": "Hilbert + reorder",
}
COLORS = {
    "row_nosort": "#9aa0a6",
    "row_sort": "#4c78a8",
    "morton_sort": "#f58518",
    "hilbert_sort": "#54a24b",
}
plt.rcParams.update({"figure.dpi": 140, "axes.spines.top": False, "axes.spines.right": False})


def load_bench():
    data = defaultdict(dict)  # (config, threads) -> {atoms: per_step}
    for path in sorted(glob.glob(os.path.join(RES, "bench*.csv"))):
        with open(path) as f:
            for row in csv.DictReader(f):
                key = (row["config"], int(row["threads"]))
                data[key][int(row["atoms"])] = float(row["per_step_s"])
    return data


def plot_time_per_atom(data, threads):
    fig, ax = plt.subplots(figsize=(6.4, 4))
    for cfg in LABELS:
        pts = sorted(data.get((cfg, threads), {}).items())
        if not pts:
            continue
        n = [p[0] for p in pts]
        us = [p[1] / p[0] * 1e6 for p in pts]  # microseconds per atom per step
        ax.plot(n, us, "o-", color=COLORS[cfg], label=LABELS[cfg])
    ax.set_xscale("log")
    ax.set_xlabel("atoms")
    ax.set_ylabel("time per atom per step (µs)")
    ax.set_title(f"Cost per atom, {threads} thread{'s' if threads > 1 else ''}")
    ax.set_ylim(bottom=0)
    ax.legend(frameon=False)
    fig.tight_layout()
    out = os.path.join(RES, f"time_per_atom_{threads}t.png")
    fig.savefig(out)
    plt.close(fig)
    return out


def plot_speedup(data, threads):
    base = data.get(("row_nosort", threads), {})
    fig, ax = plt.subplots(figsize=(6.4, 4))
    for cfg in ["row_sort", "morton_sort", "hilbert_sort"]:
        pts = sorted(data.get((cfg, threads), {}).items())
        n = [a for a, _ in pts if a in base]
        s = [base[a] / t for a, t in pts if a in base]
        ax.plot(n, s, "o-", color=COLORS[cfg], label=LABELS[cfg])
    ax.axhline(1.0, color="#9aa0a6", lw=1, ls="--")
    ax.set_xscale("log")
    ax.set_xlabel("atoms")
    ax.set_ylabel("speedup vs. row-major, no reorder")
    ax.set_title(f"Speedup from data locality, {threads} thread{'s' if threads > 1 else ''}")
    ax.legend(frameon=False)
    fig.tight_layout()
    out = os.path.join(RES, f"speedup_{threads}t.png")
    fig.savefig(out)
    plt.close(fig)
    return out


def plot_curves():
    """Draw row-major, Morton and Hilbert traversals of an 8x8x8 cell grid."""
    sys.path.insert(0, os.path.join(ROOT, "scripts"))
    from curves import cell_order  # noqa: E402

    fig = plt.figure(figsize=(11, 3.8))
    for i, name in enumerate(["row", "morton", "hilbert"]):
        ax = fig.add_subplot(1, 3, i + 1, projection="3d")
        xyz = cell_order(name, 8)
        xs, ys, zs = zip(*xyz)
        n = len(xs)
        cmap = plt.get_cmap("viridis")
        for k in range(n - 1):
            ax.plot(xs[k:k + 2], ys[k:k + 2], zs[k:k + 2], color=cmap(k / n), lw=1.2)
        ax.set_title(name.capitalize() if name != "row" else "Row-major")
        ax.set_xticks([]); ax.set_yticks([]); ax.set_zticks([])
        ax.view_init(elev=22, azim=-60)
    fig.suptitle("Cell traversal order on an 8×8×8 grid (color = visit order)")
    fig.tight_layout()
    out = os.path.join(RES, "curves_8x8x8.png")
    fig.savefig(out)
    plt.close(fig)
    return out


def plot_energy():
    files = sorted(glob.glob(os.path.join(RES, "energy_*.txt")))
    if not files:
        return None
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    styles = {"row": ("-", 3.5), "morton": ("--", 2.2), "hilbert": (":", 1.6)}
    for f in files:
        name = os.path.basename(f)[7:-4]
        steps, tot = [], []
        for line in open(f):
            if line.startswith("#") or not line.strip():
                continue
            p = line.split()
            steps.append(int(p[0]))
            tot.append(float(p[3]))
        ls, lw = styles.get(name, ("-", 1.5))
        ax.plot(steps, tot, ls, lw=lw, label=name)
    ax.set_xlabel("MD step")
    ax.set_ylabel("total energy per atom")
    ax.set_title("Total energy is conserved equally well for every ordering")
    ax.legend(frameon=False)
    fig.tight_layout()
    out = os.path.join(RES, "energy.png")
    fig.savefig(out)
    plt.close(fig)
    return out


if __name__ == "__main__":
    outs = [plot_curves()]
    if os.path.exists(os.path.join(RES, "bench.csv")):
        data = load_bench()
        for t in sorted({k[1] for k in data}):
            outs += [plot_time_per_atom(data, t), plot_speedup(data, t)]
    e = plot_energy()
    if e:
        outs.append(e)
    for o in outs:
        print("wrote", os.path.relpath(o, ROOT))
