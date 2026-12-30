#!/usr/bin/env python3
"""Draw how much precision each nonsymmetric solver needs in its ILU(0), and how
that changes with the grid.

    scripts/plot_double_glazing.py build/ docs/img/applications/

Runs double_glazing_2d --study precond, about 35 seconds on 20 hardware
threads, and writes double_glazing_2d_ilu0.png. Then runs --study grids, about
ten minutes, and writes double_glazing_2d_grids.png. Needs numpy and matplotlib.
"""
import csv
import io
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, LogNorm

INK, MUTED, FAILS = "#191919", "#666666", "#f0f0f0"
BLUES = LinearSegmentedColormap.from_list("blues", ["#d6e8fb", "#257de0", "#0d3f78"])
SOLVERS = {"gmres": "GMRES(30)", "idr_s": "IDR(4)", "bicgstab": "BiCGSTAB", "bicgstab_ell": "BiCGSTAB(4)",
           "cgs": "CGS", "tfqmr": "TFQMR", "bicg": "BiCG", "qmr": "QMR"}
POSITS = [f"posit<{n},2>" for n in (8, 12, 16, 20, 24, 32, 40, 48)]


def study(app, solver):
    done = subprocess.run([app, "--study", "precond", "--solver", solver], capture_output=True, text=True, check=True,
                          env={**os.environ, "MTL5_NUM_THREADS": "1"})
    return {row["precond_type"]: row for row in csv.DictReader(io.StringIO(done.stdout))}


def grid_case(app, case):
    grid, solver, bits = case
    done = subprocess.run([app, "--study", "grids", "--grid", str(grid), "--solver", solver, "--precond-type", f"posit<{bits},2>",
                           "--repeats", "1" if case[:2] == (192, "gmres") else "5", "--max-iterations", "10000"], capture_output=True, text=True, check=True, env={**os.environ, "MTL5_NUM_THREADS": "1"})
    row = next(csv.DictReader(io.StringIO(done.stdout)))
    # Most of the runs, or the median would describe the lucky ones. GMRES has one on 192², for the time it takes.
    return int(row["median"]) / int(row["double_iterations"]) if 2 * int(row["converged"]) > int(row["runs"]) else np.nan


def draw_grids(app, out):
    grids, solvers, bits = (24, 48, 96, 192), ("gmres", "idr_s", "bicgstab"), (12, 16, 20, 24, 32)
    cases = [(g, s, b) for g in reversed(grids) for s in solvers for b in bits]
    with ThreadPoolExecutor(max_workers=4) as pool:   # up to five threads each
        ratio = dict(zip(cases, pool.map(lambda c: grid_case(app, c), cases)))
    fig, axes = plt.subplots(1, len(solvers), figsize=(11, 4), sharey=True)
    for ax, solver in zip(axes, solvers):
        for b, color in zip(bits, BLUES(np.linspace(0.25, 1, len(bits)))):
            y = [ratio[g, solver, b] for g in grids]
            ax.plot(grids, y, color=color, linewidth=2, marker="o", markersize=7, markeredgecolor="white", markeredgewidth=1.5, label=f"{b} bits")
            last = max((i for i, v in enumerate(y) if not np.isnan(v)), default=len(grids))   # none: nothing to mark
            if last < len(grids) - 1:
                ax.annotate("then fails", (grids[last], y[last]), xytext=(6, 6), textcoords="offset points", fontsize=9, color=MUTED)
        ax.set_xscale("log", base=2)
        ax.set_yscale("log", base=2)
        ax.set_xticks(grids, [f"{g}²" for g in grids])
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.set_yticks([1, 2, 4], ["1×", "2×", "4×"])
        ax.set_ylim(0.9, 5.2)
        ax.set_xlabel("cells", color=INK)
        ax.set_title(SOLVERS[solver], loc="left", fontsize=11, color=INK)
        ax.grid(axis="y", color="#e5e5e5", linewidth=0.8)
        ax.tick_params(length=0, colors=INK)
        ax.spines[["top", "right", "left"]].set_visible(False)
    axes[0].set_ylabel("iterations, relative to ILU(0) in double", color=INK)
    fig.legend(*axes[0].get_legend_handles_labels(), title="ILU(0) in posit<n,2>", loc="center right", frameon=False, fontsize=9, title_fontsize=9)
    fig.tight_layout(rect=(0, 0, 0.87, 1))
    fig.savefig(out / "double_glazing_2d_grids.png", dpi=130)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    app = Path(sys.argv[1]).resolve() / "applications/krylov/double_glazing_2d/double_glazing_2d"
    with ThreadPoolExecutor(max_workers=2) as pool:   # nine threads each
        runs = dict(zip(SOLVERS, pool.map(lambda s: study(app, s), SOLVERS)))

    ratio = np.full((len(SOLVERS), len(POSITS)), np.nan)
    fig, ax = plt.subplots(figsize=(9, 4.8))
    for i, rows in enumerate(runs.values()):
        for j, name in enumerate(POSITS):
            row, best = rows[name], int(rows["double"]["median"])
            ok, of = int(row["converged"]), int(row["runs"])
            if ok == 0:
                ax.text(j, i, "fails", ha="center", va="center", fontsize=9, color=MUTED)
                continue
            ratio[i, j] = max(1, int(row["median"]) / best)
            ax.text(j, i, f"{int(row['median']) / best:.1f}×" + (f"\n{ok} of {of}" if ok < of else ""), ha="center", va="center",
                    fontsize=9, color="white" if ratio[i, j] > 1.7 else INK)
    colors = BLUES.copy()
    colors.set_bad(FAILS)
    ax.imshow(np.ma.masked_invalid(ratio), cmap=colors, norm=LogNorm(1, 4), aspect="auto")
    ax.set_xticks(range(len(POSITS)), [n.split("<")[1].split(",")[0] for n in POSITS])
    ax.set_yticks(range(len(SOLVERS)), SOLVERS.values())
    ax.set_xlabel("bits of the posit<n,2> in which ILU(0) is factored and applied, inside a solve in double", color=INK)
    ax.set_title("Iterations to 1e-8, relative to ILU(0) in double", loc="left", fontsize=11, color=INK)
    ax.set_xticks(np.arange(-0.5, len(POSITS)), minor=True)
    ax.set_yticks(np.arange(-0.5, len(SOLVERS)), minor=True)
    ax.grid(which="minor", color="white", linewidth=2)
    ax.tick_params(which="both", length=0, colors=INK)
    ax.spines[:].set_visible(False)
    fig.tight_layout()
    fig.savefig(Path(sys.argv[2]) / "double_glazing_2d_ilu0.png", dpi=130)
    draw_grids(app, Path(sys.argv[2]))


if __name__ == "__main__":
    main()
