#!/usr/bin/env python3
"""Draw what exact sums do for the elastic beam, and the precision its preconditioners need.

    scripts/plot_elasticity.py build/ docs/img/applications/

Runs elasticity_3d --study types, one process for each number type, and writes
elasticity_3d_sums.png. Then runs --study precond and writes elasticity_3d_precond.png.
A few minutes in all. Needs numpy and matplotlib.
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

INK, MUTED, GRID = "#191919", "#666666", "#e5e5e5"
BLUE, GREEN, PINK, YELLOW, VIOLET = "#2a78d6", "#008300", "#e87ba4", "#eda100", "#4a3aa7"
TYPES = ["posit<32,2>", "cfloat<40,8>", "posit<40,2>", "cfloat<48,11>", "posit<48,2>"]
BITS = (8, 12, 16, 20, 24, 32)
LINES = {"jacobi": ("Jacobi", BLUE, "o"), "block": ("3 × 3 blocks", GREEN, "s"), "ssor": ("SSOR", PINK, "^"), "ic0": ("IC(0)", YELLOW, "D"),
         "ic0_stored": ("IC(0), only stored in posits", VIOLET, "v")}


def study(app, *arguments):
    done = subprocess.run([app, "--study", *arguments], capture_output=True, text=True, check=True, env={**os.environ, "MTL5_NUM_THREADS": "1"})
    return list(csv.DictReader(io.StringIO(done.stdout)))


def frame(ax, title, axis):
    ax.set_title(title, loc="left", fontsize=11, color=INK)
    ax.grid(axis=axis, color=GRID, linewidth=0.8)
    ax.tick_params(length=0, colors=INK)
    ax.set_axisbelow(True)
    ax.spines[["top", "right", "left"]].set_visible(False)


def sums(app, out):
    with ThreadPoolExecutor(max(1, (os.cpu_count() or 2) // 2)) as pool:
        rows = dict(zip(TYPES, pool.map(lambda t: {r["matvec"]: r for r in study(app, "types", "--type", t)}, TYPES)))
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 3.9), sharey=True)
    for ax, column in ((left, "floor_residual"), (right, "forward_error")):
        for y, t in enumerate(reversed(TYPES)):
            naive, exact = (float(rows[t][s][column]) for s in ("naive", "quire"))
            ax.plot([naive, exact], [y, y], color="#c2c2c2", linewidth=2, zorder=1)
            ax.plot(naive, y, "o", color=BLUE, markersize=9, label="ordinary sums" if y == 0 else None)
            ax.plot(exact, y, "D", color=YELLOW, markersize=8, label="exact sums (quire)" if y == 0 else None)
            if ax is right:
                ax.plot(float(rows[t]["naive"]["data_error"]), y, "|", color=INK, markersize=22, markeredgewidth=1.5,
                        label="only the matrix and the load rounded" if y == 0 else None)
        ax.set_xscale("log")
        ax.set_yticks(range(len(TYPES)), list(reversed(TYPES)))
        ax.set_ylim(-0.6, len(TYPES) - 0.4)
    frame(left, "Lowest relative residual", "x")
    frame(right, "Error in the displacements", "x")
    handles, labels = right.get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, fontsize=9.5, loc="lower center", ncols=3, labelcolor=INK)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    fig.savefig(out / "elasticity_3d_sums.png", dpi=130)
    plt.close(fig)


def preconditioners(app, out):
    rows = {r["type"]: r for r in study(app, "precond") if r["scaled"] == "no"}
    fig, ax = plt.subplots(figsize=(9, 4.6))
    for key, (label, color, marker) in LINES.items():
        found = [(x, int(rows[f"posit<{n},2>"][key])) for x, n in enumerate(BITS) if rows[f"posit<{n},2>"][key].isdigit()]
        found.append((len(BITS), int(rows["double"][key])))
        ax.plot(*zip(*found), color=color, marker=marker, markersize=7, linewidth=2, label=label, linestyle=(0, (4, 2)) if key == "ic0_stored" else "-")
    ax.set_xticks(range(len(BITS) + 1), [f"posit<{n},2>" for n in BITS] + ["double"])
    ax.set_ylim(0, None)
    frame(ax, "Iterations to 1e-8 of CG in double, with the preconditioner in few bits", "y")
    ax.legend(frameon=False, fontsize=9.5, labelcolor=INK, loc="upper right")
    fig.tight_layout()
    fig.savefig(out / "elasticity_3d_precond.png", dpi=130)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    app, out = Path(sys.argv[1]).resolve() / "applications/krylov/elasticity_3d/elasticity_3d", Path(sys.argv[2])
    sums(app, out)
    preconditioners(app, out)


if __name__ == "__main__":
    main()
