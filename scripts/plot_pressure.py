#!/usr/bin/env python3
"""Draw what the free constant does to a pressure solve, and the bits its preconditioners need.

    scripts/plot_pressure.py build/ docs/img/applications/

Runs pressure_projection_3d five times past convergence and writes
pressure_projection_3d_constant.png. Then runs --study bits on a grid of 32 cells
per side and writes pressure_projection_3d_precond.png. About a minute in all.
Needs numpy and matplotlib.
"""
import csv
import io
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

INK, MUTED, GRID = "#191919", "#666666", "#e5e5e5"
BLUE, GREEN, PINK, YELLOW, VIOLET = "#2a78d6", "#008300", "#e87ba4", "#eda100", "#4a3aa7"
BITS = (8, 12, 16, 20, 24, 32)
LINES = {"jacobi": ("Jacobi", BLUE, "o"), "ssor": ("SSOR", PINK, "^"), "ic0": ("IC(0)", YELLOW, "D"), "ic0_stored": ("IC(0), only stored in posits", VIOLET, "v"),
         "multigrid": ("multigrid", GREEN, "s")}
ENV = {**os.environ, "MTL5_NUM_THREADS": "1"}


def frame(ax, title, axis):
    ax.set_title(title, loc="left", fontsize=11, color=INK)
    ax.grid(axis=axis, color=GRID, linewidth=0.8)
    ax.tick_params(length=0, colors=INK)
    ax.set_axisbelow(True)
    ax.spines[["top", "right", "left"]].set_visible(False)


def trace(app, number_type, constant):
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "trace.csv"
        done = subprocess.run([app, "--type", number_type, "--constant", constant, "--rtol", "1e-30", "--max-iterations", "395", "--trace", path],
                              env=ENV, stdout=subprocess.DEVNULL)
        if done.returncode not in (0, 3):   # 3: not converged, as meant here
            sys.exit(f"{app} failed")
        return list(csv.DictReader(path.open()))[1:]


def constant(app, out):
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.2))
    for number_type, color in (("posit<32,2>", BLUE), ("double", YELLOW)):
        for handling, style in (("keep", "-"), ("remove", (0, (4, 2)))):
            rows = trace(app, number_type, handling)
            label = f"{number_type}, constant {'kept' if handling == 'keep' else 'removed'}"
            for ax, column in ((left, "forward_error"), (right, "constant_part")):
                ax.plot([int(r["iteration"]) for r in rows], [max(float(r[column]), 1e-18) for r in rows], color=color, linestyle=style, linewidth=2, label=label)
    for ax in (left, right):
        ax.axvline(79, color=MUTED, linewidth=1)
        ax.set_yscale("log")
        ax.set_xlabel("iteration", color=MUTED)
    left.annotate("double is at 1e-8", (79, 0.97), xycoords=("data", "axes fraction"), xytext=(5, 0), textcoords="offset points", va="top", fontsize=9, color=MUTED)
    frame(left, "Error in the pressure, the constant aside", "y")
    frame(right, "The constant, over the size of the pressure", "y")
    handles, labels = left.get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, fontsize=9.5, loc="lower center", ncols=4, labelcolor=INK)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    fig.savefig(out / "pressure_projection_3d_constant.png", dpi=130)
    plt.close(fig)


def preconditioners(app, out):
    done = subprocess.run([app, "--study", "bits", "--grid", "32"], capture_output=True, text=True, check=True, env=ENV)
    rows = {r["type"]: r for r in csv.DictReader(io.StringIO(done.stdout))}
    fig, ax = plt.subplots(figsize=(9, 4.6))
    for key, (label, color, marker) in LINES.items():
        found = [(x, int(rows[f"posit<{n},2>"][key])) for x, n in enumerate(BITS) if rows[f"posit<{n},2>"][key].isdigit()]
        found.append((len(BITS), int(rows["double"][key])))
        ax.plot(*zip(*found), color=color, marker=marker, markersize=7, linewidth=2, label=label, linestyle=(0, (4, 2)) if key == "ic0_stored" else "-")
    ax.set_xticks(range(len(BITS) + 1), [f"posit<{n},2>" for n in BITS] + ["double"])
    ax.set_ylim(0, None)
    frame(ax, "Iterations to 1e-8 of CG in double, with the preconditioner in few bits, 32,768 unknowns", "y")
    ax.legend(frameon=False, fontsize=9.5, labelcolor=INK, loc="upper right")
    fig.tight_layout()
    fig.savefig(out / "pressure_projection_3d_precond.png", dpi=130)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    app, out = Path(sys.argv[1]).resolve() / "applications/krylov/pressure_projection_3d/pressure_projection_3d", Path(sys.argv[2])
    constant(app, out)
    preconditioners(app, out)


if __name__ == "__main__":
    main()
