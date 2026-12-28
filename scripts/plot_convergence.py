#!/usr/bin/env python3
"""Draw how the heat sink's error falls, iteration by iteration.

    scripts/plot_convergence.py build/applications/krylov/heat_sink_2d/heat_sink_2d docs/img/applications/

Runs the application with --trace for each line, about half a minute in all, and writes
heat_sink_2d_solvers.png (CG and the methods it replaced, in double) and
heat_sink_2d_precision.png (CG in five number types, to the end of their
precision). Needs numpy and matplotlib.
"""
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BLUE, ORANGE, AQUA, YELLOW, MAGENTA = "#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"
INK, MUTED, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"

LONG = ["--max-iterations", "100000"]
SOLVERS = {
    "CG": (BLUE, ["--solver", "cg"]),
    "SOR, ω = 1.95": (ORANGE, ["--solver", "sor", "--omega", "1.95"]),
    "Gauss-Seidel": (AQUA, ["--solver", "sor", *LONG]),
    "Jacobi": (YELLOW, ["--solver", "jacobi", *LONG]),
    "steepest descent": (MAGENTA, ["--solver", "sd", *LONG]),
}
# A tolerance that no type reaches, so that every line runs on to its floor.
ON = ["--rtol", "1e-14", "--max-iterations", "800"]
TYPES = {
    "double": (BLUE, ["--type", "double", *ON]),
    "posit<48,2>": (ORANGE, ["--type", "posit<48,2>", *ON]),
    "posit<40,2>": (AQUA, ["--type", "posit<40,2>", *ON]),
    "posit<32,2>": (YELLOW, ["--type", "posit<32,2>", *ON]),
    "float": (MAGENTA, ["--type", "float", *ON]),
}


def trace(app, arguments):
    with tempfile.TemporaryDirectory() as d:
        path = Path(d) / "trace.csv"
        run = subprocess.run([app, *arguments, "--trace", path], capture_output=True, text=True,
                             env={**os.environ, "MTL5_NUM_THREADS": "1"})
        if run.returncode not in (0, 3):   # 3: stopped above the tolerance
            sys.exit(run.stderr)
        return np.genfromtxt(path, delimiter=",", names=True)


def axes(ax, title, xlabel):
    ax.set_yscale("log")
    ax.set_title(title, loc="left", fontsize=11, color=INK, weight="bold")
    ax.set_xlabel(xlabel, fontsize=10, color=MUTED)
    ax.grid(True, which="major", color=GRID, linewidth=0.8)
    ax.minorticks_off()
    ax.tick_params(colors=MUTED, length=0, labelsize=9)
    for side, spine in ax.spines.items():
        spine.set_visible(side == "bottom")
        spine.set_color(AXIS)


def solvers(runs, target):
    fig, ax = plt.subplots(figsize=(9, 4.6))
    axes(ax, "Relative error in the temperature", "iteration (logarithmic)")
    ax.set_xscale("log")
    ax.minorticks_off()
    for name, (color, _) in SOLVERS.items():
        t = runs[name]
        ax.plot(t["iteration"][1:], t["forward_error"][1:], color=color, linewidth=2, label=name,
                linestyle=(0, (4, 2)) if name == "steepest descent" else "-")
    ax.legend(frameon=False, fontsize=10, labelcolor=INK, loc="lower left")
    for name, dx, ha in (("CG", -6, "right"), ("SOR, ω = 1.95", 6, "left"), ("Gauss-Seidel", -6, "right"), ("Jacobi", 6, "left")):
        t = runs[name]
        ax.annotate(f"{int(t['iteration'][-1]):,}", (t["iteration"][-1], t["forward_error"][-1]), (dx, 0),
                    textcoords="offset points", ha=ha, va="center", fontsize=9, color=INK)
    ax.set_xlim(1, 3e5)
    fig.tight_layout()
    fig.savefig(target / "heat_sink_2d_solvers.png", dpi=130)
    plt.close(fig)


def precision(runs, target):
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.6), sharey=True)
    axes(left, "Relative error in the temperature", "iteration")
    axes(right, "Relative residual: true, and (dashed) as CG updates it", "iteration")
    for name, (color, _) in TYPES.items():
        t = runs[name]
        left.plot(t["iteration"], t["forward_error"], color=color, linewidth=2, label=name)
        right.plot(t["iteration"], t["true_residual"], color=color, linewidth=2)
        right.plot(t["iteration"], t["solver_residual"], color=color, linewidth=1.1, linestyle=(0, (3, 2)))
        for ax, column in ((left, "forward_error"), (right, "true_residual")):
            ax.annotate(name, (800, t[column][-1]), (6, {"float": 4, "posit<32,2>": -4}.get(name, 0)),
                        textcoords="offset points", va="center", fontsize=9, color=INK)
    left.legend(frameon=False, fontsize=10, labelcolor=INK, loc="lower left")
    for ax in (left, right):
        ax.set_xlim(0, 990)
        ax.set_xticks(range(0, 801, 200))
    left.set_ylim(1e-15, 10)
    fig.tight_layout()
    fig.savefig(target / "heat_sink_2d_precision.png", dpi=130)
    plt.close(fig)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    app, target = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
    target.mkdir(parents=True, exist_ok=True)
    lines = {**SOLVERS, **TYPES}
    with ThreadPoolExecutor(max_workers=min(4, os.cpu_count() or 1)) as pool:
        runs = dict(zip(lines, pool.map(lambda line: trace(app, line[1]), lines.values())))
    solvers(runs, target)
    precision(runs, target)


if __name__ == "__main__":
    main()
