#!/usr/bin/env python3
"""Draw how each Krylov application's error falls, iteration by iteration.

    scripts/plot_convergence.py build/ docs/img/applications/ [problem ...]

Without a problem all ten, about ten minutes on eight cores: IDR(s) and GMRES do not
show their iterate, so each of their points is a solve of its own. Needs a build with
MPITERATIVE_BUILD_BENCHMARKS=ON, numpy and matplotlib. Writes, for

    heat_sink_2d   heat_sink_2d_solvers.png (CG and the methods it replaced, in double)
                   and heat_sink_2d_precision.png, from the application's --trace;
                   heat_sink_2d_ic0.png, from its --study precond
    the others     <problem>_convergence.png, from application_convergence

Except for the first, the graphs show the leading solver in five number types,
run on to the end of their precision.
"""
import csv
import io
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


# solver, and whether each point is a solve of its own
SOLVER = {
    "double_glazing_2d": ("GMRES(30) + ILU(0)", True),
    "reservoir_3d": ("CG + IC(0)", False),
    "elasticity_3d": ("CG + Jacobi", False),
    "pressure_projection_3d": ("CG", False),
    "stokes_3d": ("MINRES + block diagonal", False),
    "helmholtz_3d": ("IDR(4)", True),
    "semiconductor_3d": ("BiCGSTAB + ILU(0)", True),
    "quantum_orbital_3d": ("MINRES", False),
    "tomography_3d": ("CG on the normal equations", False),
}


def run(command, path=None):
    """The CSV that command writes to stdout, or to `path`."""
    done = subprocess.run(command, capture_output=True, text=True, env={**os.environ, "MTL5_NUM_THREADS": "1"})
    if done.returncode not in ((0,) if path is None else (0, 3)):   # 3: --trace, stopped above the tolerance
        raise RuntimeError(done.stderr)
    return np.genfromtxt(path or io.StringIO(done.stdout), delimiter=",", names=True)


def trace(app, arguments):
    with tempfile.TemporaryDirectory() as d:
        path = Path(d) / "trace.csv"
        return run([app, *arguments, "--trace", path], path)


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


def spread(values, gap):
    """Heights for labels at `values`, in decades, at least `gap` apart."""
    order = np.argsort(values)
    placed = np.array(values, float)
    for _ in range(100):
        for low, high in zip(order, order[1:]):
            overlap = gap - (placed[high] - placed[low])
            if overlap > 1e-9:
                placed[low] -= overlap / 2
                placed[high] += overlap / 2
    return placed


def drawable(t, column):
    """The samples of `column` that a logarithmic axis can show: finite and positive."""
    return t[np.isfinite(t[column]) & (t[column] > 0)]


def precision(runs, path, solver, error="forward_error", what="Relative error in the solution"):
    """Error on the left, residual on the right, for the types in `runs`."""
    fig, panels = plt.subplots(1, 2, figsize=(11, 4.6), sharey=True)
    axes(panels[0], what, f"iteration of {solver}")
    axes(panels[1], "Relative residual: true, and (dashed) the solver's own", f"iteration of {solver}")
    end = max(t["iteration"][-1] for t in runs.values())
    # Not the solver's own residual: it keeps falling, to 1e-30, after the true one has stopped.
    shown = np.concatenate([drawable(t, c)[c] for t in runs.values() for c in (error, "true_residual")])
    lowest, highest = shown.min(), shown.max()
    low, high = np.floor(np.log10(lowest)) - 0.5, np.ceil(np.log10(highest)) + 0.5
    for name, (color, _) in TYPES.items():
        t = runs[name]
        panels[0].plot(t["iteration"], t[error], color=color, linewidth=2, label=name)
        panels[1].plot(t["iteration"], t["true_residual"], color=color, linewidth=2)
        panels[1].plot(t["iteration"], t["solver_residual"], color=color, linewidth=1.1, linestyle=(0, (3, 2)))
    for ax, column in zip(panels, (error, "true_residual")):
        # A run can end on zero or NaN: its label belongs to the last point that is drawn.
        ends = {name: drawable(runs[name], column)[-1] for name in TYPES if drawable(runs[name], column).size}
        places = spread([np.log10(t[column]) for t in ends.values()], (high - low) / 22)
        for (name, t), place in zip(ends.items(), places):
            ax.annotate(name, (t["iteration"], t[column]), (end * 1.02, 10**place), textcoords="data",
                        va="center", fontsize=9, color=INK)
        ax.set_xlim(0, end * 1.24)
        ax.set_xticks([k for k in ax.get_xticks() if 0 <= k <= end])
        ax.set_ylim(10**low, 10**high)
    panels[0].legend(frameon=False, fontsize=10, labelcolor=INK, loc="lower left")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


# The posits of the study, by their bits: one line per role of IC(0).
POSITS = ["posit<4,0>", "posit<5,1>", "posit<6,1>", "posit<8,1>", "posit<12,2>", "posit<16,2>", "posit<20,2>", "posit<24,2>"]


def ic0_bits(app, path):
    """Iterations against the bits of the stored factor, and of the arithmetic that applies it."""
    study = [app, "--study", "precond", "--ic0-scaled", "yes"]

    def rows(role):
        done = [subprocess.run([*study, "--ic0-store", s, "--ic0-work", w], capture_output=True, text=True, check=True,
                               env={**os.environ, "MTL5_NUM_THREADS": "1"}).stdout
                for s, w in ((t, "double") if role == "store" else ("double", t) for t in POSITS)]
        return [list(csv.DictReader(io.StringIO(text))) for text in done]

    with ThreadPoolExecutor(max_workers=2) as pool:
        store, work = pool.map(rows, ("store", "work"))
    jacobi, ic0 = (int(store[0][k]["iterations"]) for k in (0, 1))
    fig, ax = plt.subplots(figsize=(9, 4.4))
    axes(ax, "CG iterations to 1e-8", "bits (the other role in double)")
    ax.set_yscale("linear")
    ax.minorticks_off()
    for height, label, dy in ((jacobi, f"diagonal preconditioner: {jacobi}", 5), (ic0, f"IC(0) in double: {ic0}", -14)):
        ax.axhline(height, color=MUTED, linewidth=1, linestyle=(0, (4, 3)))
        ax.annotate(label, (24, height), (0, dy), textcoords="offset points", ha="right", fontsize=9, color=INK)
    for runs, color, label in ((work, ORANGE, "applying the factor"), (store, BLUE, "storing the factor")):
        points = [(int(t.split("<")[1].split(",")[0]), int(r[-1]["iterations"])) for t, r in zip(POSITS, runs) if r[-1]["iterations"] != "no"]
        ax.plot(*zip(*points), color=color, linewidth=2, marker="o", markersize=7, markeredgecolor="white", label=label)
    ax.set_ylim(0, 1.15 * jacobi)
    ax.set_xticks([4, 5, 6, 8, 12, 16, 20, 24])
    ax.legend(frameon=False, fontsize=10, labelcolor=INK, loc="center right")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


def heat_sink(build, target):
    app = build / "applications/krylov/heat_sink_2d/heat_sink_2d"
    lines = {**SOLVERS, **TYPES}
    with ThreadPoolExecutor(max_workers=min(4, os.cpu_count() or 1)) as pool:
        runs = dict(zip(lines, pool.map(lambda line: trace(app, line[1]), lines.values())))
    solvers(runs, target)
    precision({name: runs[name] for name in TYPES}, target / "heat_sink_2d_precision.png", "CG + Jacobi", what="Relative error in the temperature")
    ic0_bits(app, target / "heat_sink_2d_ic0.png")


def application(build, target, problem):
    tool = build / "benchmarks/krylov/application_convergence"
    # Half the hardware threads, so that the machine stays usable.
    cores = max(1, (os.cpu_count() or 2) // 2)
    solver, resolves = SOLVER[problem]
    with ThreadPoolExecutor(max_workers=1 if resolves else cores) as pool:
        runs = dict(zip(TYPES, pool.map(lambda name: run([tool, problem, name, "1", str(cores if resolves else 1)]), TYPES)))
    if problem == "semiconductor_3d":   # densities over twelve decades
        precision(runs, target / f"{problem}_convergence.png", solver, "componentwise_error", "Largest relative error of any density")
    else:
        precision(runs, target / f"{problem}_convergence.png", solver)


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    build, target = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
    target.mkdir(parents=True, exist_ok=True)
    problems = sys.argv[3:] or ["heat_sink_2d", *SOLVER]
    for problem in problems:
        if problem == "heat_sink_2d":
            heat_sink(build, target)
        elif problem in SOLVER:
            application(build, target, problem)
        else:
            sys.exit(f"unknown problem: {problem}")
        print(problem, flush=True)


if __name__ == "__main__":
    main()
