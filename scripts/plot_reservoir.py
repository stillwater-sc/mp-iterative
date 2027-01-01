#!/usr/bin/env python3
"""Draw what a small residual hides in the reservoir, and the precision IC(0) needs there.

    scripts/plot_reservoir.py build/ docs/img/applications/

Runs reservoir_3d with the barrier closed and the wells ending above it, and writes
reservoir_3d_hidden.png. Then runs --study precond, under a minute, and writes
reservoir_3d_ic0.png. Needs numpy and matplotlib.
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
import numpy as np

INK, MUTED = "#191919", "#666666"
COLORS = ["#2a78d6", "#008300", "#e87ba4", "#eda100"]
BITS = (8, 12, 16, 20, 24)
PARTS = {"stored": "stored", "factored": "computed", "applied": "applied", "all": "all three"}


def run(app, *arguments):
    return subprocess.run([app, *arguments], capture_output=True, text=True, check=True, env={**os.environ, "MTL5_NUM_THREADS": "1"}).stdout


def axes(ax, title, xlabel):
    ax.set_title(title, loc="left", fontsize=11, color=INK)
    ax.set_xlabel(xlabel, color=INK)
    ax.grid(axis="y", color="#e5e5e5", linewidth=0.8)
    ax.tick_params(length=0, colors=INK)
    ax.set_axisbelow(True)
    ax.spines[["top", "right", "left"]].set_visible(False)


def hidden(app, out):
    with tempfile.TemporaryDirectory() as d:
        run(app, "--shale", "closed", "--wells", "upper", "--rtol", "1e-11", "--trace", f"{d}/trace.csv", "--iterates", f"{d}/iterates.csv")
        fields = np.loadtxt(f"{d}/iterates.csv", delimiter=",")
        with open(f"{d}/trace.csv") as f:
            residual = [float(row["true_residual"]) for row in csv.DictReader(f)]
    reference, x = fields[0, 1:], fields[1:, 1:]
    half = len(reference) // 2   # the barrier is the first layer of the lower half

    def error(part):
        return np.linalg.norm(x[:, part] - reference[part], axis=1) / np.linalg.norm(reference[part])

    fig, ax = plt.subplots(figsize=(9, 4.6))
    lines = {"residual": (residual, "residual"), "above": (error(slice(0, half)), "error above the shale"),
             "below": (error(slice(half, None)), "error below it")}
    for (y, label), color in zip(lines.values(), COLORS):
        ax.semilogy(fields[1:, 0], y, color=color, linewidth=2, label=label)
    stop = next(i for i, r in enumerate(residual) if r < 1e-8)
    ax.axvline(stop, color=MUTED, linewidth=1, linestyle=(0, (4, 3)))
    ax.annotate(f"the residual passes 1e-8\nat iteration {stop}", (stop, 1e-11), xytext=(-8, 0), textcoords="offset points", ha="right", fontsize=9, color=MUTED)
    axes(ax, "Shale closed, wells above it: relative residual and error", "iteration of CG with IC(0)")
    ax.legend(frameon=False, fontsize=9, loc="upper right")
    fig.tight_layout()
    fig.savefig(out / "reservoir_3d_hidden.png", dpi=130)


def ic0(app, out):
    rows = {(r["type"], r["low_precision"]): r["iterations"] for r in csv.DictReader(io.StringIO(run(app, "--study", "precond"))) if r["scaled"] == "yes"}
    base = int(rows["double", "all"])
    fig, ax = plt.subplots(figsize=(9, 4.4))
    width = 0.2
    for k, ((part, label), color) in enumerate(zip(PARTS.items(), COLORS)):
        for i, n in enumerate(BITS):
            found, at = rows[f"posit<{n},2>", part], i + (k - 1.5) * width
            if found.isdigit():
                ax.bar(at, int(found), width - 0.03, color=color, label=label if n == BITS[-1] else None)
                ax.text(at, int(found) + 3, found, ha="center", fontsize=8, color=INK)
            else:
                ax.text(at, 4, "fails" if found == "no" else found, ha="center", va="bottom", rotation=90, fontsize=9, color=MUTED)
    ax.axhline(base, color=MUTED, linewidth=1, linestyle=(0, (4, 3)))
    ax.annotate(f"all in double: {base}", (len(BITS) - 0.55, base), xytext=(4, 0), textcoords="offset points", va="center", fontsize=9, color=MUTED, annotation_clip=False)
    ax.set_xlim(-0.55, len(BITS) - 0.55)
    ax.set_xticks(range(len(BITS)), [f"posit<{n},2>" for n in BITS])
    axes(ax, "Iterations to 1e-8 of CG in double, with a part of IC(0) in few bits", "")
    ax.legend(title="in few bits: the factor is", frameon=False, fontsize=9, title_fontsize=9, loc="upper right", ncols=4)
    ax.set_ylim(0, 245)
    fig.tight_layout()
    fig.savefig(out / "reservoir_3d_ic0.png", dpi=130)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    app, out = Path(sys.argv[1]).resolve() / "applications/krylov/reservoir_3d/reservoir_3d", Path(sys.argv[2])
    hidden(app, out)
    ic0(app, out)


if __name__ == "__main__":
    main()
