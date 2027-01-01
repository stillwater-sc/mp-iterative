#!/usr/bin/env python3
"""Animate a solver on an application, iteration by iteration, in two arithmetics.

    scripts/animate_iterates.py build/ docs/img/applications/ [heat_sink_2d] [double_glazing_2d] [reservoir_3d]

Writes <application>_iterates.mp4 and one of its frames as the still, <application>_iterates.png.
Each frame shows the solution, where it is still wrong, and the error so far.
About two minutes for all on 20 hardware threads. Needs the applications built,
numpy, matplotlib and ffmpeg with libx264.
"""
import csv
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from functools import partial
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LinearSegmentedColormap, LogNorm, Normalize, PowerNorm
from mpl_toolkits.mplot3d.art3d import Line3DCollection, Poly3DCollection

BLUE, ORANGE = "#257de0", "#f47230"
INK, MUTED, GRID = "#191919", "#666666", "#e7e7e7"
RAMP = LinearSegmentedColormap.from_list("blue", ["#cce3fd", "#6aabf1", "#257de0", "#0e3d7e"])
ERROR = LinearSegmentedColormap.from_list("error", ["#ffffff", "#fbd3bd", "#f47230", "#6b2408"])
RATE = 12                                   # frames per second
LOW = 1e-10                                 # of the error field, relative to the largest value
PRESSURE = LinearSegmentedColormap.from_list("pressure", ["#f4f9ff", "#b5d5fa", "#6aabf1", "#257de0", "#0e3d7e"])


@dataclass(frozen=True)
class Film:
    title: str
    runs: dict                              # what a run is called: its options
    last: int                               # iteration
    each: int                               # so many iterations get a frame each,
    step: int                               # and of the rest every so many
    poster: int                             # the iteration of the still
    azimuth: float
    cycle: int = 0                          # of a restarted solver
    lowest: float = 1e-15                   # of the error curve
    legend: str = "lower left"
    tolerance: float = 0                    # in 3D: marked on the residual
    shale: int = 0                          # in 3D: the layer to point out

    def shown(self):
        return [*range(self.each), *range(self.each, self.last + 1, self.step)]


FILMS = {
    "heat_sink_2d": Film("CG on the heat sink", {t: ["--type", t, "--rtol", "1e-14", "--max-iterations", "421"] for t in ("double", "float")},
                         last=420, each=100, step=2, poster=240, azimuth=-125),
    "double_glazing_2d": Film("GMRES(30) on the double glazing problem",
                              {f"ILU(0) in {t}": ["--precond-type", t, "--max-iterations", "600", "--samples", "600"]
                               for t in ("double", "posit<8,2>")},
                              last=600, each=90, step=3, poster=180, azimuth=-125, cycle=30, lowest=1e-16, legend="upper right"),
    "reservoir_3d": Film("CG with IC(0) on the reservoir, its shale closed",
                         {t: ["--shale", "closed", "--wells", "upper", "--type", t, "--rtol", "1e-14", "--max-iterations", "261"]
                          for t in ("double", "posit<32,2>")},
                         last=260, each=160, step=2, poster=94, azimuth=-120, lowest=1e-14, tolerance=1e-8, shale=8),
}


def iterates(app, film, name):
    """Iterates 0 to film.last, relative to the largest value of the reference, the reference, and in 3D the residuals."""
    with tempfile.TemporaryDirectory() as d:
        path, trace = Path(d) / "iterates.csv", Path(d) / "trace.csv"
        done = subprocess.run([app, *film.runs[name], "--iterates", path, *(["--trace", trace] if film.shale else [])],
                              capture_output=True, text=True, env={**os.environ, "MTL5_NUM_THREADS": "1"})
        if done.returncode not in (0, 3):   # 3: stopped above the tolerance
            sys.exit(done.stderr)
        rows = np.loadtxt(path, delimiter=",")
        residual = None
        if film.shale:
            with open(trace) as f:
                residual = [float(row["true_residual"]) for row in csv.DictReader(f)][:film.last + 1]
            residual += residual[-1:] * (film.last + 1 - len(residual))
    if list(rows[:, 0]) != list(range(-1, len(rows) - 1)):
        sys.exit(f"{name}: iterates out of order")
    fields = rows[1:film.last + 2, 1:]
    if len(fields) <= film.last:            # converged before: it stays there
        fields = np.concatenate([fields, np.repeat(fields[-1:], film.last + 1 - len(fields), 0)])
    d = 3 if film.shale else 2
    shape = (round(fields.shape[1] ** (1 / d)),) * d
    peak = rows[0, 1:].max()
    return fields.reshape(-1, *shape) / peak, rows[0, 1:].reshape(shape) / peak, residual


def curves(ax, film, k, lines):
    for (name, y), color in zip(lines.items(), (BLUE, ORANGE)):
        ax.plot(np.arange(k + 1), y[:k + 1], color=color, linewidth=2, linestyle="-" if color == BLUE else (0, (4, 2)), label=name)
        ax.plot(k, y[k], "o", color=color, markersize=8, markeredgecolor="white")
    ax.set(yscale="log", xlim=(0, film.last + 8), ylim=(film.lowest, 3))
    ax.grid(True, which="major", color=GRID, linewidth=0.8)
    ax.minorticks_off()
    ax.tick_params(colors=MUTED, length=0, labelsize=9)
    for side, spine in ax.spines.items():
        spine.set_visible(side == "bottom")
        spine.set_color("#c2c2c2")


def errors(film, runs, reference):
    return {name: np.linalg.norm((x - reference).reshape(film.last + 1, -1), axis=1) / np.linalg.norm(reference) for name, x in runs.items()}


def draw(folder, film, runs, reference, residuals, job):
    number, k = job
    m = reference.shape[0]
    fig = plt.figure(figsize=(12.8, 7.2), facecolor="white")
    fig.text(0.025, 0.945, film.title, fontsize=17, color=INK, weight="bold")
    fig.text(0.975, 0.945, f"iteration {k}", fontsize=17, color=INK, weight="bold", ha="right")
    for x, text in ((0.20, "temperature"), (0.505, "error in each cell, relative to the hottest")):
        fig.text(x, 0.885, text, fontsize=12, color=MUTED, ha="center")
    y, x = np.mgrid[0:1:m * 1j, 0:1:m * 1j]
    for row, name in enumerate(runs):
        bottom = 0.475 - 0.41 * row
        fig.text(0.025, bottom + 0.2, name, fontsize=14, color=INK, weight="bold", rotation=90, va="center")
        ax = fig.add_axes([0.05, bottom - 0.02, 0.30, 0.43], projection="3d")
        v = np.clip(runs[name][k], 0, 1.15)
        ax.plot_surface(x, y, v, facecolors=RAMP(Normalize(0, 1)(v)), rcount=m, ccount=m, linewidth=0, shade=True)
        ax.set(xticks=[], yticks=[], zticks=[], zlim=(0, 1))
        ax.view_init(35, film.azimuth)
        ax.patch.set_visible(False)         # or it hides a corner of the plot above
        for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
            axis.pane.set_facecolor("#f7f7f7")
            axis.pane.set_edgecolor("#d9d9d9")
            axis.line.set_color("#d9d9d9")
        ax = fig.add_axes([0.395, bottom, 0.22, 0.39])
        image = ax.imshow(np.maximum(np.abs(runs[name][k] - reference), LOW), origin="lower", extent=(0, 1, 0, 1),
                          cmap=ERROR, norm=LogNorm(LOW, 1), interpolation="nearest")
        ax.set(xticks=[], yticks=[])
        for spine in ax.spines.values():
            spine.set_color("#c2c2c2")
    bar = fig.colorbar(image, cax=fig.add_axes([0.405, 0.045, 0.2, 0.013]), orientation="horizontal", ticks=[1e-10, 1e-5, 1])
    bar.ax.tick_params(labelsize=9, colors=MUTED, length=0)
    bar.outline.set_visible(False)

    ax = fig.add_axes([0.70, 0.12, 0.275, 0.72])
    fig.text(0.665, 0.885, "error of the whole field, against iteration", fontsize=12, color=MUTED)
    curves(ax, film, k, errors(film, runs, reference))
    if film.cycle:
        ax.set_xticks(range(0, film.last + 1, film.cycle), minor=True)
        ax.grid(True, axis="x", which="minor", color=GRID, linewidth=0.8)
        ax.set_xlabel(f"a line at every restart, {film.cycle} iterations apart", fontsize=9, color=MUTED)
    ax.legend(frameon=False, fontsize=11, labelcolor=INK, loc=film.legend)
    fig.savefig(folder / f"{number:04}.png", dpi=100)
    plt.close(fig)


def cut_open(m):
    """What shows of an m^3 block without the quarter in front of the well in the middle: the cells, and the corners of their faces."""
    c, quads = m // 2, []
    removed = lambda x, y: x <= c and y < c
    for i in range(m):
        for j in range(m):
            if not removed(i, j):           # the top
                quads.append(((0, j, i), [(i, j, 0), (i + 1, j, 0), (i + 1, j + 1, 0), (i, j + 1, 0)]))
            x, y = (c + 1 if i < c else 0), (c if i <= c else 0)   # the first cells left of a row and of a column; j is the layer
            quads.append(((j, i, x), [(x, i, j), (x, i + 1, j), (x, i + 1, j + 1), (x, i, j + 1)]))
            quads.append(((j, y, i), [(i, y, j), (i + 1, y, j), (i + 1, y, j + 1), (i, y, j + 1)]))
    cells, corners = zip(*quads)
    return tuple(np.array(cells).T), np.array(corners, float)


def block(fig, place, film, colors, corners):
    m = corners.max()
    ax = fig.add_axes(place, projection="3d")
    # Shaded by the direction a face looks in. Edges in the color of the face, or the background shines through.
    across = np.ptp(corners, axis=1)
    shade = np.where(across[:, 2] == 0, 1.0, np.where(across[:, 0] == 0, 0.93, 0.86))
    colors = np.c_[colors[:, :3] * shade[:, None], np.ones(len(colors))]
    ax.add_collection3d(Poly3DCollection(corners, facecolors=colors, edgecolors=colors, linewidths=0.4))
    c = m // 2
    path = [(0, m), (0, c), (c + 1, c), (c + 1, 0), (m, 0)]
    ax.add_collection3d(Line3DCollection([[(x, y, z) for x, y in path] for z in (film.shale, film.shale + 1)], colors=INK, linewidths=0.9, zorder=10))
    around = [*path, (m, m), (0, m)]        # of the top, which fades to white
    ax.add_collection3d(Line3DCollection([[(x, y, 0) for x, y in around]], colors="#c2c2c2", linewidths=0.7, zorder=9))
    ax.text(0, m + 0.6, film.shale + 0.5, "shale ", fontsize=9, color=INK, ha="right", va="center")
    ax.set(xlim=(0, m), ylim=(0, m), zlim=(m, 0))
    ax.set_box_aspect((1, 1, 0.9), zoom=1.02)
    ax.view_init(28, film.azimuth)
    ax.computed_zorder = False
    ax.set_axis_off()
    return ax


def draw_block(folder, film, runs, reference, residuals, job):
    number, k = job
    cells, corners = cut_open(reference.shape[0])
    fig = plt.figure(figsize=(12.8, 7.2), facecolor="white")
    fig.text(0.025, 0.945, film.title, fontsize=17, color=INK, weight="bold")
    fig.text(0.975, 0.945, f"iteration {k}", fontsize=17, color=INK, weight="bold", ha="right")
    for x, text in ((0.20, "pressure, cut open at the injector"), (0.50, "error in each cell, injector = 1")):
        fig.text(x, 0.885, text, fontsize=12, color=MUTED, ha="center")
    pressure, error = PowerNorm(0.5, 0, 1, clip=True), LogNorm(LOW, 1, clip=True)
    for row, name in enumerate(runs):
        bottom = 0.475 - 0.395 * row
        fig.text(0.025, bottom + 0.2, name, fontsize=14, color=INK, weight="bold", rotation=90, va="center")
        block(fig, [0.055, bottom, 0.29, 0.40], film, PRESSURE(pressure(np.maximum(runs[name][k][cells], 0))), corners)
        block(fig, [0.355, bottom, 0.29, 0.40], film, ERROR(error(np.maximum(np.abs(runs[name][k] - reference)[cells], LOW))), corners)
    for x, norm, ramp, ticks in ((0.1, pressure, PRESSURE, [0, 0.1, 0.25, 0.5, 1]), (0.40, error, ERROR, [1e-10, 1e-5, 1])):
        bar = fig.colorbar(ScalarMappable(norm, ramp), cax=fig.add_axes([x, 0.045, 0.2, 0.013]), orientation="horizontal", ticks=ticks)
        bar.ax.minorticks_off()
        bar.ax.tick_params(labelsize=9, colors=MUTED, length=0)
        bar.outline.set_visible(False)
    bar = fig.axes[-2]
    bar.set_xticks([0, 0.1, 0.25, 0.5, 1], ["0", "0.1", "0.25", "0.5", "1"])

    fig.text(0.68, 0.885, "residual, against iteration", fontsize=12, color=MUTED)
    ax = fig.add_axes([0.71, 0.52, 0.265, 0.345])
    curves(ax, film, k, residuals)
    ax.axhline(film.tolerance, color=MUTED, linewidth=1)
    first, line = next(iter(residuals.items()))
    stop = next(i for i, r in enumerate(line) if r < film.tolerance)
    if k >= stop:
        ax.axvline(stop, color=MUTED, linewidth=1)
        ax.text(stop + 5, 0.3, f"{first} passes $10^{{{np.log10(film.tolerance):.0f}}}$\nat iteration {stop}", fontsize=10, color=INK, va="center")
    fig.text(0.68, 0.455, "error of the whole field", fontsize=12, color=MUTED)
    ax = fig.add_axes([0.71, 0.075, 0.265, 0.36])
    curves(ax, film, k, errors(film, runs, reference))
    if k >= stop:
        ax.axvline(stop, color=MUTED, linewidth=1)
    ax.legend(frameon=False, fontsize=9, labelcolor=INK, loc=film.legend, handlelength=1.4, borderaxespad=0.2)
    fig.savefig(folder / f"{number:04}.png", dpi=100)
    plt.close(fig)


def animate(name, film, build, target, pool):
    app = build / "applications/krylov" / name / name
    found = {run: iterates(app, film, run) for run in film.runs}
    runs, residuals = {run: f[0] for run, f in found.items()}, {run: f[2] for run, f in found.items()}
    reference = next(iter(found.values()))[1]
    with tempfile.TemporaryDirectory() as d:
        folder = Path(d)
        list(pool.map(partial(draw_block if film.shale else draw, folder, film, runs, reference, residuals), enumerate(film.shown()), chunksize=8))
        # The last frame stays for two seconds. yuv420p and faststart: plays in every browser, before it is all there.
        subprocess.run(["ffmpeg", "-loglevel", "error", "-y", "-framerate", str(RATE), "-i", folder / "%04d.png",
                        "-vf", "tpad=stop_mode=clone:stop_duration=2", "-c:v", "libx264", "-preset", "slow", "-crf", "26",
                        "-pix_fmt", "yuv420p", "-movflags", "+faststart", target / f"{name}_iterates.mp4"], check=True)
        (target / f"{name}_iterates.png").write_bytes((folder / f"{film.shown().index(film.poster):04}.png").read_bytes())


def main():
    names = sys.argv[3:] or list(FILMS)
    if len(sys.argv) < 3 or not set(names) <= set(FILMS):
        sys.exit(__doc__)
    build, target = Path(sys.argv[1]).resolve(), Path(sys.argv[2])
    target.mkdir(parents=True, exist_ok=True)
    # Half the hardware threads, so that the machine stays usable.
    with ProcessPoolExecutor(max(1, (os.cpu_count() or 2) // 2)) as pool:
        for name in names:
            animate(name, FILMS[name], build, target, pool)


if __name__ == "__main__":
    main()
