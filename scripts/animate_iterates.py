#!/usr/bin/env python3
"""Animate a solver on a 2D application, iteration by iteration, in two arithmetics.

    scripts/animate_iterates.py build/ docs/img/applications/ [heat_sink_2d] [double_glazing_2d]

Writes <application>_iterates.mp4 and one of its frames as the still, <application>_iterates.png.
Each frame shows the temperature, where it is still wrong, and the error so far.
About a minute for both on 20 hardware threads. Needs the applications built,
numpy, matplotlib and ffmpeg with libx264.
"""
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
from matplotlib.colors import LinearSegmentedColormap, LogNorm, Normalize

BLUE, ORANGE = "#257de0", "#f47230"
INK, MUTED, GRID = "#191919", "#666666", "#e7e7e7"
RAMP = LinearSegmentedColormap.from_list("blue", ["#cce3fd", "#6aabf1", "#257de0", "#0e3d7e"])
ERROR = LinearSegmentedColormap.from_list("error", ["#ffffff", "#fbd3bd", "#f47230", "#6b2408"])
RATE = 12                                   # frames per second
LOW = 1e-10                                 # of the error field, relative to the hottest cell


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

    def shown(self):
        return [*range(self.each), *range(self.each, self.last + 1, self.step)]


FILMS = {
    "heat_sink_2d": Film("CG on the heat sink", {t: ["--type", t, "--rtol", "1e-14", "--max-iterations", "421"] for t in ("double", "float")},
                         last=420, each=100, step=2, poster=240, azimuth=-125),
    "double_glazing_2d": Film("GMRES(30) on the double glazing problem",
                              {f"ILU(0) in {t}": ["--precond-type", t, "--max-iterations", "600", "--samples", "600"]
                               for t in ("double", "posit<8,2>")},
                              last=600, each=90, step=3, poster=180, azimuth=-125, cycle=30, lowest=1e-16, legend="upper right"),
}


def iterates(app, film, name):
    """Iterates 0 to film.last, relative to the hottest cell of the reference, and the reference."""
    with tempfile.TemporaryDirectory() as d:
        path = Path(d) / "iterates.csv"
        done = subprocess.run([app, *film.runs[name], "--iterates", path],
                              capture_output=True, text=True, env={**os.environ, "MTL5_NUM_THREADS": "1"})
        if done.returncode not in (0, 3):   # 3: stopped above the tolerance
            sys.exit(done.stderr)
        rows = np.loadtxt(path, delimiter=",")
    if list(rows[:, 0]) != list(range(-1, len(rows) - 1)):
        sys.exit(f"{name}: iterates out of order")
    fields = rows[1:film.last + 2, 1:]
    if len(fields) <= film.last:            # converged before: it stays there
        fields = np.concatenate([fields, np.repeat(fields[-1:], film.last + 1 - len(fields), 0)])
    m = round(fields.shape[1] ** 0.5)
    peak = rows[0, 1:].max()
    return fields.reshape(-1, m, m) / peak, rows[0, 1:].reshape(m, m) / peak


def draw(folder, film, runs, reference, job):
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
    for name, color in zip(runs, (BLUE, ORANGE)):
        e = np.linalg.norm((runs[name] - reference).reshape(film.last + 1, -1), axis=1) / np.linalg.norm(reference)
        ax.plot(np.arange(k + 1), e[:k + 1], color=color, linewidth=2, linestyle="-" if color == BLUE else (0, (4, 2)), label=name)
        ax.plot(k, e[k], "o", color=color, markersize=8, markeredgecolor="white")
    ax.set(yscale="log", xlim=(0, film.last + 8), ylim=(film.lowest, 3))
    ax.grid(True, which="major", color=GRID, linewidth=0.8)
    ax.minorticks_off()
    if film.cycle:
        ax.set_xticks(range(0, film.last + 1, film.cycle), minor=True)
        ax.grid(True, axis="x", which="minor", color=GRID, linewidth=0.8)
        ax.set_xlabel(f"a line at every restart, {film.cycle} iterations apart", fontsize=9, color=MUTED)
    ax.tick_params(colors=MUTED, length=0, labelsize=9)
    for side, spine in ax.spines.items():
        spine.set_visible(side == "bottom")
        spine.set_color("#c2c2c2")
    ax.legend(frameon=False, fontsize=11, labelcolor=INK, loc=film.legend)
    fig.savefig(folder / f"{number:04}.png", dpi=100)
    plt.close(fig)


def animate(name, film, build, target, pool):
    app = build / "applications/krylov" / name / name
    found = {run: iterates(app, film, run) for run in film.runs}
    runs, reference = {run: f for run, (f, _) in found.items()}, next(iter(found.values()))[1]
    with tempfile.TemporaryDirectory() as d:
        folder = Path(d)
        list(pool.map(partial(draw, folder, film, runs, reference), enumerate(film.shown()), chunksize=8))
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
