#!/usr/bin/env python3
"""Animate CG on the heat sink, in double and in float, iteration by iteration.

    scripts/animate_heat_sink.py build/ docs/img/applications/

Writes heat_sink_2d_iterates.mp4 and one of its frames as the still, heat_sink_2d_iterates.png.
Each frame shows the temperature, where it is still wrong, and the error so far.
Seconds on eight cores. Needs the application built, numpy, matplotlib
and ffmpeg with libx264.
"""
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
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
TYPES = {"double": BLUE, "float": ORANGE}
LAST, EVERY_ONE, RATE = 420, 100, 12       # iterations, of which so many get a frame each, then every other; frames per second
POSTER = 240
LOW = 1e-10                                 # of the error field, relative to the hottest cell


def iterates(app, name):
    """Iterates 0 to LAST, relative to the hottest cell of the reference, and the reference."""
    with tempfile.TemporaryDirectory() as d:
        path = Path(d) / "iterates.csv"
        done = subprocess.run([app, "--type", name, "--rtol", "1e-14", "--max-iterations", str(LAST + 1), "--iterates", path],
                              capture_output=True, text=True, env={**os.environ, "MTL5_NUM_THREADS": "1"})
        if done.returncode not in (0, 3):   # 3: stopped above the tolerance
            sys.exit(done.stderr)
        rows = np.loadtxt(path, delimiter=",")
    if list(rows[:, 0]) != list(range(-1, len(rows) - 1)):
        sys.exit(f"{name}: iterates out of order")
    fields = rows[1:LAST + 2, 1:]
    if len(fields) <= LAST:                 # converged before LAST: it stays there
        fields = np.concatenate([fields, np.repeat(fields[-1:], LAST + 1 - len(fields), 0)])
    m = round(fields.shape[1] ** 0.5)
    peak = rows[0, 1:].max()
    return fields.reshape(-1, m, m) / peak, rows[0, 1:].reshape(m, m) / peak


def draw(folder, runs, reference, job):
    number, k = job
    m = reference.shape[0]
    fig = plt.figure(figsize=(12.8, 7.2), facecolor="white")
    fig.text(0.025, 0.945, "CG on the heat sink", fontsize=17, color=INK, weight="bold")
    fig.text(0.975, 0.945, f"iteration {k}", fontsize=17, color=INK, weight="bold", ha="right")
    for x, text in ((0.20, "temperature"), (0.505, "error in each cell, relative to the hottest")):
        fig.text(x, 0.885, text, fontsize=12, color=MUTED, ha="center")
    y, x = np.mgrid[0:1:m * 1j, 0:1:m * 1j]
    for row, name in enumerate(TYPES):
        bottom = 0.475 - 0.41 * row
        fig.text(0.025, bottom + 0.2, name, fontsize=14, color=INK, weight="bold", rotation=90, va="center")
        ax = fig.add_axes([0.05, bottom - 0.02, 0.30, 0.43], projection="3d")
        v = np.clip(runs[name][k], 0, 1.15)
        ax.plot_surface(x, y, v, facecolors=RAMP(Normalize(0, 1)(v)), rcount=m, ccount=m, linewidth=0, shade=True)
        ax.set(xticks=[], yticks=[], zticks=[], zlim=(0, 1))
        ax.view_init(35, -125)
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
    for name, color in TYPES.items():
        e = np.linalg.norm((runs[name] - reference).reshape(LAST + 1, -1), axis=1) / np.linalg.norm(reference)
        ax.plot(np.arange(k + 1), e[:k + 1], color=color, linewidth=2, linestyle="-" if name == "double" else (0, (4, 2)), label=name)
        ax.plot(k, e[k], "o", color=color, markersize=8, markeredgecolor="white")
    ax.set(yscale="log", xlim=(0, LAST + 8), ylim=(1e-15, 3))
    ax.grid(True, which="major", color=GRID, linewidth=0.8)
    ax.minorticks_off()
    ax.tick_params(colors=MUTED, length=0, labelsize=9)
    for side, spine in ax.spines.items():
        spine.set_visible(side == "bottom")
        spine.set_color("#c2c2c2")
    ax.legend(frameon=False, fontsize=11, labelcolor=INK, loc="lower left")
    fig.savefig(folder / f"{number:04}.png", dpi=100)
    plt.close(fig)


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    app, target = Path(sys.argv[1]).resolve() / "applications/krylov/heat_sink_2d/heat_sink_2d", Path(sys.argv[2])
    target.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor() as pool:
        found = dict(zip(TYPES, pool.map(partial(iterates, app), TYPES)))
    runs, reference = {name: f for name, (f, _) in found.items()}, found["double"][1]
    shown = [*range(EVERY_ONE), *range(EVERY_ONE, LAST + 1, 2)]
    # Half the hardware threads, so that the machine stays usable.
    with tempfile.TemporaryDirectory() as d, ProcessPoolExecutor(max(1, (os.cpu_count() or 2) // 2)) as pool:
        folder = Path(d)
        list(pool.map(partial(draw, folder, runs, reference), enumerate(shown), chunksize=8))
        # The last frame stays for two seconds. yuv420p and faststart: plays in every browser, before it is all there.
        subprocess.run(["ffmpeg", "-loglevel", "error", "-y", "-framerate", str(RATE), "-i", folder / "%04d.png",
                        "-vf", "tpad=stop_mode=clone:stop_duration=2", "-c:v", "libx264", "-preset", "slow", "-crf", "26",
                        "-pix_fmt", "yuv420p", "-movflags", "+faststart", target / "heat_sink_2d_iterates.mp4"], check=True)
        (target / "heat_sink_2d_iterates.png").write_bytes((folder / f"{shown.index(POSTER):04}.png").read_bytes())


if __name__ == "__main__":
    main()
