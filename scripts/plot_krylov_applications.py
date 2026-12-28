#!/usr/bin/env python3
"""Draw how each Krylov application's solution takes shape, iteration by iteration.

    application_snapshots snapshots/
    scripts/plot_krylov_applications.py snapshots/ docs/img/applications/

One figure per snapshots/<problem>.txt: the iterate after a few iteration
counts and the reference solution, in 3D. Volumes are drawn as isosurfaces at
levels fixed for all panels, so they compare; the 2D problems and the cantilever as surfaces, the
tomogram on its mid-planes. Needs numpy, scipy and matplotlib.
"""
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, LightSource, Normalize
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from scipy.ndimage import zoom

LIGHT, MID, BLUE, DARK, RED = "#9dc8f7", "#519ced", "#257de0", "#0e3d7e", "#ec4647"
INK, MUTED = "#191919", "#666666"
RAMP = LinearSegmentedColormap.from_list("blue", ["#cce3fd", "#6aabf1", "#257de0", "#0e3d7e"])

# title, drawing, and for volumes (level, color, opacity) with what the levels are
SPEC = {
    "heat_sink_2d": ("Heat sink cross-section: temperature rise", "height"),
    "double_glazing_2d": ("Recirculating flow: temperature", "height"),
    "reservoir_3d": ("Reservoir: pressure, injector (1) to producers (0)", "volume",
                     [(0.25, LIGHT, 0.18), (0.4, BLUE, 0.35), (0.6, DARK, 0.9)], "isobars 0.25, 0.4, 0.6"),
    "elasticity_3d": ("Cantilever with soft pores: deflection, magnified", "beam"),
    "pressure_projection_3d": ("Rising plume in a closed box: pressure", "volume",
                               [(-0.3, RED, 0.45), (0.2, BLUE, 0.35)], "blue +0.2, red -0.3"),
    "stokes_3d": ("Lid-driven Stokes cavity: pressure", "volume",
                  [(-0.35, RED, 0.45), (0.35, BLUE, 0.45)], "blue +0.35, red -0.35"),
    "helmholtz_3d": ("Point source in a two-speed medium: Re(u)", "volume",
                     [(-0.02, RED, 0.35), (0.012, BLUE, 0.3)], "blue +0.012, red -0.02"),
    "semiconductor_3d": ("p-n junction: electron density", "volume",
                         [(7, LIGHT, 0.3), (11, BLUE, 0.4), (16, DARK, 0.5)], "n = 1e7, 1e11, 1e16 per cm³"),
    "quantum_orbital_3d": ("Hydrogen 2p orbital by shift and invert", "volume",
                           [(-0.3, RED, 0.55), (0.3, BLUE, 0.55)], "blue and red: ±0.3 of the peak"),
    "tomography_3d": ("Tomographic reconstruction: density on three planes", "slices"),
}


def load(path):
    lines = path.read_text().splitlines()
    nx, ny, nz, method, last, rtol = lines[0].split()
    shots = []
    if len(lines) % 2 == 0 or len(lines) < 5 or not lines[-2].startswith("-1 "):
        sys.exit(f"{path}: incomplete, run application_snapshots again")
    for head, body in zip(lines[1::2], lines[2::2]):
        k, residual, error = head.split()
        shots.append((int(k), float(residual), float(error), np.array(body.split(), float).reshape(int(nz), int(ny), int(nx))))
    return method, int(last), float(rtol), shots


def pick(shots, last):
    """Four snapshots, at about 1, 6, 20 and 50 % of the iterations, and the reference."""
    chosen = []
    for f in (0.0, 0.06, 0.2, 0.5):
        rest = [s for s in shots[:-1] if s[0] not in [c[0] for c in chosen]]
        if rest:                                            # a quick solve has fewer snapshots
            chosen.append(min(rest, key=lambda s: abs(s[0] - max(1, f * last))))
    return sorted(chosen, key=lambda s: s[0]) + [shots[-1]]


def isosurface(v, level):
    """Triangles of v = level on a unit cube, by marching tetrahedra. v is indexed [z, y, x]."""
    nz, ny, nx = v.shape
    corner = np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0], [0, 1, 1], [1, 0, 0], [1, 0, 1], [1, 1, 0], [1, 1, 1]])
    tets = [(0, 1, 3, 7), (0, 1, 5, 7), (0, 2, 3, 7), (0, 2, 6, 7), (0, 4, 5, 7), (0, 4, 6, 7)]
    k, j, i = np.meshgrid(np.arange(nz - 1), np.arange(ny - 1), np.arange(nx - 1), indexing="ij")
    base = np.stack([k, j, i], -1).reshape(-1, 1, 3)
    pts = base + corner[None]
    val = v[pts[..., 0], pts[..., 1], pts[..., 2]] - level
    out = []

    def cut(p, q, a, b):
        t = (a / (a - b))[:, None]
        return p + t * (q - p)

    for tet in tets:
        p, a = pts[:, tet].astype(float), val[:, tet]
        order = np.argsort(a, axis=1)                       # the corners below the level first
        p = np.take_along_axis(p, order[..., None], 1)
        a = np.take_along_axis(a, order, 1)
        below = (a < 0).sum(1)
        for count in (1, 2, 3):
            s = below == count
            if not s.any():
                continue
            P, A = p[s], a[s]
            c = lambda m, n: cut(P[:, m], P[:, n], A[:, m], A[:, n])
            if count == 1:
                out.append(np.stack([c(0, 1), c(0, 2), c(0, 3)], 1))
            elif count == 3:
                out.append(np.stack([c(0, 3), c(1, 3), c(2, 3)], 1))
            else:
                w, x, y, z = c(0, 2), c(0, 3), c(1, 3), c(1, 2)
                out += [np.stack([w, x, y], 1), np.stack([w, y, z], 1)]
    if not out:
        return np.empty((0, 3, 3))
    return np.concatenate(out)[..., ::-1] / (np.array([nx, ny, nz]) - 1)


def clean(ax):
    ax.set_xticks([]), ax.set_yticks([]), ax.set_zticks([])
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.pane.set_facecolor("#f7f7f7")
        axis.pane.set_edgecolor("#d9d9d9")
        axis.line.set_color("#d9d9d9")


def draw_volume(ax, v, levels):
    v = zoom(v, 2, order=1)
    for level, color, alpha in levels:
        tri = isosurface(v, level)
        if len(tri):
            ax.add_collection3d(Poly3DCollection(tri, facecolors=color, alpha=alpha, shade=True,
                                                 lightsource=LightSource(225, 40), linewidths=0))
    ax.set(xlim=(0, 1), ylim=(0, 1), zlim=(0, 1))
    ax.view_init(22, -55)


def draw_slices(ax, v, low, high):
    """The three mid-planes, each at the wall behind it."""
    colors = lambda s: RAMP(Normalize(low, high)(s))
    n = v.shape[0]
    a, b = np.meshgrid(np.linspace(0, 1, n + 1), np.linspace(0, 1, n + 1))
    m = n // 2
    kw = dict(rcount=n + 1, ccount=n + 1, linewidth=0, shade=False, antialiased=False)
    ax.plot_surface(a, b, np.zeros_like(a), facecolors=colors(v[m]), **kw)
    ax.plot_surface(a, np.ones_like(a), b, facecolors=colors(v[:, m]), **kw)
    ax.plot_surface(np.zeros_like(a), a, b, facecolors=colors(v[:, :, m]), **kw)
    ax.set(xlim=(0, 1), ylim=(0, 1), zlim=(0, 1))
    ax.view_init(25, -45)


def draw_height(ax, v, low, high):
    z = np.clip(v[0], low - 0.3 * (high - low), high + 0.3 * (high - low))
    y, x = np.mgrid[0:1:z.shape[0] * 1j, 0:1:z.shape[1] * 1j]
    ax.plot_surface(x, y, z, facecolors=RAMP(Normalize(low, high)(z)), rcount=48, ccount=48, linewidth=0, shade=True)
    ax.set_zlim(low, high)
    ax.view_init(35, -125)


def draw_beam(ax, v, low):
    nz, ny, nx = v.shape
    root = np.zeros((nz, ny, 1))                            # the clamped plane is not an unknown
    w = np.concatenate([root, v], 2)
    k, j, i = np.meshgrid(np.arange(nz), np.arange(ny), np.arange(nx + 1), indexing="ij")
    x, y, z = i / nx * 3, j / (ny - 1), k / (nz - 1) + 1.2 * w / abs(low)
    norm = Normalize(0, 1)
    for s in (np.s_[-1, :, :], np.s_[:, 0, :], np.s_[:, :, -1]):
        ax.plot_surface(x[s], y[s], z[s], facecolors=RAMP(norm(np.clip(w[s] / low, 0, 1))), rcount=60, ccount=60,
                        linewidth=0.3, edgecolor="#ffffff80", shade=False)
    ax.set(xlim=(0, 3), ylim=(-1, 2), zlim=(-1.3, 1.4))
    ax.set_box_aspect((3, 3, 2.7))
    ax.view_init(18, -65)


def figure(path, target):
    title, kind, *extra = SPEC[path.stem]
    method, last, rtol, shots = load(path)
    panels = pick(shots, last)
    reference = shots[-1][3]
    fig = plt.figure(figsize=(15, 3.9), facecolor="white")
    for n, (k, residual, error, v) in enumerate(panels):
        ax = fig.add_subplot(1, 5, n + 1, projection="3d", computed_zorder=True)
        clean(ax)
        if kind == "height":
            draw_height(ax, v, reference.min(), reference.max())
        elif kind == "beam":
            draw_beam(ax, v, reference.min())
        elif kind == "slices":
            draw_slices(ax, v, 0, 1.5)
        else:
            if path.stem == "semiconductor_3d":
                v = np.log10(np.maximum(v, 1.0))
            if path.stem == "quantum_orbital_3d":
                v = v / np.abs(reference).max()
            draw_volume(ax, v, extra[0])
        head = "solution" if k < 0 else f"iteration {k}"
        note = "" if k < 0 else f"residual {residual:.0e}, error {error:.0e}"
        ax.text2D(0.5, 1.03, head, transform=ax.transAxes, ha="center", fontsize=12, color=INK, weight="bold")
        ax.text2D(0.5, 0.965, note, transform=ax.transAxes, ha="center", fontsize=9, color=MUTED)
    levels = f" ({extra[1]})" if extra else ""
    fig.text(0.012, 0.955, f"{title}{levels}", fontsize=13, color=INK, weight="bold")
    fig.text(0.988, 0.955, f"{method}, {last} iterations to {rtol:.10g} in double".replace("e-0", "e-"), fontsize=10, color=MUTED, ha="right")
    fig.subplots_adjust(left=0.005, right=0.995, bottom=0.0, top=0.84, wspace=0.02)
    fig.savefig(target / f"{path.stem}.png", dpi=80)
    plt.close(fig)


def main():
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    source, target = Path(sys.argv[1]), Path(sys.argv[2])
    target.mkdir(parents=True, exist_ok=True)
    for path in sorted(source.glob("*.txt")):
        if path.stem in SPEC and (len(sys.argv) == 3 or sys.argv[3] == path.stem):
            figure(path, target)


if __name__ == "__main__":
    main()
