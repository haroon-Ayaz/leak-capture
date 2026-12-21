"""Render actual CAD triangles, mesh-plane intersections, water field and tracer histories."""

from pathlib import Path

import matplotlib
import numpy as np
from fields import vectors

matplotlib.use("Agg")
import re

import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.colors import LinearSegmentedColormap
from scipy.spatial import cKDTree

navy = "#091824"
ink = "#e6f3f9"
cyan = "#47deca"
gold = "#ffb861"
muted = "#92aec1"
out = Path("results/figures")
out.mkdir(parents=True, exist_ok=True)
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "figure.facecolor": navy,
        "axes.facecolor": navy,
        "text.color": ink,
        "axes.labelcolor": muted,
        "axes.edgecolor": "#365467",
        "xtick.color": muted,
        "ytick.color": muted,
        "font.size": 10,
        "axes.spines.right": False,
        "axes.spines.top": False,
    }
)


def label(ax, x, y, s, c=ink, sz=11, **kw):
    ax.text(x, y, s, color=c, fontsize=sz, **kw)


def save(fig, name):
    fig.savefig(out / (name + ".png"), dpi=175, facecolor=navy)
    plt.close(fig)


def geometry():
    stl = Path("cad/pipe.stl").read_text()
    tri = (
        np.array(re.findall(r"vertex (\S+) (\S+) (\S+)", stl), float).reshape(-1, 3, 3)
        * 1000
    )
    normals = np.array(re.findall(r"facet normal (\S+) (\S+) (\S+)", stl), float)
    fig = plt.figure(figsize=(12, 4.4))
    ax = fig.add_axes([0.025, 0.035, 0.95, 0.93])
    ax.axis("off")
    ax.set_aspect("equal")
    ax.set(xlim=(-825, 825), ylim=(-285, 285))
    look = np.array([-0.39, -0.83, 0.4])
    look /= np.linalg.norm(look)
    right = np.cross([0, 0, 1], look)
    right /= np.linalg.norm(right)
    up = np.cross(look, right)
    proj = np.stack([right, up, look]).T
    t = (tri + [250, 0, 0]) @ proj
    shade = np.clip(normals @ np.array([-0.3, -0.55, 0.76]), 0, 1)
    color = np.array([0.04, 0.15, 0.23]) + shade[:, None] * [0.26, 0.48, 0.56]
    color[normals[:, 0] < -0.999] = [0.08, 0.27, 0.33]
    color[tri[:, :, 2].max(1) > 51] = [1, 0.68, 0.3]
    front = normals @ look > 0
    idx = np.argsort(t[:, :, 2].mean(1))
    idx = idx[front[idx]]
    ax.add_collection(
        PolyCollection(
            t[idx, :, :2], facecolors=color[idx], edgecolors=color[idx], linewidths=0.45
        )
    )
    for x, side in [(-750, "INLET"), (750, "OUTLET")]:
        theta = np.linspace(0, 2 * np.pi, 121)
        ring = np.c_[theta * 0 + x, 50 * np.cos(theta), 50 * np.sin(theta)] @ proj
        ax.plot(*ring[:, :2].T, color=cyan, lw=1)
        cx, cy, _ = np.array([x, 0, 0]) @ proj
        label(
            ax,
            cx,
            cy - 88 if x < 0 else cy + 76,
            side,
            cyan,
            10,
            ha="center",
            fontweight="bold",
        )
    x, y, _ = np.array([250, 0, 73]) @ proj
    ax.plot([x, x, x + 85], [y, y + 110, y + 110], color=gold, lw=1)
    ax.scatter(x, y, s=14, color=gold)
    label(ax, x + 97, y + 103, "Ø 3 mm  /  TOP LEAK", gold, 10, fontweight="bold")
    label(ax, -775, 216, "LEAK CAPTURE", ink, 26, fontweight="bold")
    label(ax, -773, 166, "WATER DOMAIN     /     FREECAD     +     OPENFOAM", muted, 10)
    label(
        ax,
        765,
        -238,
        "Ø 100 mm bore     ·     1.0 m upstream     ·     0.5 m downstream",
        ink,
        11,
        ha="right",
    )
    save(fig, "geometry")


def sample_plane():
    m = Path("work/medium/constant/polyMesh")
    points = (
        np.array(
            re.findall(
                r"^\((\S+) (\S+) (\S+)\)$", (m / "points").read_text(), re.MULTILINE
            ),
            float,
        )
        * 1000
    )
    segments = []
    for line in (m / "faces").read_text().splitlines():
        if not re.match(r"^\d+\(", line):
            continue
        ids = np.fromstring(line.split("(")[1].split(")")[0], sep=" ", dtype=int)
        if abs(points[ids[0], 0]) > 35 or points[ids[0], 2] < 18:
            continue
        p = points[ids]
        q = np.roll(p, -1, axis=0)
        cut = (p[:, 1] > 0) != (q[:, 1] > 0)
        if cut.sum() != 2:
            continue
        a, b = p[cut], q[cut]
        v = a + (b - a) * (a[:, 1] / (a[:, 1] - b[:, 1]))[:, None]
        segments.append(v[:, [0, 2]])
    X, Z = np.meshgrid(np.linspace(-13, 13, 560), np.linspace(37, 59, 490))
    c = Path("work/medium/600")
    dist, idx = cKDTree(vectors(c / "C") * 1000).query(
        np.c_[X.ravel(), X.ravel() * 0, Z.ravel()], k=6
    )
    wt = 1 / (dist**2 + 0.0001)
    V = (vectors(c / "U")[idx] * wt[:, :, None]).sum(1) / wt.sum(1)[:, None]
    speed = np.linalg.norm(V, axis=1).reshape(X.shape)
    speed[(Z > 50) & (abs(X) > 1.5)] = np.nan
    np.savez_compressed(
        "results/plane.npz",
        segments=np.asarray(segments),
        speed=speed.astype("float32"),
    )


def slices():
    if Path("work/medium/600/U").exists():
        sample_plane()
    data = np.load("results/plane.npz")
    segments, speed = data["segments"], data["speed"]
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.5))
    fig.subplots_adjust(0.07, 0.13, 0.94, 0.84, wspace=0.24)
    fig.text(0.07, 0.915, "Inside the leak", fontsize=21, fontweight="bold")
    fig.text(
        0.94,
        0.92,
        "CENTRE PLANE     /     y = 0 mm",
        color=cyan,
        ha="right",
        fontsize=10,
    )
    ax, ay = axes
    ax.add_collection(LineCollection(segments, colors=cyan, linewidths=0.42))
    cmap = LinearSegmentedColormap.from_list(
        "water", ["#14305a", "#17649b", "#13a8ad", "#a2edd4", "#fce99e", "#fb814c"]
    )
    im = ay.imshow(
        speed, origin="lower", extent=(-13, 13, 37, 59), vmin=0, vmax=24, cmap=cmap
    )
    bar = fig.colorbar(im, ax=ay, shrink=0.85, pad=0.03, aspect=26)
    bar.set_label("Speed  /  m s⁻¹")
    for p, title in zip(axes, ["Snapped cells  ·  wall layers", "Water speed  ·  SST"]):
        p.set(
            xlim=(-12, 12),
            ylim=(38, 58),
            aspect="equal",
            xlabel="Axial position  /  mm",
            ylabel="Height  /  mm",
        )
        p.set_title(title, loc="left", fontweight="bold", pad=12)
    save(fig, "slice")


def tracks():
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.9), sharey=True)
    fig.subplots_adjust(0.065, 0.16, 0.97, 0.77, wspace=0.09)
    fig.text(0.065, 0.89, "The turn into the hole", fontsize=21, fontweight="bold")
    fig.text(0.965, 0.9, "NEAR-HOLE GPU TRACERS    /    1 m/s", ha="right", color=cyan)
    for ax, um in zip(axes, [50, 1000]):
        data = np.load(f"results/tracks_medium_{um}_1.0.npz")
        xyz = data["xyz"] * 1000
        for k, color in [(2, muted), (1, gold)]:
            ids = np.where(data["fate"] == k)[0][:58]
            for j in ids:
                ax.plot(xyz[:, 0, j], xyz[:, 2, j], lw=0.75, color=color, alpha=0.48)
        for sign in [-1, 1]:
            ax.plot(
                [sign * 16, sign * 1.5, sign * 1.5], [50, 50, 58], color=cyan, lw=1.5
            )
        ax.set(
            xlim=(-15, 15),
            ylim=(32, 56),
            xlabel="Axial position  /  mm",
            aspect="equal",
        )
        label(ax, -14, 53, f"{um:,} µm", ink, 14, fontweight="bold")
    axes[0].set_ylabel("Height  /  mm")
    fig.text(
        0.97,
        0.025,
        "Gold paths reach the stub outlet. Samples are balanced by fate and projected onto x–z.",
        color=muted,
        ha="right",
        fontsize=9,
    )
    save(fig, "tracks")


if __name__ == "__main__":
    geometry()
    slices()
    tracks()
