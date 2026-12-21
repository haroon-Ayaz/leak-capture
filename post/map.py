"""Inlet capture basins. Every pixel is a bin of independent launch positions."""

import numpy as np
from metrics import readtable
from visuals import LinearSegmentedColormap, cyan, gold, muted, navy, plt, save


def draw():
    inlet = readtable("results/inlet.csv")
    fig, axes = plt.subplots(2, 3, figsize=(12, 6.55))
    fig.subplots_adjust(0.063, 0.13, 0.97, 0.80, wspace=0.1, hspace=0.44)
    fig.text(
        0.06,
        0.905,
        "Where did the captured particles start?",
        fontsize=20,
        fontweight="bold",
    )
    fig.text(
        0.06,
        0.851,
        "Upper part of the inlet, viewed downstream. Each bin shows the fraction reaching the leak in the steady GPU model.",
        color=muted,
    )
    cmap = LinearSegmentedColormap.from_list(
        "capture", ["#183047", "#208a9e", cyan, gold]
    )
    cmap.set_bad(navy)
    for i, size in enumerate([50, 200]):
        for j, (case, u) in enumerate(
            [("slowWarm", 0.3), ("medium", 1.0), ("fast", 2.0)]
        ):
            ax = axes[i, j]
            data = np.load(f"results/inlet_{case}_{size}_0.5.npz")
            f = np.divide(
                data["hits"],
                data["total"],
                out=np.full(data["hits"].shape, np.nan),
                where=data["total"] > 0,
            )
            row = next(
                r
                for r in inlet
                if r["case"] == case
                and int(r["um"]) == size
                and r["step_scale"] == "0.5"
            )
            pct = 100 * int(row["leak"]) / int(row["launched"])
            ax.imshow(
                f.T,
                extent=[-50, 50, -50, 50],
                origin="lower",
                vmin=0,
                vmax=1,
                cmap=cmap,
                interpolation="nearest",
            )
            ax.set(
                xlim=(-25, 25), ylim=(24, 52), xticks=[-20, 0, 20], yticks=[30, 40, 50]
            )
            if j:
                ax.set_yticklabels([])
            else:
                ax.set_ylabel("Height  /  mm")
            ax.set_title(
                f"{size} µm    ·    {u:g} m/s",
                loc="left",
                fontsize=11,
                fontweight="bold",
            )
            ax.set_title(f"{pct:.2f}% overall", loc="right", fontsize=10, color=cyan)
            if i:
                ax.set_xlabel("Lateral position  /  mm")
    fig.text(
        0.06,
        0.022,
        "Whole-disk injection   /   one-way coupling   /   shorter integration step",
        fontsize=9,
        color=muted,
    )
    bar = fig.add_axes([0.76, 0.035, 0.19, 0.017])
    bar.imshow(np.linspace(0, 1, 256)[None, :], aspect="auto", cmap=cmap)
    bar.set(xticks=[0, 128, 255], xticklabels=["0%", "50%", "100%"], yticks=[])
    bar.tick_params(labelsize=8, length=0, pad=2)
    save(fig, "inlet")


if __name__ == "__main__":
    draw()
