"""Expose the startup transient and measurement window from binned patch counts."""

import numpy as np
from metrics import readtable
from visuals import cyan, gold, muted, plt, save


def evolution():
    history = readtable("results/history.csv")
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.4), sharey=True)
    fig.subplots_adjust(0.07, 0.18, 0.97, 0.75, wspace=0.1)
    fig.text(
        0.07, 0.87, "When do particles begin to exit?", fontsize=20, fontweight="bold"
    )
    fig.text(0.97, 0.89, "MAIN FLOW    /    1 m/s", color=cyan, ha="right", fontsize=10)
    for ax, um in zip(axes, [50, 200]):
        ax.axvspan(1.5, 3, color="#184155", alpha=0.6)
        ax.set_title(f"{um} µm", loc="left", fontweight="bold", pad=10)
        for feed, color, label in [
            ("low", cyan, "Dilute"),
            ("high", gold, "Higher loading"),
        ]:
            data = [r for r in history if r["name"] == f"m{um}_1.0_{feed}"]
            x = [float(r["start"]) for r in data] + [float(data[-1]["end"])]
            y = np.array([float(r["capture"]) for r in data]) * 100
            ax.step(x, [*y, y[-1]], where="post", color=color, lw=1.7, label=label)
            ax.hlines(y[10:].mean(), 1.5, 3, color=color, ls=":", lw=1.5)
        ax.set_xlim(0, 3)
        ax.set_ylim(bottom=0)
        ax.set_xlabel("Time since injection began  /  s")
        ax.grid(axis="y", linewidth=0.45, color="#2a4150")
        ax.legend(frameon=False, loc="upper left", fontsize=9)
        ax.set_title(
            "Shaded interval = reported window",
            loc="right",
            color=muted,
            fontsize=9,
            pad=10,
        )
    axes[0].set_ylabel("Exits / injections per interval  /  %")
    save(fig, "window")


if __name__ == "__main__":
    evolution()
