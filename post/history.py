"""Compact, equal-duration bins for auditing transport windows without raw MPI files."""

import itertools
from pathlib import Path

import numpy as np
from metrics import capture, events, injection, monitor, readtable, table


def export():
    rows = []
    for case in readtable("results/sweep.csv") + readtable("results/repeats.csv"):
        folder = Path("work") / case["name"]
        t, n = injection((folder / "log.mpirun").read_text())
        leak = events(folder, "leak")
        outlet = events(folder, "outlet")
        q = monitor(folder, "Q_leak")
        lip = monitor(folder, "lipWater")
        bounds = np.linspace(0, float(case["end"]), 21)
        for i, (a, b) in enumerate(itertools.pairwise(bounds)):
            hits, count, fraction = capture(t, n, leak, a, b)
            exits = capture(t, n, outlet, a, b)[0]
            mask = (q[:, 0] > a + 1e-8) & (q[:, 0] <= b + 1e-8)
            occupancy = (
                lip[mask, 2].mean() if lip.shape[1] > 2 else 1 - lip[mask, 1].mean()
            )
            rows.append(
                {
                    "name": case["name"],
                    "bin": i + 1,
                    "start": a,
                    "end": b,
                    "injected": count,
                    "leak": hits,
                    "outlet": exits,
                    "capture": fraction,
                    "Q": q[mask, 1].mean(),
                    "lip_fraction": occupancy,
                }
            )
    table("history", rows)


if __name__ == "__main__":
    export()
