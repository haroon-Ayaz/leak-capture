"""Uniform inlet disk samples for a separate one-way, steady trajectory comparison."""

import csv
import os
import time
from pathlib import Path

import cupy as cp
import numpy as np
from fields import vectors
from gpu import grid
from scipy.spatial import cKDTree


def main_grid(case):
    root = Path("work") / case / "600"
    tree = cKDTree(vectors(root / "C"))
    velocity = vectors(root / "U")
    g = np.empty((521, 101, 101, 3), np.float32)
    yz = np.indices((101, 101)).reshape(2, -1).T - 50
    for i in range(521):
        pts = np.column_stack((np.full(len(yz), 2 * i - 1000), yz)) * 0.001
        dist, idx = tree.query(pts, k=4)
        wt = 1 / (dist**2 + 1e-12)
        g[i] = ((wt[:, :, None] * velocity[idx]).sum(1) / wt.sum(1)[:, None]).reshape(
            101, 101, 3
        )
    return cp.asarray(g)


def main():
    src = (
        Path("post/trace.cu").read_text().split('extern "C"')[0]
        + Path("post/inlet.cu").read_text()
    )
    run = cp.RawKernel(src, "inlet")
    run.compile()
    cp.random.seed(1209)
    steps = 2048
    free, total = cp.cuda.runtime.memGetInfo()
    n = int(
        os.getenv("TRACERS", (free - 1700 * 2**20) // (steps * 12 + 12) // 256 * 256)
    )
    if n <= 0 or n % 256:
        raise ValueError("TRACERS must be a positive multiple of 256")
    paths = cp.empty((steps, 3, n), cp.float32)
    state = cp.empty(n, cp.int32)
    radius = 0.05 * cp.sqrt(cp.random.random(n, dtype=cp.float32))
    angle = 2 * cp.pi * cp.random.random(n, dtype=cp.float32)
    seeds = cp.stack((radius * cp.sin(angle), radius * cp.cos(angle)))
    initial = seeds.get()
    with open("results/inlet.csv", "w") as out:
        writer = csv.writer(out)
        writer.writerow(
            [
                "case",
                "U",
                "um",
                "step_scale",
                "launched",
                "leak",
                "passed",
                "reversed",
                "unfinished",
                "seconds",
                "used_MiB",
                "total_MiB",
            ]
        )
        for case, u in [("medium", 1.0), ("fast", 2.0), ("slowWarm", 0.3)]:
            print("resampling", case, flush=True)
            coarse = main_grid(case)
            fine = grid(case)
            for size in [50, 200, 500, 1000]:
                for scale in [1.0, 0.5]:
                    start = time.monotonic()
                    run(
                        (n // 256,),
                        (256,),
                        (
                            coarse,
                            fine,
                            seeds,
                            paths,
                            state,
                            np.int32(n),
                            np.int32(steps),
                            np.float32(size * 1e-6),
                            np.float32(u),
                            np.float32(scale),
                        ),
                    )
                    cp.cuda.Stream.null.synchronize()
                    fate = state.get()
                    counts = np.bincount(fate, minlength=4)
                    # Reduce all histories to closest approach to the orifice centre.
                    near = cp.full(n, 2, cp.float32)
                    for x, y, z in paths:
                        cp.minimum(near, x * x + y * y + (z - 0.05) ** 2, out=near)
                    nearest = cp.sqrt(near).get()
                    edges = np.linspace(-0.05, 0.05, 151)

                    def hist(mask, edges=edges):
                        return np.histogram2d(*initial[:, mask], bins=(edges, edges))[
                            0
                        ].astype("int32")

                    np.savez_compressed(
                        f"results/inlet_{case}_{size}_{scale}.npz",
                        total=hist(fate >= 0),
                        hits=hist(fate == 1),
                        approach=hist(nearest <= 0.003),
                        unresolved=hist(fate == 0),
                    )
                    used = total - cp.cuda.runtime.memGetInfo()[0]
                    row = [
                        case,
                        u,
                        size,
                        scale,
                        n,
                        *counts[[1, 2, 3, 0]],
                        round(time.monotonic() - start, 3),
                        used // 2**20,
                        total // 2**20,
                    ]
                    writer.writerow(row)
                    out.flush()
                    print(row, flush=True)


if __name__ == "__main__":
    main()
