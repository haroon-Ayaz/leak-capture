"""Local one-way trajectory sensitivity. Separate from inlet-based MPPIC counts."""

import csv
import os
import time
from pathlib import Path

import cupy as cp
import numpy as np
from fields import vectors
from scipy.spatial import cKDTree


def grid(case):
    root = Path("work") / case / "600"
    tree = cKDTree(vectors(root / "C"))
    velocity = vectors(root / "U")
    g = np.zeros((161, 161, 217, 3), np.float32)
    yz = np.indices((161, 217)).reshape(2, -1).T + [-80, 80]
    for i in range(161):
        pts = np.column_stack((np.full(len(yz), i - 80), yz)) * 0.00025
        dist, idx = tree.query(pts, k=4)
        weights = 1 / (dist**2 + 1e-12)
        g[i] = (
            (weights[:, :, None] * velocity[idx]).sum(1) / weights.sum(1)[:, None]
        ).reshape(161, 217, 3)
    return cp.asarray(g)


def main():
    run = cp.RawKernel(Path("post/trace.cu").read_text(), "track")
    run.compile()
    cp.random.seed(7812)
    free, total = cp.cuda.runtime.memGetInfo()
    steps = 512
    n = int(
        os.getenv("TRACERS", (free - 1500 * 2**20) // (steps * 12 + 12) // 256 * 256)
    )
    if n <= 0 or n % 256:
        raise ValueError("TRACERS must be a positive multiple of 256")
    paths = cp.empty((steps, 3, n), cp.float32)
    state = cp.empty(n, cp.int32)
    rand = cp.random.random((2, n), dtype=cp.float32)
    seeds = cp.empty_like(rand)
    seeds[0] = 0.028 * (rand[0] - 0.5)
    seeds[1] = 0.03 + rand[1] * (cp.sqrt(0.0025 - seeds[0] ** 2) - 0.03001)
    with open("results/gpu.csv", "w") as out:
        writer = csv.writer(out)
        writer.writerow(
            [
                "case",
                "U",
                "um",
                "step_scale",
                "launched",
                "leak",
                "other_exit",
                "unfinished",
                "seconds",
                "used_MiB",
                "total_MiB",
            ]
        )
        for case, u in [("medium", 1.0), ("fast", 2.0), ("slowWarm", 0.3)]:
            field = grid(case)
            for size in [50, 200, 500, 1000]:
                for scale in [1.0, 0.75]:
                    start = time.monotonic()
                    run(
                        (n // 256,),
                        (256,),
                        (
                            field,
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
                    counts = cp.bincount(state, minlength=3).get()
                    # For each trajectory measure closest approach to the lip centre.
                    closest = cp.full(n, 1, cp.float32)
                    for x, y, z in paths:
                        cp.minimum(
                            closest, x * x + y * y + (z - 0.05) ** 2, out=closest
                        )
                    bins = cp.histogram(cp.sqrt(closest), bins=100, range=(0, 0.04))[
                        0
                    ].get()
                    ids = cp.concatenate(
                        [cp.flatnonzero(state == k)[:128] for k in [1, 2, 0]]
                    )
                    np.savez_compressed(
                        f"results/tracks_{case}_{size}_{scale}.npz",
                        xyz=paths[:, :, ids].get(),
                        fate=state[ids].get(),
                        nearest_hist=bins,
                    )
                    used = total - cp.cuda.runtime.memGetInfo()[0]
                    row = [
                        case,
                        u,
                        size,
                        scale,
                        n,
                        *counts[[1, 2, 0]],
                        round(time.monotonic() - start, 3),
                        used // 2**20,
                        total // 2**20,
                    ]
                    writer.writerow(row)
                    out.flush()
                    print(row, flush=True)


if __name__ == "__main__":
    main()
