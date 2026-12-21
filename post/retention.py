"""Check how much of the injected population has at least passed the leak plane."""

import re
from pathlib import Path

import numpy as np
from metrics import readtable, table


def positions(root, end):
    clouds = []
    for proc in root.glob("processor[0-9]*"):
        final = max(
            (d for d in proc.iterdir() if d.name[0].isdigit()),
            key=lambda d: float(d.name),
        )
        if abs(float(final.name) - end) > 1.0e-6:
            raise ValueError(str(final))
        raw = final / "lagrangian/kinematicCloud/positions"
        if raw.exists():
            xyz = re.findall(
                r"^\((\S+) (\S+) (\S+)\) \d+\s*$", raw.read_text(), re.MULTILINE
            )
            if xyz:
                clouds.append(np.asarray(xyz, float))
    pts = np.concatenate(clouds)
    return pts


def inventory():
    rows = []
    for row in readtable("results/sweep.csv"):
        root = Path("work") / row["name"]
        pts = positions(root, float(row["end"]))
        if len(pts) != int(row["retained"]):
            raise ValueError(f"bad parcel count for {root}")
        upstream = int(np.count_nonzero(pts[:, 0] < 0))
        lower = int(np.count_nonzero(pts[:, 2] < -0.04))
        passed = int(row["outlet"]) + int(row["leak"]) + len(pts) - upstream
        rows.append(
            {
                "name": row["name"],
                "retained": len(pts),
                "upstream": upstream,
                "lower_10mm": lower,
                "furthest_x": pts[:, 0].max(),
                "at_or_past_hole_pct": 100 * passed / int(row["injected"]),
            }
        )
    table("retention", rows)


if __name__ == "__main__":
    inventory()
