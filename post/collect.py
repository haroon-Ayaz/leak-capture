import json
import math
import re
from pathlib import Path

import numpy as np
import yaml
from metrics import capture, events, injection, monitor, readtable, stokes, table


def summarize(folder, base):
    stats = json.loads((folder / "stats.json").read_text())
    u = stats["u"]
    log = (folder / "log.mpirun").read_text()
    t, n = injection(log)
    if abs(t[-1] - stats["end"]) > 1e-6 or "Finalising parallel run" not in log:
        raise ValueError(f"incomplete {folder}")
    leak, outlet, back = [events(folder, k) for k in ("leak", "outlet", "inlet")]
    end = t[-1]
    start = end / 2
    hit, inj, fraction = capture(t, n, leak, start, end)
    a, b = [
        capture(t, n, leak, s, e)[2]
        for s, e in [(start, 0.75 * end), (0.75 * end, end)]
    ]

    def window(key):
        data = monitor(folder, key)
        if abs(data[-1, 0] - end) > 1e-6:
            raise ValueError(f"truncated monitor {folder}/{key}")
        return data[data[:, 0] > start + 1e-8, 1]

    q = window("Q_leak")
    water = window("lipWater")
    lip = monitor(folder, "lipWater")
    raw = (
        lip[lip[:, 0] > start + 1e-8, 2].mean()
        if lip.shape[1] > 2
        else 1 - water.mean()
    )
    inside = int(re.findall(r"Current number of parcels\s+= (\d+)", log)[-1])
    introduced = float(re.findall(r"mass introduced\s+= (\S+)", log)[-1])
    retained = float(re.findall(r"Current mass in system\s+= (\S+)", log)[-1])
    lost = len(leak) + len(outlet) + len(back)
    stuck = int(re.findall(r"- stick\s+= (\d+)", log)[-1])
    if n[-1] != lost + inside + stuck:
        raise ValueError(
            f"patch counts disagree {folder} {n[-1]} {lost + inside + stuck}"
        )
    err = (
        100
        * abs(introduced - retained - (lost + stuck) * introduced / n[-1])
        / introduced
    )
    g = yaml.safe_load(Path("config/geometry.yaml").read_text())
    pc = yaml.safe_load(Path("config/particles.yaml").read_text())
    jet = q.mean() / (math.pi * g["d"] ** 2 / 4)
    cos = np.array(re.findall(r"Courant Number mean: (\S+) max: (\S+)", log), float)
    peak = max(map(float, re.findall(r"Max cell volume fraction\s+= (\S+)", log)))
    if not np.isfinite(q).all() or q.mean() <= 0 or cos[:, 0].max() > 1:
        raise ValueError(f"check flow stability {folder}")
    return dict(
        **stats,
        cells=base["cells"],
        injected=n[-1],
        leak=len(leak),
        outlet=len(outlet),
        inlet_return=len(back),
        retained=inside,
        stuck=stuck,
        mass_kg=introduced,
        mass_error_pct=err,
        start=start,
        window_leak=hit,
        window_injected=inj,
        capture=fraction,
        first=a,
        last=b,
        lip_fraction=raw,
        carrier_deficit=1 - water.mean(),
        Q=q.mean(),
        Q_std=q.std(),
        Q_open=base["leak"],
        Q_ratio=q.mean() / float(base["leak"]),
        St=stokes(pc["density"], stats["um"] * 1e-6, jet, g["nu"] * g["rho"], g["d"]),
        velocity_ratio=jet / u,
        mean_Co=cos[:, 0].mean(),
        max_Co=cos[:, 1].max(),
        peak_raw_theta=peak,
    )


def collect():
    water = {
        float(r["U"]): r
        for r in readtable("results/water.csv")
        if r["case"] in ("medium", "fast", "slowWarm")
    }
    rows = []
    for f in sorted(Path("work").glob("m*_*_*/stats.json")):
        rows.append(summarize(f.parent, water[json.loads(f.read_text())["u"]]))
    repeats = [r for r in rows if r["seed"]]
    rows = [r for r in rows if not r["seed"]]
    for r in repeats:
        ref = next(row for row in rows if row["name"] == r["name"].split("_repeat")[0])
        r.update(original=ref["capture"], spread=abs(r["capture"] - ref["capture"]))
    if repeats:
        table("repeats", repeats)
    for r in rows:
        r["error_bar"] = max((rep["spread"] for rep in repeats), default="")
    table("sweep", rows)
    checks = [
        r
        for r in readtable("results/checks.csv")
        if not r["check"].startswith("particle:")
    ]
    both = rows + repeats

    def add(label, value, unit, criterion, status):
        checks.append(
            {
                "check": "particle: " + label,
                "value": value,
                "unit": unit,
                "criterion": criterion,
                "status": status,
            }
        )

    mass = max(r["mass_error_pct"] for r in both)
    add("max mass imbalance", mass, "%", "<1", "PASS" if mass < 1 else "FAIL")
    add("sweep rows", len(rows), "cases", "configured matrix", "INFO")
    add(
        "repeats", len(repeats), "cases", "two", "PASS" if len(repeats) == 2 else "FAIL"
    )
    if repeats:
        spread = max(r["spread"] for r in repeats)
        add("max repeat spread", 100 * spread, "percentage points", "range", "INFO")
        for r in rows:
            gap = abs(r["first"] - r["last"])
            se = math.sqrt(4 * r["capture"] * (1 - r["capture"]) / r["window_injected"])
            r["window_flag"] = (
                "drift"
                if gap > max(2 * se, spread)
                else ("zero events" if not r["window_leak"] else "no drift detected")
            )
        table("sweep", rows)
        add(
            "window drift",
            sum(r["window_flag"] == "drift" for r in rows),
            "cases",
            "split-window diagnostic",
            "INFO",
        )
    table("checks", checks)
    print("Cases", len(rows), "repeats", len(repeats))


if __name__ == "__main__":
    collect()
