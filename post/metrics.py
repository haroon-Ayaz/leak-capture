"""Scalar diagnostics. Flow rates in m³/s, pressure in Pa, lengths in m."""

import csv
import math
import re
from pathlib import Path

import numpy as np


def readtable(path):
    with Path(path).open() as f:
        return list(csv.DictReader(f))


def table(name, rows):
    if not rows:
        raise ValueError(f"No data for {name}")
    with Path("results", name + ".csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def monitor(case, key):
    files = list((case / "postProcessing" / key / "0").glob("*.dat"))
    if not files:
        raise FileNotFoundError(f"No {key} samples for {case}")
    return np.loadtxt(max(files, key=lambda p: p.stat().st_mtime_ns), ndmin=2)


def gci(coarse, medium, fine, r=4 / 3):
    ratio = (coarse - medium) / (medium - fine) if medium != fine else 0
    if ratio <= 1 or not fine:
        return float("nan"), float("nan")
    p = math.log(ratio) / math.log(r)
    return p, 125 * abs((medium - fine) / fine) / (r**p - 1)


def stokes(rho_p, dp, jet, mu, hole):
    return rho_p * dp**2 * jet / (18 * mu * hole)


def imbalance(qin, qout, qleak):
    return 100 * abs(qin + qout + qleak) / abs(qin)


def settling(dp, rhop, rho, mu, grav, nonlinear):
    v0 = (rhop - rho) * grav * dp**2 / (18 * mu)
    v = v0
    if nonlinear:
        for _ in range(50):
            v = v0 / (1 + 0.15 * (rho * dp * v / mu) ** 0.687)
    return v


def events(case, patch):
    hits = []
    for file in (case / "postProcessing/lagrangian/kinematicCloud/hits").glob(
        "*/" + patch + ".dat"
    ):
        for line in file.read_text().splitlines():
            if line and not line.startswith("#"):
                hits.append(float(line.split()[0]))
    return np.array(hits)


def injection(log):
    t = re.findall(r"^Time = (\S+)", log, re.MULTILINE)
    counts = re.findall(r"parcels added\s+= (\d+)", log)
    if len(t) != len(counts) or not counts:
        raise ValueError("incomplete injection log")
    return np.array(t, float), np.array(counts, int)


def capture(times, added, leak, start, end):
    def total(t):
        n = np.searchsorted(times, t + 1e-9, "right")
        return added[n - 1] if n else 0

    count = total(end) - total(start)
    if not count:
        raise ValueError("empty injection window")
    hits = ((leak > start + 1e-9) & (leak <= end + 1e-9)).sum()
    return int(hits), int(count), hits / count
