"""Check exported tables against identities independently of solver-log parsing."""

import itertools
import json
import math
from pathlib import Path

from metrics import readtable, table


def audit():
    cfg = json.loads(Path("results/run.json").read_text())
    g = cfg["geometry"]
    matrix = cfg["sweep"]
    sweep = readtable("results/sweep.csv")
    repeats = readtable("results/repeats.csv")
    water = readtable("results/water.csv")
    gpu = readtable("results/inlet.csv")
    expected = set(
        itertools.product(matrix["U"], matrix["diameter_um"], matrix["loadings"])
    )
    keys = {(float(r["u"]), int(r["um"]), r["load"]) for r in sweep}
    if keys != expected or len(sweep) != len(keys):
        raise ValueError(f"Incomplete or duplicate cases. Missing {expected - keys}")
    if len(repeats) != 2:
        raise ValueError("Expected two repeats")
    errors = []

    def check(a, b, what):
        if not math.isclose(float(a), float(b), abs_tol=1e-11, rel_tol=1e-9):
            errors.append(f"{what}: {a} != {b}")

    for r in water:
        expected_flow = (
            math.pi * g["d"] ** 2 / 4 * math.sqrt(2 * g["pressure"] / g["rho"])
        )
        check(r["Cd"], float(r["leak"]) / expected_flow, "Cd")
        check(
            r["imbalance_pct"],
            100
            * abs(
                sum(float(r[k]) for k in ["inlet", "outlet", "leak"])
                / float(r["inlet"])
            ),
            "imbalance",
        )
    displacements = []
    for row in repeats:
        orig = next(
            r for r in sweep if r["name"] == row["name"].removesuffix("_repeat")
        )
        if orig["seed"] == row["seed"]:
            errors.append("Repeat seed unchanged")
        check(row["original"], orig["capture"], "repeat baseline")
        displacements.append(abs(float(orig["capture"]) - float(row["capture"])))
        check(row["spread"], displacements[-1], "seed spread")
    history = readtable("results/history.csv")
    comparisons = []
    for r in sweep + repeats:
        name = r["name"]
        bins = [b for b in history if b["name"] == name]
        check(len(bins), 20, name)
        for key in ["injected", "leak", "outlet"]:
            check(r[key], sum(int(b[key]) for b in bins), name + " " + key)
        for key in ["leak", "injected"]:
            check(
                r["window_" + key],
                sum(int(b[key]) for b in bins[10:]),
                name + " window " + key,
            )
        for key in ["Q", "lip_fraction"]:
            check(
                r[key],
                sum(float(b[key]) for b in bins[10:]) / 10,
                name + " mean " + key,
            )
        check(
            r["injected"],
            sum(
                int(r[k])
                for k in ["leak", "outlet", "stuck", "retained", "inlet_return"]
            ),
            name,
        )
        check(r["capture"], int(r["window_leak"]) / int(r["window_injected"]), name)
        check(r["Q_ratio"], float(r["Q"]) / float(r["Q_open"]), name)
        u = float(r["u"])
        um = int(r["um"])
        jet = float(r["Q"]) * 4 / (math.pi * g["d"] ** 2)
        check(r["velocity_ratio"], jet / u, name)
        check(
            r["St"],
            cfg["particles"]["density"]
            * (um * 1e-6) ** 2
            * jet
            / (18 * g["rho"] * g["nu"] * g["d"]),
            name,
        )
        check(
            r["mass_kg"],
            int(r["injected"])
            * float(r["weight"])
            * math.pi
            / 6
            * (um * 1e-6) ** 3
            * cfg["particles"]["density"],
            name,
        )
        if int(r["seed"]):
            continue
        check(r["error_bar"], max(displacements), name)
        if r["load"] == "low":
            pair = [p for p in gpu if float(p["U"]) == u and int(p["um"]) == um]
            rates = {
                float(p["step_scale"]): int(p["leak"]) / int(p["launched"])
                for p in pair
            }
            comparisons.append(
                {
                    "U": u,
                    "um": um,
                    "MPPIC": float(r["capture"]),
                    "GPU": rates[0.5],
                    "delta_pp": 100 * (rates[0.5] - float(r["capture"])),
                    "step_change_pp": 100 * (rates[0.5] - rates[1]),
                }
            )
    for f, fields in [("inlet", ["passed", "reversed"]), ("gpu", ["other_exit"])]:
        for r in readtable(f"results/{f}.csv"):
            check(
                r["launched"],
                sum(int(r[k]) for k in fields + ["leak", "unfinished"]),
                f,
            )
    if errors:
        raise ValueError(errors)
    table("comparison", comparisons)
    print(f"Audit passed for {len(sweep)} runs and {len(repeats)} repeats.")


if __name__ == "__main__":
    audit()
