import math
import re
from pathlib import Path

import numpy as np
import yaml
from fields import vectors
from metrics import gci, imbalance, monitor, settling, table

R = Path("results")
W = Path("work")
g = yaml.safe_load(Path("config/geometry.yaml").read_text())
pc = yaml.safe_load(Path("config/particles.yaml").read_text())


def verify():
    checks = []

    def check(name, value, unit, rule, status):
        checks.append(
            {
                "check": name,
                "value": value,
                "unit": unit,
                "criterion": rule,
                "status": status,
            }
        )

    rows = []
    for name, u in [
        ("coarse", 1),
        ("medium", 1),
        ("fine", 1),
        ("ke", 1),
        ("fast", 2),
        ("slowWarm", 0.3),
    ]:
        c = W / name
        src = c if name in ("coarse", "medium", "fine") else W / "medium"
        mesh = (src / "log.checkMesh").read_text()
        count = int(re.search(r"cells:\s+(\d+)", mesh)[1])
        if c == src:
            lines = [
                line.rstrip()
                for line in mesh.splitlines()
                if not line.startswith(("Host   :", "PID    :"))
            ]
            (R / (name + ".checkMesh.txt")).write_text("\n".join(lines).rstrip() + "\n")
            check(
                name + " mesh",
                count,
                "cells",
                "checkMesh",
                "PASS" if "Mesh OK." in mesh else "FAIL",
            )
        log = (c / "log.simpleFoam").read_text()
        yp = re.findall(
            r"patch wall y\+ : min = (\S+), max = (\S+), average = (\S+)", log
        )[-1]
        flow = [monitor(c, "Q_" + key)[-1, 1] for key in ["inlet", "outlet", "leak"]]
        err = imbalance(*flow)
        check(
            name + " water",
            err,
            "%",
            "<0.5",
            "PASS" if err < 0.5 and flow[2] > 0 else "FAIL",
        )
        ideal = math.pi * g["d"] ** 2 / 4 * math.sqrt(2 * g["pressure"] / g["rho"])
        points = vectors(c / "600/C")
        velocity = vectors(c / "600/U")
        mask = np.max(np.abs(points - [0, 0, g["D"] / 2 - g["d"]]), axis=1) < g["d"]
        if name == "medium":
            baseline = velocity[mask]
        if name == "ke":
            diff = (
                np.linalg.norm(velocity[mask] - baseline)
                / np.linalg.norm(baseline)
                * 100
            )
            check(
                "near-hole velocity relative L2", diff, "%", "model sensitivity", "INFO"
            )
        q = monitor(c, "Q_leak")[:, 1]
        rows.append(
            {
                "case": name,
                "U": u,
                "cells": count,
                "ymin": yp[0],
                "ymax": yp[1],
                "ymean": yp[2],
                "inlet": flow[0],
                "outlet": flow[1],
                "leak": flow[2],
                "imbalance_pct": err,
                "Cd": flow[2] / ideal,
                "ideal": ideal,
                "dp": monitor(c, "Pin")[-1, 1] * g["rho"],
                "lip_speed": np.linalg.norm(velocity[mask], axis=1).mean(),
                "last50_range_pct": 100 * np.ptp(q[-10:]) / q[-1],
            }
        )
    table("water", rows)
    check(
        "orifice Cd",
        rows[1]["Cd"],
        "1",
        "sharp and short pipe references 0.60 and 0.82",
        "INFO",
    )
    for field in ["leak", "dp"]:
        p, index = gci(*[r[field] for r in rows[:3]])
        check(field + " apparent order", p, "1", "nominal spacing ratio 4/3", "INFO")
        check(
            field + " fine GCI",
            index,
            "%",
            "observed order, caution if outside 0.5 to 2",
            "INFO",
        )
        check(
            field + " fine GCI fixed order",
            125 * abs(rows[1][field] / rows[2][field] - 1) / (4 / 3 - 1),
            "%",
            "first order sensitivity",
            "INFO",
        )
    settles = []
    for um in [50, 500]:
        p = W / f"settle{um}"
        end = max(
            (d for d in p.iterdir() if d.name[0].isdigit()), key=lambda d: float(d.name)
        )
        raw = (end / "lagrangian/kinematicCloud/U").read_text()
        v = -float(re.search(r"1\(\((.*?)\)\)", raw)[1].split()[2])
        ref = settling(
            um * 1e-6,
            pc["density"],
            g["rho"],
            g["rho"] * g["nu"],
            abs(pc["gravity"]),
            um > 50,
        )
        error = 100 * abs(v / ref - 1)
        settles.append(
            {
                "um": um,
                "v": v,
                "reference": ref,
                "Re": v * um * 1e-6 / g["nu"],
                "error_pct": error,
                "end": end.name,
            }
        )
        check(f"settling {um} um", error, "%", "<2", "PASS" if error < 2 else "FAIL")
    table("settling", settles)
    table("checks", checks)


if __name__ == "__main__":
    verify()
