"""Generate monodisperse transient cases with uniform parcel weights per run."""

import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

from flow import D, config, d, g, monitors, put, root, run, schemes

pc = config("particles")
matrix = config("sweep")


def cloud(c, dp, feed, weight):
    txt = Path("cases/template/kinematicCloudProperties").read_text()
    for k, v in {
        "rho": pc["density"],
        "feed": feed,
        "dp": dp,
        "weight": weight,
    }.items():
        txt = txt.replace("@" + k, str(v))
    put(c, "constant/kinematicCloudProperties", txt)
    put(
        c,
        "constant/g",
        f"dimensions [0 1 -2 0 0 0 0]; value (0 0 {pc['gravity']});",
        "uniformDimensionedVectorField",
    )
    put(
        c,
        "constant/transportProperties",
        f"continuousPhase water; rho.water {g['rho']}; transportModel Newtonian; nu {g['nu']};",
    )
    schemes(c, True)


def case(name, u, um, load, dt, end, cores=2, base=None, seed=0, filtered=False):
    c = root / name
    if c.exists():
        backup = root / "prior" / f"{name}_{time.time_ns()}"
        backup.parent.mkdir(exist_ok=True)
        c.rename(backup)
    src = root / (base or {0.3: "slowWarm", 1: "medium", 2: "fast"}[u])
    shutil.copytree(
        src / "constant/polyMesh", c / "constant/polyMesh", dirs_exist_ok=True
    )
    (c / "0").mkdir(exist_ok=True)
    for k in ["U", "p", "k", "nut", "omega", "phi"]:
        shutil.copy(src / "600" / k, c / "0" / (k if k == "p" else k + ".water"))
        if k in ("U", "omega", "k"):
            f = c / "0" / (k + ".water")
            f.write_text(
                re.sub(
                    r"(type\s+(?:inletOutlet|pressureInletOutletVelocity);)",
                    r"\1 phi phi.water;",
                    f.read_text(),
                )
            )
    shutil.copy(
        src / "constant/turbulenceProperties", c / "constant/turbulenceProperties.water"
    )
    rate = round(pc["parcels_per_second"] * u)
    dp = um * 1e-6
    weight = (
        matrix["loadings"][load] * u * math.pi * D**2 / 4 / (rate * math.pi * dp**3 / 6)
    )
    cloud(
        c,
        dp,
        f"type patchInjection; patch inlet; U0 ({u} 0 0); parcelsPerSecond {rate}; flowRateProfile constant 1; duration {end + 1};",
        weight,
    )
    filtered = filtered or load == "high"
    if filtered:
        prop = c / "constant/kinematicCloudProperties"
        prop.write_text(prop.read_text().replace("implicit", "filteredImplicit"))
    put(c, "system/decomposeParDict", f"numberOfSubdomains {cores}; method scotch;")
    put(
        c,
        "system/controlDict",
        f"writePrecision 10; filterZ {D / 2}; filterWidth {0.008 if filtered else 0}; seedOffset {seed}; application leakMPPICFoam; startFrom startTime; startTime 0; stopAt endTime; endTime {end}; deltaT {dt}; writeControl timeStep; writeInterval {max(1, round(end / dt / 4))}; timePrecision 10;\n"
        + monitors("phi.water"),
    )
    w = d * 2
    put(
        c,
        "system/topoSetDict",
        f"""actions
    (
        {{ name lip; type cellSet; action new; source boxToCell; box ({-w} {-w} {D / 2 - w}) ({w} {w} {D / 2}); }}
        {{ name lip; type cellZoneSet; action new; source setToCellZone; set lip; }}
    );""",
    )
    run(c, "topoSet")
    ctrl = c / "system/controlDict"
    ctrl.write_text(
        ctrl.read_text().rstrip()[:-1]
        + """
    lipWater { type volFieldValue; libs (fieldFunctionObjects); regionType cellZone; name lip; operation volAverage; fields (alpha.water rawTheta); writeFields false; writeControl timeStep; writeInterval 5; }
    }"""
    )
    start = time.monotonic()
    run(c, "decomposePar -force")
    run(c, f"mpirun --bind-to none -np {cores} leakMPPICFoam -parallel")
    (c / "stats.json").write_text(
        json.dumps(
            {
                "name": name,
                "u": u,
                "um": um,
                "load": load,
                "dt": dt,
                "end": end,
                "cores": cores,
                "wall_s": time.monotonic() - start,
                "weight": weight,
                "seed": seed,
            }
        )
    )


def fresh(name):
    # A changed model, mesh or configuration invalidates a previous solve.
    stats = root / name / "stats.json"
    files = [
        p
        for folder in ["config", "cases/template", "run"]
        for p in Path(folder).iterdir()
        if p.is_file()
    ]
    files += [root / key / "600/U" for key in ("slowWarm", "fast", "medium")]
    return stats.exists() and all(
        p.stat().st_mtime_ns <= stats.stat().st_mtime_ns for p in files
    )


def task(row):
    u, um, load = row
    name = f"m{um}_{u}_{load}"
    if fresh(name):
        return
    print("start", name, flush=True)
    try:
        delta = (0.001 if load == "high" else 0.002) / u
        # The slow, fine-particle higher feed diverged with the larger step.
        if (u, um, load) == (0.3, 50, "high"):
            delta = 1 / 900
        case(name, u, um, load, delta, 3 / u)
    except subprocess.CalledProcessError as e:
        print("failed", name, e, flush=True)
        return name
    print("done", name, flush=True)


if __name__ == "__main__":
    from concurrent.futures import ThreadPoolExecutor

    rows = [
        (u, um, load)
        for load in (sys.argv[1:] or matrix["loadings"])
        for u in matrix["U"][::-1]
        for um in matrix["diameter_um"]
    ]
    with ThreadPoolExecutor(int(os.getenv("JOBS", "6"))) as pool:
        failures = list(filter(None, pool.map(task, rows)))
    if failures:
        sys.exit(str(failures))
