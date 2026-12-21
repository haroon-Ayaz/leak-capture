import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

import yaml


def config(name):
    return yaml.safe_load(Path(f"config/{name}.yaml").read_text())


g = config("geometry")
D, d = g["D"], g["d"]
a, b = D * g["upstream_D"], D * g["downstream_D"]
z = D / 2 + g["t"] + d * g["stub_d"]
root = Path("work")


def put(c, key, body, kind="dictionary"):
    p = c / key
    p.parent.mkdir(exist_ok=True, parents=True)
    p.write_text(
        f"FoamFile\n{{ version 2.0; format ascii; class {kind}; object {p.name}; }}\n"
        + body
        + "\n"
    )


def run(c, cmd):
    with (c / ("log." + cmd.split()[0])).open("w") as f:
        subprocess.run(
            cmd.split(),
            cwd=c,
            env={**os.environ, "PWD": str(c.resolve())},
            stdout=f,
            stderr=subprocess.STDOUT,
            check=True,
        )


def mesh(level):
    c = root / level
    h = D / {"coarse": 9, "medium": 12, "fine": 16}[level]
    n = math.ceil((a + b) / h) + 3
    m = math.ceil(2 * (z + h) / h)
    h = (a + b) / (n - 3)
    X = -a - h * 1.5
    Y = -m * h / 2
    pts = " ".join(
        f"({X + i * n * h} {Y + j * m * h} {Y + k * m * h})"
        for k in [0, 1]
        for i, j in [(0, 0), (1, 0), (1, 1), (0, 1)]
    )
    put(
        c,
        "system/blockMeshDict",
        f"vertices ({pts}); blocks (hex (0 1 2 3 4 5 6 7) ({n} {m} {m}) simpleGrading (1 1 1)); boundary ();",
    )
    put(
        c,
        "system/controlDict",
        "writePrecision 12; application simpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 500; deltaT 1; writeControl timeStep; writeInterval 100;",
    )
    put(
        c,
        "system/fvSchemes",
        "ddtSchemes {default steadyState;} gradSchemes {default Gauss linear;} divSchemes {default none;} laplacianSchemes {default Gauss linear corrected;} interpolationSchemes {default linear;} snGradSchemes {default corrected;}",
    )
    put(c, "system/fvSolution", "solvers {}")
    (c / "constant/triSurface").mkdir(parents=True, exist_ok=True)
    shutil.copy("cad/pipe.stl", c / "constant/triSurface")
    w = d * 1.15
    put(
        c,
        "system/snappyHexMeshDict",
        Path("cases/template/snappyHexMeshDict")
        .read_text()
        .replace("@lo", f"({-w} {-w} {D / 2 - w})")
        .replace("@hi", f"({w} {w} {z + d})"),
    )
    for cmd in ["blockMesh", "snappyHexMesh -overwrite", "checkMesh"]:
        run(c, cmd)


if __name__ == "__main__" and sys.argv[1] == "mesh":
    mesh(sys.argv[2])


def schemes(c, transient=False):
    put(
        c,
        "system/fvSchemes",
        Path("cases/template/fvSchemes")
        .read_text()
        .replace("@time", "Euler" if transient else "steadyState")
        .replace("@bounded", "" if transient else "bounded"),
    )
    put(
        c,
        "system/fvSolution",
        Path("cases/template/fvSolution").read_text()
        + (
            ""
            if transient
            else 'relaxationFactors { fields {p 0.25;} equations {".*" 0.65;} }'
        ),
    )


def monitors(phi="phi"):
    s = "functions {\n"
    for patch in ["inlet", "outlet", "leak"]:
        s += f"""Q_{patch} {{ type surfaceFieldValue; libs (fieldFunctionObjects); regionType patch; name {patch}; operation sum; fields ({phi}); writeFields false; writeControl timeStep; writeInterval 5; }}\n"""
    s += "Pin { type surfaceFieldValue; libs (fieldFunctionObjects); regionType patch; name inlet; operation areaAverage; fields (p); writeFields false; writeControl timeStep; writeInterval 5; }\n"
    if phi == "phi":
        s += "yPlus { type yPlus; libs (fieldFunctionObjects); writeControl writeTime; }\n"
    return s + "}"


def fields(c, u, model):
    K = 1.5 * (0.05 * u) ** 2
    for key, dim, val, wall in [
        ("U", "0 1 -1", f"({u} 0 0)", "noSlip"),
        ("p", "0 2 -2", 0, "zeroGradient"),
        ("k", "0 2 -2", K, "kqRWallFunction"),
        ("nut", "0 2 -1", 1e-5, "nutkWallFunction"),
        ("omega", "0 0 -1", K**0.5 / 0.09**0.25 / (0.07 * D), "omegaWallFunction")
        if model == "kOmegaSST"
        else (
            "epsilon",
            "0 2 -3",
            0.09**0.75 * K**1.5 / (0.07 * D),
            "epsilonWallFunction",
        ),
    ]:
        body = f"dimensions [{dim} 0 0 0 0];\ninternalField uniform {val};\nboundaryField\n{{\n"
        for patch in ["inlet", "outlet", "wall", "leak"]:
            t = "fixedValue" if patch == "inlet" else "inletOutlet"
            v = val
            if key == "nut":
                t = "calculated"
            if key == "U" and patch != "inlet":
                t = "pressureInletOutletVelocity"
            if key == "p":
                t = "zeroGradient" if patch == "inlet" else "fixedValue"
                if patch == "leak":
                    v = -g["pressure"] / g["rho"]
            if patch == "wall":
                t = wall
            body += (
                f"{patch} {{ type {t}; value uniform {v}; inletValue uniform {v}; }}\n"
            )
        put(
            c,
            "0/" + key,
            body + "}",
            "volVectorField" if key == "U" else "volScalarField",
        )
    put(c, "constant/transportProperties", f"transportModel Newtonian; nu {g['nu']};")
    put(
        c,
        "constant/turbulenceProperties",
        f"simulationType RAS; RAS {{ RASModel {model}; turbulence on; printCoeffs on; }}",
    )


def steady(name, level, u, model="kOmegaSST"):
    c = root / name
    if c != root / level:
        shutil.copytree(
            root / level / "constant/polyMesh",
            c / "constant/polyMesh",
            dirs_exist_ok=True,
        )
    schemes(c)
    fields(c, u, model)
    put(
        c,
        "system/controlDict",
        "writePrecision 12; application simpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 600; deltaT 1; writeControl timeStep; writeInterval 200;\n"
        + monitors(),
    )
    run(c, "simpleFoam")
    run(c, "postProcess -func writeCellCentres -latestTime")


jobs = [
    ("medium", "medium", 1.0),
    ("fine", "fine", 1.0),
    ("coarse", "coarse", 1.0),
    ("ke", "medium", 1.0, "realizableKE"),
    ("slow", "medium", 0.3),
    ("fast", "medium", 2.0),
]
if __name__ == "__main__" and sys.argv[1] == "steady":
    from concurrent.futures import ThreadPoolExecutor

    with ThreadPoolExecutor(6) as pool:
        list(pool.map(lambda j: steady(*j), jobs))


def warm_slow():
    c = root / "slowWarm"
    shutil.copytree(root / "slow" / "system", c / "system", dirs_exist_ok=True)
    shutil.copytree(root / "slow" / "constant", c / "constant", dirs_exist_ok=True)
    fields(c, 0.3, "kOmegaSST")
    for p in (c / "0").iterdir():
        old = (root / "medium" / "400" / p.name).read_text()
        p.write_text(
            old.split("boundaryField")[0]
            + "boundaryField"
            + p.read_text().split("boundaryField")[1]
        )
    run(c, "simpleFoam")
    run(c, "postProcess -func writeCellCentres -latestTime")


if __name__ == "__main__" and sys.argv[1] == "warm":
    warm_slow()
