"""Prescribed saturated bed in the wall bore, with inertial packed-bed drag."""

import shutil
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from flow import D, config, d, g, put, root, run

sys.path.insert(0, str(Path("post").resolve()))
import numpy as np
from metrics import imbalance, monitor, table


def solve(row):
    um, eps = row
    dp = um * 1e-6
    perm = dp**2 * eps**3 / (180 * (1 - eps) ** 2)
    drag = 3.5 * (1 - eps) / (dp * eps**3)
    c = root / f"bed_{um}_{eps}"
    src = root / "medium"
    for folder in ("system", "constant"):
        shutil.copytree(src / folder, c / folder, dirs_exist_ok=True)
    (c / "0").mkdir(exist_ok=True)
    for f in ["U", "p", "k", "omega", "nut", "phi"]:
        shutil.copy(src / "600" / f, c / "0" / f)
    put(
        c,
        "system/topoSetDict",
        f"""actions
    (
       {{name bed; type cellSet; action new; source boxToCell; box ({-d} {-d} {D / 2}) ({d} {d} {D / 2 + g["t"]});}}
       {{name bed; type cellZoneSet; action new; source setToCellZone; set bed;}}
    );""",
    )
    put(
        c,
        "constant/fvOptions",
        f"""bedDrag
    {{
        type explicitPorositySource;
        active true;
        explicitPorositySourceCoeffs
        {{
            type DarcyForchheimer;
            selectionMode cellZone;
            cellZone bed;
            DarcyForchheimerCoeffs
            {{
                d d [0 -2 0 0 0 0 0] ({1 / perm} {1 / perm} {1 / perm});
                f f [0 -1 0 0 0 0 0] ({drag} {drag} {drag});
                coordinateSystem {{ origin (0 0 0); e1 (1 0 0); e2 (0 1 0); }}
            }}
        }}
    }}""",
    )
    run(c, "topoSet")
    run(c, "simpleFoam")
    q = monitor(c, "Q_leak")[:, 1]
    balance = imbalance(
        *[monitor(c, "Q_" + k)[-1, 1] for k in ["inlet", "outlet", "leak"]]
    )
    ratio = q[-1] / monitor(src, "Q_leak")[-1, 1]
    spread = 100 * np.ptp(q[-10:]) / abs(q[-1])
    if not 0 < ratio < 1 or balance >= 0.5 or spread >= 2:
        raise ValueError((c, ratio, balance, spread))
    return {
        "um": um,
        "porosity": eps,
        "K_m2": perm,
        "forchheimer_m_inv": drag,
        "Q": q[-1],
        "ratio": ratio,
        "imbalance_pct": balance,
        "last50_range_pct": spread,
    }


if __name__ == "__main__":
    with ThreadPoolExecutor(9) as pool:
        cases = [
            (um, eps)
            for um in config("sweep")["diameter_um"]
            for eps in [0.35, 0.4, 0.45]
        ]
        table("plug", list(pool.map(solve, cases)))
