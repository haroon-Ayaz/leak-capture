"""Independent time-step check at the central speed for the smallest particles."""

import sys
from pathlib import Path

from sweep import case

sys.path.insert(0, str(Path("post").resolve()))
from collect import summarize
from metrics import readtable, table


def compare():
    baseline = next(
        r for r in readtable("results/sweep.csv") if r["name"] == "m50_1.0_low"
    )
    water = next(r for r in readtable("results/water.csv") if r["case"] == "medium")
    rows = [
        {
            "case": baseline["name"],
            "dt": baseline["dt"],
            "capture": baseline["capture"],
            "Q": baseline["Q"],
            "max_Co": baseline["max_Co"],
            "seconds": baseline["wall_s"],
        }
    ]
    for n in [2, 4]:
        name = f"timeRefine{n}"
        if not Path(f"work/{name}/stats.json").exists():
            case(name, 1.0, 50, "low", 0.002 / n, 3.0)
        row = summarize(Path("work") / name, water)
        rows.append(
            {
                "case": name,
                "dt": row["dt"],
                "capture": row["capture"],
                "Q": row["Q"],
                "max_Co": row["max_Co"],
                "seconds": row["wall_s"],
            }
        )
    table("time", rows)


if __name__ == "__main__":
    compare()
