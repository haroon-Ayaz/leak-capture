"""Match time step and volume coupling across loadings at the central flow speed."""

import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from sweep import case

sys.path.insert(0, str(Path("post").resolve()))
from collect import summarize
from metrics import readtable, table


def control(um):
    name = f"control{um}"
    p = Path("work") / name
    if not (p / "stats.json").exists():
        case(name, 1.0, um, "low", 0.001, 3.0, filtered=True)
    water = next(r for r in readtable("results/water.csv") if r["case"] == "medium")
    return summarize(p, water)


if __name__ == "__main__":
    with ThreadPoolExecutor(4) as pool:
        table("controls", list(pool.map(control, [200, 50, 500, 1000])))
