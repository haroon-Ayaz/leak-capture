"""Check for delayed arrival of large particles after the nominal slow-flow run."""

import sys
from pathlib import Path

from sweep import case

sys.path.insert(0, str(Path("post").resolve()))
from collect import summarize
from metrics import readtable, table
from retention import positions

if __name__ == "__main__":
    p = Path("work/extended")
    if not (p / "stats.json").exists():
        case("extended", 0.3, 1000, "low", 0.001 / 0.3, 15.0)
    water = next(r for r in readtable("results/water.csv") if r["case"] == "slowWarm")
    row = summarize(p, water)
    pts = positions(p, 15.0)
    row["upstream"] = int((pts[:, 0] < 0).sum())
    row["furthest_x"] = pts[:, 0].max()
    table("extended", [row])
