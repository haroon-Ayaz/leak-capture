"""Render the checked public report directly from the committed numerical evidence."""

import json
import re
from pathlib import Path

from metrics import readtable


def render():
    def data(name):
        return readtable("results/" + name + ".csv")

    def num(r, key):
        return float(r[key])

    cfg = json.loads(Path("results/run.json").read_text())
    cases = data("sweep")

    def case(um, u=1.0, load="low"):
        return next(
            r
            for r in cases
            if int(r["um"]) == um and num(r, "u") == u and r["load"] == load
        )

    def percent(r, key="capture"):
        return f"{100 * num(r, key):.3f}"

    water = {r["case"]: r for r in data("water")}
    values = {r["check"]: float(r["value"]) for r in data("checks")}

    def v(key):
        return values[key]

    m = water["medium"]
    ke = water["ke"]
    q = num(m, "leak")
    hi = case(50, 1, "high")
    slow = next(r for r in data("retention") if r["name"] == "m1000_0.3_low")
    if int(slow["upstream"]) != int(case(1000, 0.3)["injected"]):
        raise ValueError("Review slow-flow interpretation")
    ref = next(r for r in data("comparison") if num(r, "U") == 1 and int(r["um"]) == 50)
    repeats = {int(r["um"]): r for r in data("repeats")}
    table = [
        "| Feed | Main speed | "
        + " | ".join(f"{d:,} µm" for d in cfg["sweep"]["diameter_um"])
        + " |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    windows = []
    for load, title in [("low", "Dilute"), ("high", "Higher")]:
        for u in cfg["sweep"]["U"]:
            table.append(
                f"| {title} | {u:g} m/s | "
                + " | ".join(
                    percent(case(d, u, load)) for d in cfg["sweep"]["diameter_um"]
                )
                + " |"
            )
            r = case(50, u)
            if load == "low":
                windows.append(
                    f"| {u:g} m/s | {float(r['start']):g}–{float(r['end']):g} s | {int(r['window_injected']):,} |"
                )
    water_rows = []
    for key, title in [
        ("coarse", "Coarse SST"),
        ("medium", "Medium SST"),
        ("fine", "Fine SST"),
        ("ke", "Medium k–ε"),
    ]:
        w = water[key]
        ys = " / ".join(f"{num(w, x):.1f}" for x in ["ymin", "ymean", "ymax"])
        water_rows.append(
            f"| {title} | {int(w['cells']):,} | {1000 * num(w, 'leak'):.5f} | {num(w, 'dp'):.3f} | {ys} | {num(w, 'lip_speed'):.3f} |"
        )
    gci = []
    for k, title in [("leak", "Leak flow"), ("dp", "Pipe Δp")]:
        gci.append(
            f"| {title} | {v(k + ' apparent order'):.3f} | {v(k + ' fine GCI'):.4g}% | {v(k + ' fine GCI fixed order'):.3f}% |"
        )
    settling = data("settling")
    worst = max(num(r, "imbalance_pct") for r in water.values())
    mass = v("particle: max mass imbalance")
    checks = []

    def status(title, value, limit):
        checks.append(
            f"| {title} | {value:.4g}% | {'PASS' if value < limit else 'FAIL'} · below {limit:g}% |"
        )

    checks.append(
        "| checkMesh | All grids | "
        + (
            "PASS"
            if all(
                r["status"] == "PASS"
                for r in data("checks")
                if r["check"].endswith(" mesh")
            )
            else "FAIL"
        )
        + " |"
    )
    status("Worst water imbalance", worst, 0.5)
    status("Worst particle mass imbalance", mass, 1.0)
    status("50 µm settling · Stokes", num(settling[0], "error_pct"), 2)
    status("500 µm settling · Schiller–Naumann", num(settling[1], "error_pct"), 2)
    checks += [
        "| Mesh independence | See GCI below | Unresolved |",
        "| Raw particle occupancy | Above packing limit | FAIL · cell-scale interpretation |",
    ]
    compute = cfg["environment"]
    traj = data("gpu") + data("inlet")
    peak_mem = max(int(r["used_MiB"]) for r in traj)
    gpu_runs = sum(int(r["launched"]) for r in traj)
    seconds = [num(r, "wall_s") for r in cases]
    note = f"""I ran OpenCFD {compute["openfoam"]} inside a RunPod {compute["OS"]} container with an {compute["cpu"]}, a quota of {compute["cgroup_cores"]} CPU cores and an {compute["gpu"]}. The {len(cases)} coupled cases used {cases[0]["cores"]} MPI ranks each, with up to {cfg["parameters"]["concurrent_jobs"]} cases in parallel. Per-case wall time including decomposition ranged from {min(seconds):.0f} to {max(seconds):.0f} seconds. The CPU solvers ran alongside CUDA post-processing, which traced {gpu_runs:,} paths across both studies including step refinements and used up to {peak_mem:,} MiB of device memory. [GPU telemetry](results/device.csv) covers the inlet study."""
    ext = ""
    if Path("results/extended.csv").exists():
        r = data("extended")[0]
        ext = f"In a [longer run](results/extended.csv) to {num(r, 'end'):g} s, {int(r['upstream']):,} of {int(r['injected']):,} parcels were upstream at the end and {r['window_leak']} exited through the leak in the later window."
    control = ""
    if Path("results/controls.csv").exists():
        r = next(x for x in data("controls") if int(x["um"]) == 200)
        control = f"The [dilute control with matching step and filter](results/controls.csv) gave {percent(r)}%."
    tc = ""
    if Path("results/time.csv").exists():
        t = data("time")
        tc = (
            "The [time-step check](results/time.csv) at 1 m/s and 50 µm gave "
            + ", ".join(f"{percent(r)}% at {1000 * num(r, 'dt'):g} ms" for r in t)
            + "."
        )
    plug = Path("results/plug.md")
    params = {
        "split": f"{100 * q / abs(num(m, 'inlet')):.3f}",
        "small": percent(case(50)),
        "mid": percent(case(200)),
        "capture_table": "\n".join(table),
        "retained": f"{int(slow['upstream']):,}",
        "extension": ext,
        "slow": percent(case(50, 0.3)),
        "fast": percent(case(50, 2)),
        "higher": percent(case(200, 1, "high")),
        "control": control,
        "lip": f"{num(hi, 'lip_fraction'):.4g}",
        "flow_ratio": f"{num(hi, 'Q_ratio') * 100:.2f}",
        "cuda": percent(ref, "GPU"),
        "windows": "\n".join(windows),
        "drift": f"{int(v('particle: window drift'))} of {len(cases)} cases triggered the flag.",
        "repeat50": percent(repeats[50], "spread"),
        "repeat200": percent(repeats[200], "spread"),
        "checks": "\n".join(checks),
        "smallRe": f"{num(settling[0], 'Re'):.4f}",
        "largeRe": f"{num(settling[1], 'Re'):.2f}",
        "ideal": f"{num(m, 'ideal') * 1000:.4f}",
        "q": f"{q * 1000:.4f}",
        "cd": f"{num(m, 'Cd'):.3f}",
        "water": "\n".join(water_rows),
        "model": f"{100 * (num(ke, 'leak') / q - 1):+.3f}",
        "field": f"{v('near-hole velocity relative L2'):.2f}",
        "gci": "\n".join(gci),
        "peak": f"{max(num(r, 'peak_raw_theta') for r in cases):.1f}",
        "co": f"{max(num(r, 'max_Co') for r in cases):,.0f}",
        "timecheck": tc,
        "plug": plug.read_text().strip() if plug.exists() else "",
        "compute": note,
        "instructions": Path("post/reproduce.md").read_text().strip(),
    }
    return re.sub(
        r"@(\w+)@", lambda x: params[x[1]], Path("post/README.md.in").read_text()
    )


if __name__ == "__main__":
    Path("README.md").write_text(render())
