"""Regression checks for the portable scientific artifacts."""

import csv
import json
from pathlib import Path

import numpy as np
import yaml


def test_recorded_settings():
    cfg = json.loads(Path("results/run.json").read_text())
    for name in ("geometry", "particles", "sweep"):
        assert cfg[name] == yaml.safe_load(Path(f"config/{name}.yaml").read_text())


def test_inlet_maps():
    for r in csv.DictReader(Path("results/inlet.csv").read_text().splitlines()):
        p = "results/inlet_{case}_{um}_{step_scale}.npz".format(**r)
        with np.load(p) as data:
            assert data["hits"].sum() == int(r["leak"])
            assert data["total"].sum() == int(r["launched"])
            assert data["unresolved"].sum() == int(r["unfinished"])
            assert np.all(data["hits"] <= data["total"])


def test_cad():
    stl = Path("cad/pipe.stl").read_text()
    assert {
        line.split()[1] for line in stl.splitlines() if line.startswith("solid ")
    } == {"inlet", "outlet", "wall", "leak"}
    for step in ["pipe", "wall"]:
        assert "MANIFOLD_SOLID_BREP" in Path(f"cad/{step}.step").read_text()


def test_plane():
    with np.load("results/plane.npz") as cut:
        assert cut["segments"].shape[1:] == (2, 2)
        assert np.nanmax(cut["speed"]) > 0
