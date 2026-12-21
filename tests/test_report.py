"""Cross-check the public tables, figures and locally referenced files."""

import csv
import re
from pathlib import Path

import pytest


def rows(name):
    return list(csv.DictReader(Path(f"results/{name}.csv").read_text().splitlines()))


def test_history_reconstructs_exits():
    history = rows("history")
    for r in rows("sweep") + rows("repeats"):
        bins = [b for b in history if b["name"] == r["name"]]
        assert len(bins) == 20
        hits = sum(int(b["leak"]) for b in bins[10:])
        injected = sum(int(b["injected"]) for b in bins[10:])
        assert hits / injected == pytest.approx(float(r["capture"]))
        assert sum(int(b["outlet"]) for b in bins) == int(r["outlet"])


def test_public_files():
    for src in (Path("README.md"), Path("results/README.md")):
        body = src.read_text()
        assert not re.search(r"@\w+@", body)
        for link in re.findall(r"\]\(([^)]+)\)", body):
            if not link.startswith(("https://", "#")):
                assert (src.parent / link).exists(), link
