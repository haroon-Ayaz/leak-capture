import math

import numpy as np
import pytest

from post.metrics import capture, events, gci, imbalance, injection, settling, stokes


def test_same_window_counts():
    log = "Time = 0.1\n  - parcels added = 20\nTime = 0.2\n  - parcels added = 45\n"
    t, n = injection(log)
    assert capture(t, n, np.array([0.1, 0.15, 0.2, 0.21]), 0.1, 0.2) == (2, 25, 0.08)
    with pytest.raises(ValueError):
        capture(t, n, np.array([]), 0.1, 0.1)
    with pytest.raises(ValueError):
        injection(log + "Time = 0.3\n")


def test_hits(tmp_path):
    p = tmp_path / "postProcessing/lagrangian/kinematicCloud/hits/0.75"
    p.mkdir(parents=True)
    (p / "leak.dat").write_text("# Time Proc\n0.221 0 (1 2 3)\n0.221 1 (4 5 6)\n")
    assert events(tmp_path, "leak").tolist() == [0.221, 0.221]


def test_sign():
    assert imbalance(-1, 0.97, 0.03) < 1e-10
    assert imbalance(-1, 0.97, -0.03) == pytest.approx(6)


def test_scaling():
    st = stokes(1200, 0.0002, 18, 0.001, 0.003)
    assert st == pytest.approx(16)
    assert stokes(1200, 0.0004, 18, 0.001, 0.003) == pytest.approx(4 * st)


def test_gci():
    p, g = gci(1.16, 1.04, 1.01, 2)
    assert p == pytest.approx(2)
    assert g == pytest.approx(1.25 / 1.01)
    assert math.isnan(gci(1, 2, 1)[0])


def test_settling():
    assert settling(0.00005, 1200, 1000, 0.001, 9.81, False) == pytest.approx(0.0002725)
    assert settling(0.0005, 1200, 1000, 0.001, 9.81, True) == pytest.approx(
        0.016597, rel=1e-4
    )
