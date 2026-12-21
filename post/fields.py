from pathlib import Path

import numpy as np


def vectors(file):
    raw = Path(file).read_text().split("internalField", 1)[1].split(";", 1)[0]
    return np.fromstring(
        raw[raw.index("(") :].replace("(", " ").replace(")", " "), sep=" "
    ).reshape(-1, 3)
