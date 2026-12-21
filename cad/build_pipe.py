"""Run with system python and FreeCAD's library directory on PYTHONPATH."""

import sys

import yaml

sys.path.extend(["/usr/lib/freecad/lib", "/usr/lib/freecad-python3/lib"])
from pathlib import Path

import FreeCAD as App
import Part

V = App.Vector
g = yaml.safe_load(Path("config/geometry.yaml").read_text())
R = g["D"] / 2
r = g["d"] / 2
a, b = [g[k] * 2 * R for k in ("upstream_D", "downstream_D")]
z = R + g["t"] + 2 * r * g["stub_d"]
fluid = Part.makeCylinder(R, a + b, V(-a, 0, 0), V(1, 0, 0)).fuse(
    Part.makeCylinder(r, z)
)
assert fluid.isValid()
fluid.exportStep("cad/pipe.step")
solid = Part.makeCylinder(R + g["t"], a + b, V(-a, 0, 0), V(1, 0, 0)).cut(fluid)
solid.exportStep("cad/wall.step")
from collections import Counter, defaultdict

import MeshPart

mesh = MeshPart.meshFromShape(
    Shape=fluid, LinearDeflection=0.000015, AngularDeflection=0.15, Relative=False
)
pts, tri = mesh.Topology
groups = defaultdict(list)
edges = Counter()
for ids in tri:
    p, q, s = [pts[i] for i in ids]
    for i, j in zip(ids, ids[1:] + ids[:1]):
        edges[tuple(sorted((i, j)))] += 1
    c = (p + q + s) / 3
    name = "wall"
    for dim, val, label in [(0, -a, "inlet"), (0, b, "outlet"), (2, z, "leak")]:
        if all(abs(v[dim] - val) < 1e-7 for v in (p, q, s)):
            name = label
    n = (q - p).cross(s - p)
    n.normalize()
    groups[name].append(
        "facet normal {:g} {:g} {:g}\nouter loop\n".format(*tuple(n))
        + "".join(
            "vertex {:.10g} {:.10g} {:.10g}\n".format(*tuple(v)) for v in (p, q, s)
        )
        + "endloop\nendfacet\n"
    )
print(len(tri), Counter(edges.values()), groups.keys())
assert set(edges.values()) == {2} and len(groups) == 4
with open("cad/pipe.stl", "w") as f:
    for name, faces in groups.items():
        f.write("solid " + name + "\n" + "".join(faces) + "endsolid " + name + "\n")
