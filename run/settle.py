from flow import put, root, run
from sweep import cloud


def settle(um):
    c = root / f"settle{um}"
    dt = 1e-5 if um == 50 else 0.0005
    put(
        c,
        "system/controlDict",
        f"application leakMPPICFoam; startFrom startTime; startTime 0; stopAt endTime; endTime {400 * dt}; deltaT {dt}; writeControl timeStep; writeInterval 100; writePrecision 12;",
    )
    put(
        c,
        "system/blockMeshDict",
        """scale 0.01;
    vertices ((0 0 0)(6 0 0)(6 6 0)(0 6 0)(0 0 12)(6 0 12)(6 6 12)(0 6 12));
    blocks (hex (0 1 2 3 4 5 6 7) (6 6 12) simpleGrading (1 1 1));
    boundary (wall { type wall; faces ((0 3 2 1)(4 5 6 7)(0 1 5 4)(1 2 6 5)(2 3 7 6)(3 0 4 7)); });""",
    )
    cloud(
        c,
        um * 1e-6,
        'type manualInjection; positionsFile "kinematicCloudPositions"; U0 (0 0 0);',
        1,
    )
    prop = c / "constant/kinematicCloudProperties"
    prop.write_text(
        prop.read_text()
        .split("cloudFunctions")[0]
        .replace("packingModel implicit", "packingModel none")
        .replace("dampingModel relaxation", "dampingModel none")
        .replace('"(leak|inlet|outlet)" { type escape; }', "")
        + "cloudFunctions {}"
    )
    put(
        c,
        "constant/kinematicCloudPositions",
        "1\n( (0.031 0.031 0.085) )",
        "vectorField",
    )
    put(c, "constant/turbulenceProperties.water", "simulationType laminar;")
    put(
        c,
        "0/U.water",
        "dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0); boundaryField { wall { type noSlip; } }",
        "volVectorField",
    )
    put(
        c,
        "0/p",
        "dimensions [0 2 -2 0 0 0 0]; internalField uniform 0; boundaryField { wall { type zeroGradient; } }",
        "volScalarField",
    )
    sol = c / "system/fvSolution"
    sol.write_text(
        sol.read_text().replace("PIMPLE {", "PIMPLE { pRefCell 0; pRefValue 0;")
    )
    run(c, "blockMesh")
    run(c, "leakMPPICFoam")


if __name__ == "__main__":
    for size in [50, 500]:
        settle(size)
