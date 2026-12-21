# leak-capture

**How much of a particle dose makes the turn into a small leak?**

![FreeCAD model of the water domain, with a small leak at the top of a horizontal pipe](results/figures/geometry.png)

At **1 m/s**, the leak took **1.576% of the water**. With a dilute feed, it captured **1.322% of the 50 µm particles** and **0.411% of the 200 µm particles** in the measurement window. Those fractions come from a numerical study. **There is no experimental validation.**

[Case data](results/sweep.csv) · [Column guide](results/README.md) · [Time histories](results/history.csv) · [Verification](results/checks.csv) · [CAD](cad/) · [Reproduce the study](#reproduce-the-study)

## Why a small hole is difficult to reach

My reading of the problem is that the particle must first arrive near the top of the pipe, then turn into a much faster stream before the main current carries it past. A long approach helps a small particle follow the water. It also gives a heavier particle more time to settle away from the opening. That makes a slower main flow an interesting test.

![Capture versus diameter for the two volume loadings](results/figures/diameter.png)

### Fraction of the incoming dose leaving through the leak

| Feed | Main speed | 50 µm | 200 µm | 500 µm | 1,000 µm |
|---|---:|---:|---:|---:|---:|
| Dilute | 0.3 m/s | 4.633 | 0.267 | 0.000 | 0.000 |
| Dilute | 1 m/s | 1.322 | 0.411 | 0.000 | 0.000 |
| Dilute | 2 m/s | 0.633 | 0.250 | 0.000 | 0.000 |
| Higher | 0.3 m/s | 3.900 | 3.478 | 0.117 | 0.000 |
| Higher | 1 m/s | 1.317 | 1.067 | 0.361 | 0.000 |
| Higher | 2 m/s | 0.622 | 0.544 | 0.206 | 0.033 |

Each entry is a percentage. A zero means **no observed exits in the window**. At the slowest speed all 36,000 large dilute parcels were still upstream of the hole at the nominal stop time. A longer trial diverged and its retry was stopped early. Both are excluded. This is why the [retained inventory](results/retention.csv) matters.

- **Size and speed.** For dilute 50 µm particles, increasing speed from 0.3 to 2 m/s reduced capture from 4.633% to 0.633%. At 200 µm the middle speed gave the highest dilute capture. That difference is small compared with sampling and model uncertainty.
- **Loading.** At 1 m/s and 200 µm the higher feed gave 1.067%. The [dilute control with matching step and filter](results/controls.csv) gave 0.411%. The stronger feed requires spatial averaging and smaller time steps. A direct comparison across the whole matrix mixes those numerical changes with the physical loading effect.
- **Buildup.** The mean particle volume fraction in the near-hole box was 0.007725 for 50 µm at 1 m/s under the higher feed. The corresponding fluid discharge was 99.65% of open-hole flow. These are occupancy and discharge diagnostics. Rebounding particles cannot form a permanent deposit here.

## Where the captured particles came from

![Inlet cross-section showing which starting locations feed the hole](results/figures/inlet.png)

The gold area marks launch positions that feed the leak in a separate CUDA calculation. The upper row shows the capture region shrinking as the main flow speeds up. The lower row shows why a small change in settling can matter. Only a narrow band of starting positions can reach the opening.

![Selected near-hole trajectories from a separate fixed-field CUDA calculation](results/figures/tracks.png)

The two GPU studies answer different questions. The [inlet calculation](results/inlet.csv) launches uniformly by disk area into a fixed OpenFOAM velocity field. The [local calculation](results/gpu.csv) starts just 15 mm before the opening and deliberately samples near the crown. A large particle released there can still turn into the hole even if virtually none arrive there from the inlet. The drawings select trajectories by outcome, so line density has no statistical meaning.

Both use trilinear interpolation on resampled grids, spherical drag, buoyant gravity and wall rebound. They omit feedback and packing. At 1 m/s and 50 µm the shorter-step inlet calculation gave 1.452% versus 1.322% for dilute MPPIC. [Compare every size and speed](results/comparison.csv). Incomplete tracks count in the denominator. Neither calculation supplies experimental evidence.

## Do the curves collapse?

![Capture plotted against the Stokes number and the velocity ratio](results/figures/dimensionless.png)

Define the nominal jet speed as Uⱼ = Qleak / (πd²/4), the hole Stokes number as **St = ρₚ dₚ² Uⱼ / (18 μ d)** and the velocity ratio as **R = Uⱼ / Umain**.

**No clear single-curve collapse.** Similar St values give different capture at different main speeds. At a similar velocity ratio, different diameters still separate. The matrix samples a single pipe and hole geometry, so it cannot establish transfer to another pipe size. St here uses the Stokes relaxation time as a scale. The actual drag law includes finite-Reynolds-number corrections.

## What the solver actually counted

The inlet injects equal-weight parcels within each monodisperse run. A parcel can carry a fractional statistical weight in a dilute calculation. For a given run the weight cancels when dividing leak exits by injections. The numerator and denominator use the same clock interval, so this is a flux ratio, not a cohort survival probability.

| Main speed | Measurement window | Injections per window |
|---:|---:|---:|
| 0.3 m/s | 5–10 s | 18,000 |
| 1 m/s | 1.5–3 s | 18,000 |
| 2 m/s | 0.75–1.5 s | 18,000 |

![Startup histories for two particle sizes at the central speed](results/figures/window.png)

The dotted lines mark the window means. I compared the first and second halves of each window. A difference larger than both the repeat spread and twice the estimated binomial standard error flags possible drift. 0 of 24 cases triggered the flag. A zero count does not prove stationarity. [Counts by interval](results/history.csv) include the startup period.

At 1 m/s, changing the injection seed changed capture by 0.061 percentage points at 50 µm and 0.028 at 200 µm. Each bar uses the larger absolute difference. This shared proxy does not estimate a confidence interval or account for discretization. [Repeat runs](results/repeats.csv).

## Verification

![Section through the snappyHexMesh grid and the SST water velocity](results/figures/slice.png)

| Check | Measured | Interpretation |
|---|---:|---|
| checkMesh | All grids | PASS |
| Worst water imbalance | 0.003069% | PASS · below 0.5% |
| Worst particle mass imbalance | 1.826e-08% | PASS · below 1% |
| 50 µm settling · Stokes | 0.7739% | PASS · below 2% |
| 500 µm settling · Schiller–Naumann | 0.00107% | PASS · below 2% |
| Mesh independence | See GCI below | Unresolved |
| Raw particle occupancy | Above packing limit | FAIL · cell-scale interpretation |

The settling box starts with still water and one parcel. Packing and damping are disabled for that check. At the smaller size Reₚ = 0.0135. At the larger size Reₚ = 8.30, and the reference solves the Schiller–Naumann force balance iteratively. The same dilute drag correlation appears in the solver, so this checks implementation consistency. [Settling data](results/settling.csv).

### Water balance and the orifice estimate

The ideal flow A√(2Δp/ρ) is 0.1731 L/s. The medium mesh gives 0.1234 L/s and an implied **Cd = 0.713** using the nominal bore area. I did not tune Cd. The [engineering guide](https://martincontrol.com/wp-content/uploads/2024/04/Honeywell-Engineering-Guide.pdf#page=6) gives reference values of 0.60 for a sharp edge and 0.82 for a short pipe. A [hydraulics reference](https://rskr.irimee.in/sites/default/files/Hydraulics.pdf#page=14) gives 0.855 for an external mouthpiece. Those are geometry-dependent comparisons. The modeled stub is a confined continuation of the bore, so a free jet would have different losses.

### Mesh and closure sensitivity

| Grid / closure | Cells | Leak (L/s) | Pipe Δp (Pa) | Wall y⁺ min / mean / max | Near-hole speed (m/s) |
|---|---:|---:|---:|---:|---:|
| Coarse SST | 17,036 | 0.12093 | 142.511 | 3.2 / 67.6 / 147.3 | 3.553 |
| Medium SST | 38,040 | 0.12341 | 138.317 | 1.3 / 49.3 / 63.6 | 3.037 |
| Fine SST | 81,344 | 0.12576 | 138.236 | 3.1 / 40.1 / 59.7 | 3.187 |
| Medium k–ε | 38,040 | 0.12315 | 138.623 | 1.2 / 49.5 / 90.4 | 3.026 |

The pressure drop is from the area-averaged inlet pressure to the main outlet. Mean speed is an unweighted cell-centre statistic in a 6 mm box immediately below the hole. Changing SST to realizable k–ε changed discharge by -0.207% and the local vector field by 2.45% in relative L² norm. Wall functions span a wide y⁺ range here. [Water data](results/water.csv) · [Coarse log](results/coarse.checkMesh.txt) · [Medium log](results/medium.checkMesh.txt) · [Fine log](results/fine.checkMesh.txt)

| Quantity | Observed order | Fine-grid GCI | First-order sensitivity |
|---|---:|---:|---:|
| Leak flow | 0.167 | 47.65% | 7.022% |
| Pipe Δp | 13.696 | 0.001462% | 0.221% |

**Mesh independence remains unproven.** The [Roache-style GCI](https://www.grc.nasa.gov/www/wind/TFAWS2007/Conducting-Reporting.pdf#page=25) uses a nominal spacing ratio of 4/3 and safety factor 1.25. Snapping and layer coverage change with the mesh. The small apparent order for discharge inflates its GCI. The implausibly high pressure order makes its tiny GCI unreliable. The last column fixes the order at unity to show how sensitive the inference is.

### Numerical limits that matter here

- **Local resolution.** The largest raw parcel volume divided by cell volume was 753.5. A raw occupancy above unity is nonphysical. In the higher-feed runs I distribute particle volume, momentum exchange and drag coefficients across 8 mm bins near the leak. The carrier fraction also uses a temporal blend of 0.05. The implicit packing stress uses the filtered fraction. This keeps the solver running but leaves the local concentration unresolved. The CSV keeps the raw zone average and the filtered carrier deficit separately.
- **Time resolution.** The maximum local carrier Courant number reached 1,772 despite a much smaller domain average. The particle tracker substeps at a parcel Courant limit of 0.5. The optional time refinement series was stopped before completion. Large local values limit how confidently the transient jet can be interpreted.
- **Scope.** One round hole, one orientation, spherical particles, prescribed pressures, no adhesion, no evolving bed and no resolved particle contacts. The higher feed is a numerical loading contrast. An early 5% feed diverged and is excluded. This project does not establish accuracy in the dense limit.

## When is a porous model needed?

Once solids fill the wall thickness, the hydraulic resistance of the bed becomes a separate input. With a prescribed plug, the simulated discharge ranged from **0.292% to 10.353% of the open flow** at the reference main speed. A patch exit counter cannot predict this resistance.

![Discharge through the filled bore versus bed permeability](results/figures/plug.png)

The [single-phase study](results/plug.csv) fills only the wall bore. I used `explicitPorositySource` with isotropic Darcy–Forchheimer resistance. Permeability follows Kozeny–Carman, K = dₚ² ε³ / [180 (1 − ε)²]. The inertial coefficient follows the [packed-bed Ergun term](https://neutrium.net/articles/fluid-flow/pressure-drop-through-a-packed-bed/), with the OpenFOAM half-factor included. Porosity spans 0.35 to 0.45. Grain size changes both terms, so permeability alone does not explain every difference. With only a few large grains across the bore the continuum assumption is particularly weak. These cases prescribe a bed and cannot tell us whether or when a seal forms.

## Assumptions and implementation

| Item | Setting |
|---|---|
| Pipe | 100 mm internal diameter, 8 mm wall, 10D upstream and 5D downstream. The hole is at the axial origin on top. |
| Defect | 3 mm diameter, 15 mm exterior stub after the wall. The [FreeCAD script](cad/build_pipe.py) exports the [fluid STEP](cad/pipe.step), [wall STEP](cad/wall.step) and [four-region STL](cad/pipe.stl). |
| Water | About 20 °C, ρ = 1,000 kg/m³, ν = 10⁻⁶ m²/s. Main outlet 3 bar gauge and leak outlet atmospheric. The solver shifts the pressure reference to the main outlet. |
| Carrier | Uniform inlet velocity, no-slip wall, pressure outlets. Steady simpleFoam with k–ω SST and a realizable k–ε comparison. Inlet turbulence intensity 5%, length scale 0.07D. Two requested wall layers with wall functions. |
| Solids | Density 1,200 kg/m³. Gravity −9.81 m/s² vertically. Volume feed ratios 10⁻⁷ and 0.005 relative to nominal water flow. Injection rate scales with speed at 12,000 parcels/s per m/s. |
| Particle models | Ergun–Wen–Yu drag, implicit Harris–Crighton packing, packed fraction 0.63, relaxation damping with a non-equilibrium time scale. No stochastic dispersion. Rebound coefficient 0.9, no tangential loss. Escape at leak and outlet. Inlet returns logged separately. |
| Sampling | The lip zone spans ±6 mm axially and laterally, from 44 to 50 mm above the axis. The pressure and flow monitors sample every fifth step. The higher feed at 0.3 m/s and 50 µm needed a smaller step after a late instability. |
| Inputs and compute | [Run manifest](results/run.json), [configuration](config/) and [per-case timing](results/sweep.csv). |

I use [OpenCFD's MPPICFoam](https://api.openfoam.com/2312/group__grpLagrangianSolvers.html) as the closest OpenFOAM analogue here to a dense discrete phase model. It represents collective particle stresses without tracking every collision. The production executable is a **modified v2312 build**, compiled from the installed source by [build_solver.sh](run/build_solver.sh). It uses hydrostatic-reduced carrier pressure while retaining parcel buoyancy, exposes a reproducible seed offset and adds the [higher-feed filter](cases/template/filter.H). Patch events use the v2312 cloud function named `particlePostProcessing`. The project does not include a separate Euler–Euler solution.

## How I would validate this

**No experimental validation has been performed.** A [published suspension study at an asymmetric T-junction](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/abs/suspension-flow-through-an-asymmetric-tjunction/60BBE50D1B79E53F0E289993A06C63E3) also distinguishes the bulk split from the particle split. Its branches carry comparable flow, whereas only 1.576% of the water leaves this pipe at the reference speed. The geometry and regimes differ too much for a numerical validation claim.

I would run the dilute 50 µm feed at each of the three simulated speeds in a transparent pump loop with the same drilled top hole. I would meter both water outlets, collect and weigh dried solids from each stream, recover retained material and film the turn at high frame rate. Replicates would quantify sampling scatter. The first comparison would be water discharge, then the time-resolved particle split and the retained mass.

## Reproduce the study

I ran OpenCFD 2312.260127-2 inside a RunPod Ubuntu 22.04 container with an AMD EPYC 9554, a quota of 13.6 CPU cores and an RTX 5090. The 24 coupled cases used 2 MPI ranks each, with up to 6 cases in parallel. Per-case wall time including decomposition ranged from 144 to 893 seconds. The CPU solvers ran alongside CUDA post-processing, which traced 153,661,440 paths across both studies including step refinements and used up to 30,999 MiB of device memory. [GPU telemetry](results/device.csv) covers the inlet study.

### Inspect and rebuild the figures

The published tables, mesh section and trajectory samples support an offline audit. From the repository root run

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
make test figures report PY=python
```

### Run the CFD

Use a native Linux x86-64 host for the sweep. The Dockerfile installs the same OpenCFD package used on the pod. The original run used [this installation script](run/install.sh) inside the pod image. The separate Dockerfile has not been built on the authoring machine.

```sh
docker build --platform linux/amd64 -t leak-capture .
docker run --rm --platform linux/amd64 -v "$PWD:/project" leak-capture make verify
docker run --rm --platform linux/amd64 -v "$PWD:/project" leak-capture make sweep JOBS=6
docker run --rm --platform linux/amd64 -v "$PWD:/project" leak-capture make sensitivity
docker run --rm --platform linux/amd64 -v "$PWD:/project" leak-capture make plug
```

Use a fresh checkout for a new study. The targets `make geometry`, `make mesh`, `make single-phase`, `make verify` and `make sweep` build missing prerequisites. FreeCAD runs headlessly through its Python modules. The slow water case uses a warm start from the reference flow after a uniform start produced reversed discharge. `make sensitivity` adds time refinement, matched-filter controls and an extended slow-flow case. Work directories and raw MPI fields stay local.

### Optional CUDA replay

Use the [recorded GPU environment](results/run.json) with CuPy and SciPy installed. Run `make gpu` followed by `make figures report`. The trajectory kernels and plotting bounds assume the supplied geometry. They are separate from the CFD solver. Both CUDA studies allocate histories according to free device memory. Set `TRACERS=262144` for a smaller batch. The count must be a multiple of 256. Exact event counts can vary with GPU memory, mesh partition and software build.
