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
