SHELL := /bin/bash
.ONESHELL:
.SHELLFLAGS := -ec
export OPENBLAS_NUM_THREADS := 1
export OMPI_ALLOW_RUN_AS_ROOT := 1
export OMPI_ALLOW_RUN_AS_ROOT_CONFIRM := 1
FOAM ?= /usr/lib/openfoam/openfoam2312/etc/bashrc
PY ?= python3
LOAD = set +e; source "$(FOAM)"; set -e
.PHONY: geometry mesh single-phase verify sweep figures gpu test report
geometry: work/.geometry
work/.geometry: cad/build_pipe.py config/geometry.yaml
	mkdir -p work results/figures
	"$(PY)" cad/build_pipe.py
	touch $@
mesh: work/.mesh
work/.mesh: work/.geometry run/flow.py cases/template/snappyHexMeshDict
	$(LOAD)
	pids=()
	for level in coarse medium fine; do
	    "$(PY)" run/flow.py mesh $$level &
	    pids+=($$!)
	done
	for pid in "$${pids[@]}"; do wait $$pid; done
	touch $@
single-phase: work/.water
work/.water: work/.mesh cases/template/fvSchemes cases/template/fvSolution
	$(LOAD)
	"$(PY)" run/flow.py steady
	"$(PY)" run/flow.py warm
	touch $@
work/.solver: run/build_solver.sh cases/template/filter.H cases/template/register.C
	$(LOAD)
	bash run/build_solver.sh
	touch $@
verify: work/.verify
work/.verify: work/.water work/.solver run/settle.py run/sweep.py config/particles.yaml cases/template/kinematicCloudProperties post/metrics.py post/verify.py
	$(LOAD)
	"$(PY)" run/settle.py
	"$(PY)" post/verify.py
	touch $@
sweep: work/.sweep
work/.sweep: work/.verify config/sweep.yaml run/repeats.py post/collect.py post/history.py post/retention.py post/audit.py
	$(LOAD)
	"$(PY)" run/sweep.py
	"$(PY)" run/repeats.py
	"$(PY)" post/collect.py
	"$(PY)" post/retention.py
	"$(PY)" post/history.py
	"$(PY)" post/audit.py
	touch $@
gpu: work/.water
	python3 post/gpu.py
	python3 post/inlet.py
figures:
	"$(PY)" post/visuals.py
	"$(PY)" post/plots.py
	"$(PY)" post/map.py
	"$(PY)" post/evolution.py
	if [[ -f results/plug.csv ]]; then "$(PY)" post/bed.py; fi
report:
	"$(PY)" post/audit.py
	"$(PY)" post/report.py
test:
	"$(PY)" -m pytest -q

.PHONY: sensitivity
sensitivity: work/.sweep
	$(LOAD)
	"$(PY)" run/time_check.py &
	probe=$$!
	"$(PY)" run/controls.py
	"$(PY)" run/extension.py
	wait $$probe

.PHONY: plug
plug: work/.water
	$(LOAD)
	"$(PY)" run/plug.py
	"$(PY)" post/bed.py
