# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
TOOL ?= $(if $(wildcard ../WaterWaveDocs/build.jl),$(abspath ../WaterWaveDocs),$(error Set TOOL to the absolute path of WaterWaveDocs))
JULIA ?= julia
PYTHON ?= python3
export JULIA_LOAD_PATH := @:$(CURDIR):$(CURDIR)/comparisons:@stdlib
export OMP_NUM_THREADS = 1
export OPENBLAS_NUM_THREADS = 1
export JULIA_NUM_THREADS = 1
export RAYON_NUM_THREADS = 1
PAGES = index costs waves analytical solvers tutorials tutorial-basin tutorial-shallow tutorial-runup-isgn tutorial-atlas-reversal models trust first-solver visitor scores repeat problems reference
.NOTPARALLEL:
.PHONY: docs check figures overtaking probes tutorials
docs: figures
	$(JULIA) --startup-file=no -O0 --project="$(TOOL)" "$(TOOL)/build.jl" docs $(PAGES)
check:
	$(JULIA) --startup-file=no -O0 --project="$(TOOL)" "$(TOOL)/build.jl" check $(PAGES)
figures:
	$(JULIA) --startup-file=no -O0 --project=comparisons docs/measure.jl
	$(PYTHON) -B docs/plots/draw.py
tutorials:
	@for f in docs/examples/tut_*.jl; do \
	  echo "=== $$f ==="; \
	  $(JULIA) --startup-file=no --project=. "$$f" || exit 1; \
	done
probes:
	$(JULIA) --startup-file=no -O1 --project=comparisons docs/measure_checks.jl
overtaking:
	$(JULIA) --startup-file=no --project=. docs/overtaking.jl
