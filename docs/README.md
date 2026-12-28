<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Building the WaterWaveBenchmarks.jl manual and web pages

Both the PDF manual (`manual.pdf`) and the searchable HTML and plain-text web pages are generated from one shared source using `WaterWaveDocs`.

## Requirements

Clone [WaterWaveDocs](https://github.com/WaterWaveLab/WaterWaveDocs) beside this repository or export `TOOL` with its absolute path. Follow the tool versions in the `WaterWaveDocs` README (GNU Make, Julia 1.10 or later, Documenter 1.20.0, Pandoc 3.7.0.2 and Typst 0.15.1). Regenerating figures and summary numbers with `make figures` additionally requires Python 3 with NumPy and Matplotlib, and running the independent symbolic verification scripts (`docs/checks/profiles.py` and `docs/checks/analytical.py`) requires `mpmath`.

## Build and check the book and pages

From the `WaterWaveBenchmarks` root directory, prepare `WaterWaveDocs` and the `comparisons` project once, then build and verify the documentation:

```sh
julia --startup-file=no --project=comparisons -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project="${TOOL:-../WaterWaveDocs}" -e 'using Pkg; Pkg.instantiate(; allow_autoprecomp=false)'
make docs
make check
```

## Run tutorials and independent checks

Run all four progressive tutorials directly in Julia:

```sh
make tutorials
```

Run the sixty-digit independent Python formula checks:

```sh
python3 -B docs/checks/profiles.py
python3 -B docs/checks/analytical.py
```
