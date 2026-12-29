<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Public names

Find the call and a working example for each step from setting up a wave to pricing a trial. Every benchmark problem, exact wave formula and numerical benchmarking rule is linked to its primary mathematical source in the bibliography below, spanning water-wave theory ([Whitham1974](@cite); [Lannes2013](@cite)) and numerical integration ([Hairer1993a](@cite); [Hairer2002](@cite)).

## Overview

```@docs
WaterWaveBenchmarks.WaterWaveBenchmarks
```

## Fields and waves

```@docs
BenchmarkWave
wave_names
wave
exact_solution
on_grid
conserved_quantities
```

## Analytical benchmarks

```@docs
AnalyticalBenchmark
benchmark_names
benchmark
domain
bathymetry
evaluate
shoreline
reference_atlas
```

## Measurements and scoring

```@docs
reference
relative_error
equal_steps
compare
compare_solvers
time_reversal_benchmark
cost_at
score_methods
leave_one_out
Table
```
