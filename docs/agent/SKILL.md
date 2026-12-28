<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# WaterWaveBenchmarks.jl agent skill

Use this guide when evaluating analytical benchmarks, pricing solvers at equal accuracy, scoring multi-family tables or generating high-precision reference atlases with `WaterWaveBenchmarks.jl` without opening the PDF manual.

## Conventions and limits

- Periodic waves (`wave(name)` or `wave(name, n)`) use Fourier coefficients `fft(u) / n` on odd grids and own their scratch arrays; give each concurrent worker its own wave (`wave(...)` or `deepcopy`).
- Analytical benchmarks (`benchmark(name; T = Float64, kwargs...)`) cover fourteen exact 1D and 2D water-wave problems in `Float32`, `Float64`, `Double64` or `BigFloat`. Every physical parameter and evaluation coordinate or time must be finite; non-finite inputs throw `ArgumentError` or `DomainError` rather than silently returning dry-bed states.
- `reference_atlas(:name; points, times, digits = 50, ...)` evaluates in arbitrary precision with exact rational or integer coordinates (thread-safe on both Julia 1.10 and Julia 1.11+). Passing a pre-built `AnalyticalBenchmark` checks its actual stored precision and refuses to export more digits than the object holds.
- `relative_error(u, v)` scales both fields safely against overflow and underflow and preserves exact differences on integer arrays. `score_methods` and `leave_one_out` preserve extended cost precision (`Float64`, `BigFloat`) so uniform unit rescaling leaves rankings invariant.

## Core call patterns

- **Analytical benchmarks:** `b = benchmark(:stoker_dambreak; h_L = 2.0, h_R = 0.5)`, `domain(b)`, `bathymetry(b, x)`, `evaluate(b, x, t)`, `shoreline(b, t)`, `conserved_quantities(b)`, and `reference_atlas(:isgn_solitary; points = [0, 1], times = [0], digits = 50)`.
- **Time-stepper comparison:** `t = compare(wave(:soliton), LawsonDP54(), ETDRK43(); errors = (1e-3, 1e-6, 1e-9))` and `cost_at(t, 1e-6; cost = :evaluations)` (or `:seconds`).
- **Whole-solver and reversibility benchmarking:** `t = compare_solvers(b, "spectral" => f1, "fd" => f2; settings = [64, 128, 256])`, `time_reversal_benchmark(solver, u0; durations = [1.0, 10.0])`, `score_methods(t, 1e-3; families = ..., cost = :cost)` and `leave_one_out(t, 1e-3; families = ..., cost = :cost)`.

## Tutorials and verification

Four progressive tutorials live in `docs/examples/` (`tut_basin.jl`, `tut_shallow.jl`, `tut_runup_isgn.jl`, `tut_atlas_reversal.jl`) and mirror `https://waterwavelab.org/docs/WaterWaveBenchmarks/tutorials.html`. Verify changes with `julia --startup-file=no --project=test test/runtests.jl` and `make tutorials`.
