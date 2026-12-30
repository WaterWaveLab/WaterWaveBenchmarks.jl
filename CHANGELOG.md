<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Changelog

## 0.1.5

Cost interpolation now handles a target whose logarithm rounds to one end
of a nonzero interval. The accuracy test still rejects any error above the
target. The travelling train check now verifies confirmed accuracy, method
ranking and cost on every processor, with byte-for-byte local repeats.

## 0.1.4

- Add eight new static SVG illustrations (`first_crest`, `solitary_difference`, `dam_fronts`, `basin_walls`, `basin_flow`, `bay_contact`, `reversal_forward`, and `reversal_errors`) and five synchronized wave-propagation animations (`first_sign`, `canal_shores`, `basin_nodes`, `bay_runup`, and `reversal_return`) as looping GIFs for the online documentation paired with static multi-panel key-frame SVG montages in the Typst manual across all five tutorials (`first-solver`, `tutorial-shallow`, `tutorial-basin`, `tutorial-runup-isgn`, and `tutorial-atlas-reversal`).
- Include the `first-solver` tutorial directly inside the Typst manual so online and PDF tutorials stay strictly synchronized.

## 0.1.3

- Widen `[compat]` for `WaveTimeSteppers` to `"0.1, 0.2, 0.3"` so `WaterWaveBenchmarks.jl` resolves cleanly alongside `WaveTimeSteppers.jl` `v0.3.0`.

## 0.1.2

- Widen `[compat]` for `WaveTimeSteppers` to `"0.1, 0.2"` so `WaterWaveBenchmarks.jl` resolves cleanly alongside `WaveTimeSteppers.jl` `v0.2.0` (`AGPL-3.0-only`).

## 0.1.1

- Add verified primary bibliographic citations across all public Julia docstrings (`src/**/*.jl`), online pages, tutorials, model catalogue entries, and the 82-page PDF manual (`refs.bib` expanded from 40 to 74 verified works), linked directly to the permanent sidebar Bibliography.
- Include the standard `TagBot` workflow for Julia General registry releases.

## 0.1.0

- List the eighteen available waves with `wave_names`.
- Read about the eight equations behind these waves on the page of models, each with its symbols, laws, exact solutions and source.
- Use `wave` to choose the wave, grid size and numerical precision.
- Inspect the equation, initial state, grid, duration and evaluation counter with `BenchmarkWave`.
- Build a wave of your own from a `SemilinearProblem` with the keywords of `BenchmarkWave`, which counts the calls itself.
- Evaluate any of twelve known solutions at a chosen time with `exact_solution`.
- Recover physical field values from Fourier coefficients with `on_grid`.
- Read the invariants, including total and excess water volumes for linear and Serre waves, with `conserved_quantities`.
- Use `reference` to compare two integrations on one grid and measure the distance to an exact solution when available.
- Use `relative_error` to measure the relative error of one field or the larger of the errors of two fields.
- Measure error and cost for built-in methods or a supplied solver with `compare`.
- Compare an adaptive method at prescribed step counts with `equal_steps`.
- Inspect settings, costs and failures in a `Table` and write the rows as CSV or Markdown.
- Rank methods with `cost_at` by estimated evaluations or time at a target error, separately for each wave and grid, and read the smallest error that each solver reached.
- Read the energy over a full period as `energy` and its average as `mean_energy` for linear and Serre waves.
- Compare thirty-two methods on sixteen waves, including the exponential pairs `ETDRK43()`, `Krogstad43()` and `DingKang43()`.
- Check how the cost changes on finer grids for travelling and disturbed wave trains and a front carried by a current.
- Repeat the whole comparison into a new folder with one command, which reports how far the new counts agree with the saved ones.
- Query fourteen solver-agnostic exact analytical benchmarks in arbitrary floating-point precision (`Float32`, `Float64`, `Double64`, `BigFloat`) with `AnalyticalBenchmark`, `benchmark_names`, `benchmark`, `domain`, `bathymetry`, `evaluate`, `shoreline` and `conserved_quantities`: rectangular tank and 45° V-basin sloshing, Carrier–Greenspan beach, power-law bay and three-harmonic packet run-up, Thacker 1D and 2D rotating parabolic bowls, Ritter and Stoker dam-breaks, Clamond–Dutykh steep-bed MSV steady flows, improved-dispersion `iSGN(β)` and BBM solitary waves, and 2D oblique linear gravity waves.
- Compare arbitrary whole water-wave solvers across discretisations and meshes with `compare_solvers`, extending `cost_at` to `:cost` and `:bytes` and to `:case` tables.
- Test long-horizon geometric time-reversal symmetry and energy drift with `time_reversal_benchmark`.
- Compute multi-family equal-weight geometric-mean and minimax worst-ratio rankings and sensitivity checks with `score_methods` and `leave_one_out`.
- Export fifty-digit exact CSV and Markdown reference tables for cross-language verification with `reference_atlas`.
- Follow four end-to-end runnable tutorials (`make tutorials`, synchronized between the Typst manual and the online pages) covering closed-basin potential flow, finite-volume bores and moving shorelines, multi-precision run-up and dispersive ceilings, and time-reversal symmetry with fifty-digit reference atlases.
