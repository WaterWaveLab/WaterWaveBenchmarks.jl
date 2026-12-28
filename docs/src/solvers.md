<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Compare whole solvers

Benchmark whole water-wave solvers of any discretisation on a shared physical case, check long-horizon time-reversal symmetry, score families and export fifty-digit reference tables.

## Work-precision across discretisations

Pass any [`AnalyticalBenchmark`](@ref), [`BenchmarkWave`](@ref) or custom case together with `"name" => solver` pairs and coarse-to-fine `settings` to [`compare_solvers`](@ref). A solver returns either a named tuple with `error` (and optionally `linf_error`, `cost`, `invariant_drift` and `points`) or a raw state scored outside the clock by `error_of`, `cost_of` and `invariant_drift`. Price the returned [`Table`](@ref) with [`cost_at`](@ref) using `cost = :cost`, `cost = :seconds` or `cost = :bytes`.

On the dimensional BBM solitary wave, Fourier pseudospectral differentiation reaches relative error 10⁻³ at [bbmSpecWork](@number) stage-points, whereas second-order finite differences require [bbmFdWork](@number) stage-points. See [whole-solver comparisons](@manual:compare-solvers).

[Work-precision curves for spectral and finite-difference BBM solvers alongside long-horizon time-reversal errors.](@drawing:solvers)

[solver_prices](@table)

[solvers](@example)

## Long-horizon time-reversal symmetry

Use [`time_reversal_benchmark`](@ref) to test the geometric symmetry `(r, φ, t) ↦ (r, −φ, −t)` of any reversible solver implementing `WaterWaveBase.evolve!` and `WaterWaveBase.reverse_flow!` (or supplied via `advance` and `reverse!`). Each row records the round-trip `return_error`, the `involution_error` of reversing twice, the relative `energy_drift` when `energy` or `energy_fn` is available, wall-clock `seconds`, allocated `bytes` and any `failure`. See [geometric integrity](@manual:reversal) for the proof distinguishing reversible from dissipative schemes.

[reversal](@example)

## Multi-family scoring and fifty-digit atlas

Use [`score_methods`](@ref) to compute per-case cost ratios against the cheapest competitor (including specialists outside `candidates`), equal-family-weight geometric means, minimax worst ratios and family recommendations saving at least ten per cent over the leader. Use [`leave_one_out`](@ref) to check how the minimax order changes when each benchmark case is omitted while keeping the full-table denominators fixed. See [scoring rules](@manual:scoring-api).

Use [`reference_atlas`](@ref) to evaluate any analytical benchmark in `BigFloat` and export fifty-digit reference tables to CSV (`MIME("text/csv")`) or Markdown (`MIME("text/markdown")`) for verifying solvers in any language. See [fifty-digit atlas](@manual:atlas).

[atlas_sample](@table)

[scoring](@example)
