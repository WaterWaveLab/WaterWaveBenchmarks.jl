<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Validation and verification

Every exact periodic wave, analytical benchmark formula, Julia evaluator, pricing rule, scoring statistic and fifty-digit atlas entry in WaterWaveBenchmarks is checked automatically before release. Formula-level symbolic and residual checks run independently in Python (`mpmath`), while the Julia test suite checks the public evaluators, exported atlas digits (including near-limit solitary crests, non-finite guards, overflow-safe error norms, cost-unit invariance and multi-threaded Julia 1.10 precision isolation) and agreement with the saved comparison archive.

## A quick standalone check

Paste the snippet below into a Julia session where WaterWaveBenchmarks is installed to verify exact closed-basin impermeability, Carrier–Greenspan hodograph inversion, Stoker Rankine–Hugoniot jump balance, corrected steep-bed MSV Bernoulli conservation and a 50-digit reference atlas entry.

```julia
using WaterWaveBenchmarks

sym = benchmark(:v_basin_symmetric)
wall = evaluate(sym, 0.5, -0.5, 0.4)
@assert abs(wall.u - wall.w) < 1e-14

cg = benchmark(:carrier_greenspan_bay; A = 0.2, k = 1.0, m = 1.5)
hod = evaluate(cg, 2.0, 0.5; chart = :hodograph)
phys = evaluate(cg, hod.x, hod.t; chart = :physical)
@assert abs(phys.H - hod.H) < 1e-13 && abs(phys.u - hod.u) < 1e-13

stk = conserved_quantities(benchmark(:stoker_dambreak; h_L = 2.0, h_R = 0.5))
@assert abs(stk.shock_speed * (stk.plateau_depth - 0.5) -
            stk.plateau_depth * stk.plateau_velocity) < 1e-14

msv = benchmark(:msv_steady_flow; branch = :supercritical)
s = evaluate(msv, 0.75, 0.0)
@assert abs(s.η + s.u^2 * (1 + s.d_x^2) / 2 - 2.0) < 1e-14

atlas = reference_atlas(:ritter_dambreak; points = [0], times = [1],
                        digits = 50, fields = (:H,))
@assert atlas[1].H == "8." * repeat("8", 48) * "9e-01"
println("All standalone analytical checks passed.")
```

## Verification matrix

Run the full Julia test suite (`test/runtests.jl`) across both Julia 1.10 LTS and the current release, run the two independent 60-digit Python `mpmath` verification scripts (`docs/checks/profiles.py` and `docs/checks/analytical.py`), and rebuild and verify both documentation editions with `make docs check`.

| Suite or script | Scope verified | Criterion |
| --- | --- | --- |
| `test/solutions.jl` | Twelve exact periodic `BenchmarkWave` profiles in 256-bit `BigFloat` | PDE residuals below 10⁻⁴⁵; exact invariant drift checked |
| `test/methods.jl` | Anti-aliased fine-grid products, AGM elliptic `cn²`, Serre CG preconditioning | Bounds match exact Chebyshev estimate and `16 eps(T)` |
| `test/equations.jl` | All 18 waves across `Float32`, `Float64`, `BigFloat` and GPU-like `JLArray` | Physical scales, conservation laws and reference agreement |
| `test/analytical.jl` | Pure-Julia `calJ`, all 14 `AnalyticalBenchmark`s in `Float32`, `Float64`, `BigFloat` | 40–70 digit PDE, BC, jump and quadrature checks; zero `Float64` heap allocations |
| `test/tables.jl` | `compare`, `cost_at`, `Table`, isolation, budget stops and 2D waves | Exact power-law interpolation, failure isolation and format round-trips |
| `test/solvers.jl` | `compare_solvers`, `time_reversal_benchmark`, `score_methods`, `leave_one_out`, `reference_atlas` | Exact 12-digit match with saved 16-wave archive; 50-digit atlas accuracy |
| `test/together.jl` | Multi-method integration on `BenchmarkWave`s with `WaveTimeSteppers` | Consistent convergence orders and reference errors |
| `test/guide.jl` | Saved 6,556-row CSV archive, long train, README and page numbers | Exact agreement between saved CSV tables and every printed number |
| `test/readers.jl` | All docstrings (`jldoctest`), `README.md`, `llms.txt`, `ExplicitImports`, `Aqua` | Zero broken doctests, zero implicit or non-public imports, zero Aqua issues |
| `docs/checks/profiles.py` | Independent 60-digit `mpmath` verification of the 12 periodic formulas | All absolute residuals below 4.2 × 10⁻⁵¹ |
| `docs/checks/analytical.py` | Independent 60-digit `mpmath` verification of all 14 analytical benchmarks | All PDE, slope, energy, jump and ODE residuals below 10⁻⁴⁰ to 10⁻⁵⁰ |
| `docs/checks/targets.jl` | Independent third-method check of the 6 non-analytical periodic targets | Relative discrepancies between 6.2 × 10⁻¹³ and 1.5 × 10⁻¹¹ |
| `make tutorials` | Four end-to-end runnable tutorials (`docs/examples/tut_*.jl`) | All assertions pass standalone and in the shared-session doc check |

## Precision, static analysis and literature corrections

All fourteen analytical benchmarks were also verified in `Double64` (`DoubleFloats.jl`) against 256-bit `BigFloat` to relative accuracy better than 10⁻²⁸, and static type analysis (`JET.report_package`) reported zero defects in the new analytical, solver-comparison, scoring and reference-atlas modules.

Three verified misprints in the published literature are documented with explicit counterexamples and exact derivations in the manual: the missing factor `1/g` in Eq. (13) on p. 436 of Lamb (1916) for the V-basin rocking elevation; the factor `η` printed in place of `D₀` in Eq. (47) on p. 505 of Thacker (1981) for the axisymmetric bowl volume `V = π L² d₀/2`; and the printed `1` in place of `d(x)/d₀` in Eq. (2.24) on p. 9771 of Dutykh and Clamond (2016) and Eq. (4.87) on p. 58 of Clamond, Dutykh and Mitsotakis (2024) for the steep-bed modified Saint-Venant Bernoulli cubic.
