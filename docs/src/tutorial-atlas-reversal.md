<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial: Check time-reversal symmetry and fifty-digit reference atlases

Contrast reversible and dissipative integrators with [`time_reversal_benchmark`](@ref) and generate and check fifty-digit CSV and Markdown tables with [`reference_atlas`](@ref). All four blocks below share one Julia session (start Julia as on [the first page](index.md); the complete script is `docs/examples/tut_atlas_reversal.jl`).

## Step 1: Reversible implicit midpoint and dissipative RK4 solvers

Define two fixed-step integrators on `wave(:linear)` ([Craik2004](@cite), pp. 5 to 6; [Lannes2013](@cite), §1.3.2, pp. 14 to 15) sharing the reversal involution `R(η, ψ) = (η, −ψ)`: the `R`-reversible implicit midpoint rule ([Hairer2002](@cite), §V.1, pp. 143 to 144, Eq. (1.2)) and classical `RK4` ([Hairer1993a](@cite), §II.1, pp. 134 to 136).

[atlas part 1](@example:tut_atlas_reversal-1)

[The markers show all seventeen grid values after twenty seconds on the outward leg. The midpoint wave retains its amplitude but lags in phase. The fourth-order wave has already lost height.](@drawing:reversal_forward)

## Step 2: Long-horizon time-reversal test

Run [`time_reversal_benchmark`](@ref) up to half-trip duration `T = 20` s at `h = 0.2` s. The midpoint wave lags after twenty seconds. The printed value `1.04` measures the larger relative error of the two fields. The midpoint return error and energy drift stay near roundoff, while `RK4` loses over seventy per cent of its energy (see [reversibility bound](@manual:reversal-growth)).

[atlas part 2](@example:tut_atlas_reversal-2)

[Each frame shows a completed round trip. Increasing the duration T of each leg leaves the midpoint wave at its starting height while the RK4 wave shrinks.](@animation:reversal_return)

[The left panel separates forward and return errors on a logarithmic scale. The right panel compares the relative return error with the fraction of energy lost by RK4.](@drawing:reversal_errors)

## Step 3: Fifty-digit reference atlases and precision guardrails

Generate fifty-digit reference tables with [`reference_atlas`](@ref) from exact rational coordinates, and verify that requesting fifty digits from a `Float64` benchmark is refused with `ArgumentError`.

[atlas part 3](@example:tut_atlas_reversal-3)

## Step 4: Check the exported fields in 256-bit arithmetic

Serialise each table to `MIME("text/csv")` and `MIME("text/markdown")`, read the numerical fields from CSV into 256-bit `BigFloat` values and verify agreement to within 5 × 10⁻⁵⁰. Check that each floating-point field appears with the same digits in Markdown. See [reversibility and atlas tutorial](@manual:tut-atlas-reversal) and return to [all tutorials](tutorials.md).

[atlas part 4](@example:tut_atlas_reversal-4)
