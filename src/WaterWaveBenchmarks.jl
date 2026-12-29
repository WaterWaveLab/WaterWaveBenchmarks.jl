# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    WaterWaveBenchmarks

Waves and exact analytical water-wave problems on which numerical methods and
whole solvers are compared, together with the tools to compare, score and
verify them.

Periodic time-stepper problems live in [`wave`](@ref) (eighteen waves across
seven wave models rooted in [Whitham (1974)](@cite:Whitham1974) and
[Lannes (2013)](@cite:Lannes2013)) and are compared with [`compare`](@ref).
Solver-agnostic exact analytical benchmarks live in [`benchmark`](@ref)
(fourteen closed-basin, run-up, parabolic-bowl, dam-break, steep-bed, improved
Serre, BBM and two-dimensional solutions in arbitrary floating-point precision,
spanning classical treatises through [Clamond et al. (2024)](@cite:Clamond2024))
and are queried with [`evaluate`](@ref), [`bathymetry`](@ref),
[`shoreline`](@ref) and [`conserved_quantities`](@ref). Whole solvers of any
discretisation are compared with [`compare_solvers`](@ref), timed for geometric
integrity with [`time_reversal_benchmark`](@ref)
([Hairer et al. (2006)](@cite:Hairer2002)), priced at equal achieved accuracy
with [`cost_at`](@ref) ([Hairer et al. (1993)](@cite:Hairer1993a)), scored
across benchmark families with [`score_methods`](@ref) and
[`leave_one_out`](@ref), and tabulated to fifty decimal digits with
[`reference_atlas`](@ref).

# Example

Two methods follow a solitary wave packet of the cubic Schrödinger equation.
The first reaches the relative error 10⁻⁶ at the lower cost.

```jldoctest
julia> using WaterWaveBenchmarks, WaveTimeSteppers

julia> soliton = wave(:soliton)
BenchmarkWave :soliton, a solitary wave packet that travels without change
  i ψ_t + ½ ψ_xx + |ψ|² ψ = 0 on a period of length 75.4, with 511 points, for a duration of 10.0

julia> table = compare(soliton, "fifth order" => LawsonDP54(), "fourth order" => LawsonRK43());

julia> [row.method for row in cost_at(table, 1e-6)]
2-element Vector{String}:
 "fifth order"
 "fourth order"
```
"""
module WaterWaveBenchmarks

using FFTW: bfft, fft, plan_bfft!, plan_fft!
using LinearAlgebra: Diagonal, dot, mul!, norm
using Printf: @sprintf
import WaterWaveBase: AbstractWaveDomain, BoundedBasinDomain, CoastalGridDomain,
    NotImplementedError, PeriodicBoxDomain, bathymetry, conserved_quantities,
    domain, energy, evolve!, fresh_water_density, horizontal_dimension,
    reverse_flow!, standard_gravity
using WaveTimeSteppers: DiagonalLinear, PairLinear, SemilinearProblem, components,
    TimeMethod, Relaxation, has_error_estimate, HochbruckOstermann4, Krogstad4, LawsonTsit54, LawsonVerner

export BenchmarkWave, wave, wave_names, exact_solution, on_grid, conserved_quantities
export reference, relative_error, compare, equal_steps, cost_at, Table
export AnalyticalBenchmark, benchmark, benchmark_names, evaluate, domain, bathymetry, shoreline
export compare_solvers, time_reversal_benchmark, score_methods, leave_one_out, reference_atlas

include("products.jl")
include("equations.jl")
include("waves.jl")
include("prec_bigfloat.jl")
include("bessel.jl")
include("analytical.jl")
include("tables.jl")
include("compare.jl")
include("solvers.jl")
include("scoring.jl")
include("atlas.jl")

end
