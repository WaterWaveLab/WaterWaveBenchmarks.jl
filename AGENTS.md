<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Running a comparison

Choose a wave with `wave(name)` or request an odd grid size with `wave(name, n)`.
Keep `largest` fixed when refining `:turbulence` or `:damped_turbulence`.
The developed seas `:focusing_sea` and `:defocusing_sea` use 511 points. A call to `evolve!` without
a method uses `ETDRK43()` with a linear part and `LawsonDP54()` without one.
The state contains the Fourier coefficients
`fft(u)/n` in FFT order. A linear wave has fields (η, ψ) and a Serre wave has
(η, G), where `G = H u − (H³ u_x)_x/3`. A wave owns its work arrays. Give
each concurrent calculation its own wave.

In a WaterWaveBase solver, `horizontal_dimension` counts horizontal axes.
Use `normal_velocity` for the component along the outward unit normal.
On a graph the flux `dirichlet_neumann` equals that velocity times
`√(1 + |∇η|²)`. The two coincide on the flat surface of the linear model.
For the linear and Serre waves, integrate `η` for `excess_volume` and
`d + η` for `volume` over a period. Use `energy` for the Hamiltonian of
one period at unit density and `mean_energy` for its spatial average.

A visitor takes a wave and a setting and returns the final state. For example,
this solver also works on a single complex field.

```julia
using WaterWaveBenchmarks, WaveTimeSteppers
function advance_packet(w, n)
    u = deepcopy(w.initial)
    evolve!(u, w.problem, w.duration; method = LawsonRK4(), step = w.duration/n)
    return u
end
table = compare(wave(:serre_cnoidal), "four stages" => advance_packet; settings = [128,256])
@assert table[1].evaluations == 512 && isempty(table[1].failure)
```

Give settings from coarse to fine. Treat the grid, initial state and
linear rates as read-only. Every visitor call receives a fresh wave. A visitor must reproduce its error and count on every repeat.
The supplied nonlinearity counts its calls. If you compute it yourself, increment
`w.evaluations[]` once per evaluation, including rejected steps and extra output
stages. The budget applies to each invocation. A solver with no counted work
can be compared by time alone. The counter cannot interrupt work between calls.
Read `failure` before interpreting a missing cost.

Compare integration on this grid with `reference(w).state`. Report how far
the two integrations differ. Use `exact_solution(w, w.duration)` to include
the grid in the error when a formula exists.

# Analytical benchmarks and whole-solver comparisons

Fourteen solver-agnostic analytical benchmarks live in `src/analytical.jl`,
queried by `benchmark_names()`, `benchmark(name; T = Float64, kwargs...)`,
`domain`, `bathymetry`, `evaluate`, `shoreline` and `conserved_quantities`.
They support `Float32`, `Float64`, `Double64` and `BigFloat` without any
external special-function dependency (pure-Julia `calJ` lives in
`src/bessel.jl`). Compare arbitrary whole solvers with `compare_solvers`,
price them with `cost_at(...; cost = :cost | :seconds | :bytes)`, test
long-horizon reversibility with `time_reversal_benchmark`, score multi-family
tables with `score_methods` and `leave_one_out`, and export fifty-digit CSV or
Markdown verification tables with `reference_atlas`.

The test groups `analytical` and `solvers` verify all fourteen analytical
benchmarks to high precision in `BigFloat`, check zero heap allocations in
`Float64`, cross-check `score_methods` and `leave_one_out` against the saved
sixteen-wave archive, and test `compare_solvers`, `time_reversal_benchmark`
and `reference_atlas`. Run `python3 docs/checks/analytical.py` for an
independent sixty-digit `mpmath` check, and run `make tutorials` to execute all
four hands-on tutorials in `docs/examples/tut_*.jl` standalone.

# Reproducing the comparison

Follow the [installation steps](README.md#install) first. To repeat
the comparison of thirty-two methods on sixteen waves and the extra grids
without touching `comparisons/results/`, run the following command from
`WaterWaveBenchmarks`. It uses two single-threaded low-priority worker
processes by default (`--processes=N` changes the count), writes the new CSV
files to a fresh folder under `comparisons/runs/` (or `--out=FOLDER`), times
one solver at a time at the settings needed for 10⁻⁶, and prints how far the
new files agree with the saved tables.

```sh
nice -n 15 julia --threads=1 --project=comparisons \
  comparisons/time_steppers.jl --processes=2
```

Pass `--replace` only when you intend to overwrite the saved tables in
`comparisons/results/` and rebuild both reports and the figure:

```sh
nice -n 15 julia --threads=1 --project=comparisons \
  comparisons/time_steppers.jl --processes=2 --replace
```

The long train decides between `ETDRK43()` and `Krogstad43()` when one leads and the
other lies less than 10% above its worst ratio. The separate run below uses
nine single-threaded processes and replaces `comparisons/results/long_train.csv`.
The ordinary sweep reuses this file. Run the second command to rebuild the
reports after replacing it.

```sh
nice -n 15 julia --threads=1 --project=comparisons comparisons/long_train.jl
julia --project=comparisons comparisons/summary.jl
```

Each run continues on 65 points through four intervals of length 512.
The columns `calls`, `smallest` and `largest` count nonlinear evaluations
and give the shortest and longest accepted steps in that interval. The
relative errors `error` and `shape` compare the state at the end of the
interval with the exact train and its best translation in the Fourier
norm. Among harmonics 6 to 32, `harmonic` gives the largest modulus and
`disturbance` the largest absolute difference from that translation.
Compare total calls at each local tolerance. The pair that uses fewer at
all three wins the tie. The measured choice is `ETDRK43()`.

To replace just the two developed seas, pass `--replace` and run the following
commands in order. Without `--replace` the first command writes to a fresh
folder and checks agreement against the saved files.

```sh
nice -n 15 julia --threads=1 --project=comparisons comparisons/time_steppers.jl --replace focusing_sea defocusing_sea
nice -n 15 julia --threads=1 --project=comparisons -e 'include("comparisons/time_steppers.jl"); foreach(time_wave, (:focusing_sea, :defocusing_sea))'
julia --project=comparisons comparisons/summary.jl
```

# Reproducing the refinement checks

The argument `carried_bore` runs both bore grids. The option `--train` runs
only the travelling Korteweg–de Vries train on three grids. It uses the exact
solution at time five and allows five million calls per trial so even the
finest grid can finish. The argument `disturbed_train` runs the disturbed
train on 65, 129 and 257 points with the same budget and numerical
references. Only the 65-point grid enters the ranking. The other fifteen
ranked waves retain the usual 200,000 calls per trial.

```sh
julia --project=comparisons comparisons/time_steppers.jl --train
```

Pass `--replace` and then run `julia --project=comparisons comparisons/summary.jl`
to replace the saved refinement files and rebuild both pages and the figure.
A selected sweep replaces the corresponding rows without timings.
To reproduce the disturbed train alone, including the timings, run

```sh
nice -n 15 julia --threads=1 --project=comparisons comparisons/time_steppers.jl --replace disturbed_train
nice -n 15 julia --threads=1 --project=comparisons -e '
    include("comparisons/time_steppers.jl")
    time_wave(:disturbed_train)
    for n in (129, 257)
        time_wave(:disturbed_train, (EXPONENTIAL_PAIRS..., DingKang43()); n)
    end'
julia --project=comparisons comparisons/summary.jl
```

Run `julia --project=comparisons comparisons/guide.jl` to redraw the figure alone.

# Adding a wave

To compare methods on a wave of your own without changing the library, build a
`BenchmarkWave` with its keyword constructor: give an ordinary
`SemilinearProblem`, the initial state, `duration`, `x` and `k` (ranges are
accepted), and optionally `profile` and `conserved`. The constructor counts
nonlinear calls automatically. See `?BenchmarkWave` and the
[examples of new waves](https://waterwavelab.org/docs/WaterWaveBenchmarks/visitor.html#Bring-a-wave).

To add a permanent built-in wave to the library, follow the pattern below. A
uniform Schrödinger envelope of amplitude A rotates through A²t. Its spatial
derivative is zero, so substitution gives the sign of the rotation immediately.
Add this function before `const WAVES` in `src/waves.jl`. It shows the full
constructor. For another envelope use `schroedinger_wave` to share this work.

```julia
function rotor(T, n = 17)
    A, L = one(T)/2, 2T(π)
    x, k = periodic_grid(L, n)
    profile(x, t) = A * cis(A^2*t)
    count = Evaluations()
    problem = cubic_equation(k .^ 2 ./ 2, -one(T), ones(T,n), zeros(T,n), count)
    return BenchmarkWave(:rotor, "a uniform rotating envelope", SCHROEDINGER,
        "Agrawal (2007), Nonlinear Fiber Optics, 4th edition",
        (; envelope = true, L, A), x, k, problem, coefficients(profile, x, zero(T)),
        T(2), profile, u -> action_and_momentum(k, u), count)
end
```

Pass the same counter to the equation and to the wave. A new equation increments
`count[]` at the start of its nonlinear callback. For this envelope the action
and momentum are averages over the period. Specify `periodic = false` in the parameters for a profile
on the line that cannot be evaluated a period away.

Append `rotor` to the named tuple so that the registry ends as follows.

```julia
const WAVES = (; linear = linear_wave, soliton, bound_state, breather, plane_wave,
               turbulence, damped_turbulence, viscous_bore, carried_bore, falling_film, cnoidal,
               steady_train, overtaking, serre_solitary, serre_cnoidal,
               focusing_sea, defocusing_sea, disturbed_train, rotor)
```

Add a row in the help of `wave` and in the README. Add the name to the `covers` list
of its equation in `docs/models.json`. For a new equation add an entry there and
include it in `docs/src/models.md` and `docs/manual/waves.typ`. The solution tests choose
the residual by `w.equation`. For a new equation add its constant and a branch
in `test/solutions.jl` with the physical derivatives. Add a check of the
physical scale inside the module in `test/equations.jl`.

```julia
@testset "uniform rotation" begin
    w = wave(:rotor)
    @test conserved_quantities(w, w.initial).action ≈ 1/4
    @test maximum(abs, on_grid(w, exact_solution(w, 2)) .- cis(0.5)/2) < 10eps()
    @test reference(w).distance_to_exact < 1e-11
end
```

Follow the [test instructions](README.md#checks-and-licence). The uniform rotation is
a check of the equation. Leave it out of the sixteen-wave comparison because an
optimized frame can solve it exactly. For a new ranking problem, assign the
wave to its family in `comparisons/methods.jl`, schedule it in `compare_all`
and regenerate the results with
`julia --project=comparisons comparisons/time_steppers.jl`. Never edit a result
by hand.
