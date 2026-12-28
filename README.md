<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# WaterWaveBenchmarks.jl

Which method follows a wave for the least work at a given final error?
Compare time steppers on eighteen periodic waves (twelve exact) and whole
solvers on fourteen exact analytical benchmarks in arbitrary precision. Read
the [book](https://waterwavelab.org/docs/WaterWaveBenchmarks/manual.pdf), the
[pages](https://waterwavelab.org/docs/WaterWaveBenchmarks/) and
[VALIDATION.md](VALIDATION.md).

## Which method should I try?

With a linear part, `evolve!` defaults to `ETDRK43()`. On the sixteen ranked
waves at final relative error 10⁻⁶ the worst cost of `ETDRK43()` is 4.752 times
the cost of the cheapest method on the same wave, measured in nonlinear calls.
Among general adaptive methods the lowest such ratio is 4.656 for `Krogstad43()`. Both maxima occur on the
disturbed train, and a gap of 2.1% leaves the methods tied under the ten per cent
rule. On the [long train](comparisons/results/ranking.md#which-pair-costs-less-on-the-long-train)
`ETDRK43()` uses fewer calls at all three local tolerances, though it
accumulates more phase error.

For your wave `w`, take a state `u` halfway through a short run at time `t`.
Compute `R = phase_ratio(u, w.problem, t)`. Below one the force changes
more slowly after removing the free rotation.

| Phase ratio | Wave | Method to try |
| --- | --- | --- |
| `R < 1` | Any | `LawsonDP54()` |
| `R ⩾ 1` | Outside the KdV class | `GeneralizedLawson(LawsonDP54(), 1)`, also degree two for slow forcing |
| `R ⩾ 1` | KdV train nearly at rest on the grid | The default |
| `R ⩾ 1` | Other KdV waves | Compare the default with `LawsonDP54()` at `rtol = 1e-8` on a short run. Choose the cheaper at equal error. |

Here Korteweg–de Vries (KdV) type means a derivative in the force,
frequency growing at least as fast as `k²` and no strong damping of short waves.
Without a linear part keep the default `LawsonDP54()`. Under random forcing
use the default with equal steps and halve the step until the means settle.
See the [rule tested on forty waves](https://waterwavelab.org/docs/WaveTimeSteppers/choose.html).

## Install

Use Julia 1.10 or later. Start in any folder and run this command once per Julia version. To repeat the saved comparisons, run it in the WaterWaveBenchmarks checkout instead.

```sh
julia --project=comparisons -e '
  using Pkg
  Pkg.Registry.add("General")
  Pkg.Registry.add(Pkg.RegistrySpec(
      url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
  Pkg.add(["WaterWaveBenchmarks", "WaveTimeSteppers",
           "WaterWaveTestSuite", "FFTW"])'
```

## Three methods on a solitary wave packet

Start `julia --project=comparisons`. Two time steppers and a split step
follow the same Schrödinger packet. The split step alternates half a step
of dispersion, a nonlinear rotation and another half step of dispersion.

```julia
using WaterWaveBenchmarks, WaveTimeSteppers, FFTW

soliton = wave(:soliton)

function split_step(w, steps)
    n, h, u = length(w.x), w.duration / steps, deepcopy(w.initial)
    half_step = cis.(-h / 4 .* w.k .^ 2)
    for _ in 1:steps
        u .*= half_step
        ψ = bfft(u)
        u .= half_step .* fft(cis.(h .* abs2.(ψ)) .* ψ) ./ n
        w.evaluations[] += 1
    end
    return u
end

table = [compare(soliton, LawsonDP54(), GeneralizedLawson());
         compare(soliton, "split step" => split_step;
                 settings = [100, 1000, 10_000])]
costs = cost_at(table, 1e-6, 1e-3)
@assert all(row -> !ismissing(row[3]), costs)
@assert costs[3].method == "split step"
costs
```

Read the first price column for estimated calls at error 10⁻⁶.
Inspect `table` for the measured trials. The [costs page](https://waterwavelab.org/docs/WaterWaveBenchmarks/costs.html)
explains missing prices and timings.

## Bring your own wave

Give `BenchmarkWave` your equation, initial coefficients, grid and duration,
or follow [Write a first solver](https://waterwavelab.org/docs/WaterWaveBenchmarks/first-solver.html)
and the [visiting solver guide](https://waterwavelab.org/docs/WaterWaveBenchmarks/visitor.html).

## The waves

Choose `wave(:cnoidal)` or `wave(:cnoidal, 129)` (see the
[wave guide](https://waterwavelab.org/docs/WaterWaveBenchmarks/waves.html));
the four seas, falling film and disturbed train use numerical references.

| Equation | Names |
| --- | --- |
| Linear gravity waves | `:linear` |
| Cubic Schrödinger | `:soliton`, `:bound_state`, `:breather` |
| Majda–McLaughlin–Tabak | `:plane_wave`, `:turbulence`, `:damped_turbulence` |
| Forced and damped dispersive seas | `:focusing_sea`, `:defocusing_sea` |
| Kuramoto–Sivashinsky | `:falling_film` |
| Viscous Burgers | `:viscous_bore`, `:carried_bore` |
| Korteweg–de Vries | `:cnoidal`, `:disturbed_train`, `:steady_train`, `:overtaking` |
| Serre | `:serre_solitary`, `:serre_cnoidal` |

## Analytical benchmarks and whole solvers

Use `benchmark` for fourteen exact solutions in arbitrary precision (basins,
Carrier–Greenspan run-up, Thacker bowls, dam-breaks, steep-bed MSV flow,
`iSGN(β)` and BBM solitary waves, 2D gravity waves), `compare_solvers` across
discretisations, `time_reversal_benchmark`, `score_methods`, `leave_one_out`,
and `reference_atlas` ([analytical](https://waterwavelab.org/docs/WaterWaveBenchmarks/analytical.html),
[solvers](https://waterwavelab.org/docs/WaterWaveBenchmarks/solvers.html),
[tutorials](https://waterwavelab.org/docs/WaterWaveBenchmarks/tutorials.html)).

## Comparing thirty-two methods on sixteen waves

Read the [family guide](comparisons/results/README.md) and
[rankings](comparisons/results/ranking.md). Read [how the scores work](https://waterwavelab.org/docs/WaterWaveBenchmarks/scores.html)
before choosing a method for a whole family. See how the cost changes
on [three grids](comparisons/results/cnoidal.svg). To repeat all sixteen waves
without changing the saved tables, run

```sh
nice -n 15 julia --threads=1 --project=comparisons comparisons/time_steppers.jl
```

Two workers write to a new folder under `comparisons/runs` and report
differences. See [how to repeat a comparison](https://waterwavelab.org/docs/WaterWaveBenchmarks/repeat.html)
for selected waves and the separate long run.

## The manual

Clone [WaterWaveDocs](https://github.com/WaterWaveLab/WaterWaveDocs) beside this library or export `TOOL` with its absolute path. Prepare the comparisons project as above. The figures also need NumPy and Matplotlib. Follow the tool README to prepare its project. Instantiate the library project and run `make docs` and `make check`.

## Checks and licence

Run these checks in the WaterWaveBenchmarks checkout. They test
the exact waves against their equations at 77-digit precision, compare
references with exact solutions and measure solvers with known errors and costs.

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
```

Dr. Denys Dutykh releases WaterWaveBenchmarks under the [MIT licence](LICENSE).
