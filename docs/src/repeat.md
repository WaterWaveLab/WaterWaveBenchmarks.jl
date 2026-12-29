<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Repeat a comparison

Recalculate prices from saved runs or repeat the measurements on your own machine. A repeated comparison goes into a new folder and leaves the saved tables as they are. Only the option `--replace` overwrites them. To replace them, work in a disposable copy with the same Julia version, direct dependencies, grid and reference definition.

## Prepare the project

Use Julia 1.10 or later. From the matching WaterWaveBenchmarks source folder run this command once per Julia version in a fresh comparisons environment. The supplied measurements used Julia 1.13.5 and Float64.

Follow the installation command in the WaterWaveBenchmarks README in this folder.

Start `julia --project=comparisons` for the Julia examples. The files in `docs/examples` run individually in a fresh session. The raw tables support CSV and Markdown output. See [`Table`](@ref). For a table with abstract row type, keep column names and order identical in every row. An empty vector of type `Vector{NamedTuple}` carries no column names.

## Reprice the archive

Run `julia --project=comparisons comparisons/summary.jl` to rebuild the guide, ranking and train plot. This retains the measured CSV files. The [first example](index.md) reads one file without replacing anything. Look up field definitions and commands in [repeat](@manual).

## Repeat the comparison

Set `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1` and `JULIA_NUM_THREADS=1`. One command repeats the sweeps, the extra grids and the timings with two processes. It writes the new tables to a folder under `comparisons/runs` and prints how many errors and counts differ from the saved ones.

`nice -n 15 julia --project=comparisons comparisons/time_steppers.jl --processes=2`

Add `--out=FOLDER` for a folder of your choice, `--train` for the three grids of the travelling train alone, or the names of the waves that you want, for example `soliton breather`. Named waves run in one process and are not timed. With the same versions and processor type every error and count should return exactly.

To print just the three travelling train prices without writing tables, run the following command. Substitute `train_trials(65)` for `vcat(train_trials.(TRAIN_GRIDS)...)` to use only the first grid.

```text
julia --project=comparisons -e '
  include("comparisons/time_steppers.jl")
  display(cost_at(vcat(train_trials.(TRAIN_GRIDS)...), 1e-6))'
```

First collect counts on eligible methods, including the undamped higher-order pairs of [Cash1990](@cite) and [Verner1978](@cite). Exclude backwards stages on damped waves, optimised frames ([Lovisetto2022](@cite)) without diagonal rates and relaxation ([Ketcheson2019](@cite); [Ranocha2020](@cite)) without an invariant. The solitary Serre trials for Heun can run separately. Merge before pricing. After all counts, regenerate the targets and time the selected hit and preceding successful miss where available at 10⁻⁶. Require identical counts and errors. Only the three exponential pairs ([Cox2002](@cite); [Kassam2005](@cite); [Krogstad2005](@cite); [Ding2017a](@cite)) receive extra grid timings.

Each sweep records wave, method, setting, error, calls, seconds, failure and grid size, then reference label, precision, parameters, automatic selection and both reference discrepancies. Compare like sweeps by method and setting. Count unmatched keys and changes to calls, errors and failures. Ignore seconds. The largest finite relative change uses `max(|old|, 10⁻³⁰⁰)` in the denominator. See [full protocol](@manual:protocol) for the full protocol.

## Replace saved tables

To replace the solitary packet alone run these three shell commands in order.

- Run `nice -n 15 julia --project=comparisons comparisons/time_steppers.jl --replace soliton`.
- Run `nice -n 15 julia --project=comparisons -e 'include("comparisons/time_steppers.jl"); time_wave(:soliton)'`.
- Run `julia --project=comparisons comparisons/summary.jl`.

The first command measures counts and errors. The second times the selected neighbours in isolation. The third reuses the other saved files. Check their compatibility before interpreting that partial refresh. The named sweeps for `carried_bore` and `disturbed_train` include extra grids. The complete run also times these.

To replace the full collection run `nice -n 15 julia --project=comparisons comparisons/long_train.jl` first. It uses nine processes. Then run `nice -n 15 julia --project=comparisons comparisons/time_steppers.jl --replace` with as many `--processes=N` as the machine has free. The ordinary sweep reuses the separate long file.

## Can I reproduce every count?

The saved results come from Julia 1.13.5 with Float64. Another version can
round differently. Most counts then stay the same, but `Relaxation` ([Ketcheson2019](@cite);
[Ranocha2020](@cite)) corrects each step to conserve the energy, and roundoff can change
the number of corrections and the next step. The table gives the estimated calls of
`Relaxation(LawsonDP54())` ([Lawson1967](@cite); [Dormand1980](@cite)) at final error
10⁻⁶ on two versions. The differences leave the choice of method unchanged.

| Wave | Julia 1.13.5 | Julia 1.10.14 |
| --- | ---: | ---: |
| Soliton | 772.9 | 770.9 |
| Bound state | 914.0 | 912.7 |
| Breather | 853.4 | 848.9 |
| Undamped sea | 305.6 | 310.8 |
| Travelling train | 44,110 | 45,660 |
| Disturbed train | 43,690 | 43,570 |
| Overtaking waves | 7389 | 7388 |

A tolerance controls a local estimate, while the table asks for the final
error. On the travelling train the tolerance 10⁻⁶ gave the final errors
2.68 × 10⁻⁶ and 1.85 × 10⁻⁶, so that both versions needed finer settings.

## Rebuild both editions

Clone [WaterWaveDocs](https://github.com/WaterWaveLab/WaterWaveDocs) to build the manual. Set `TOOL` to the absolute path of that directory. Use GNU Make, Pandoc 3.7.0.2, Typst 0.15.1 and the Documenter 1.20.0 project in WaterWaveDocs. The drawings use Python 3, NumPy and Matplotlib with support for placing the legend outside the axes.

Prepare the tool and library environments once, in addition to the comparisons project above.

- Run `julia --startup-file=no --project="$TOOL" -e 'using Pkg; Pkg.instantiate()'`.
- Run `julia --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate()'`.

Run `make probes` to refresh the separate padding and disturbed train checks before rebuilding. The ordinary build reads their saved measurements.

Run `make docs TOOL="$TOOL"` and then `make check TOOL="$TOOL"`. The first command also runs `make figures`, which can be used on its own to refresh the illustrations and numbers. Open `docs/build/index.html` and `docs/build/manual.pdf`. Every web page has a Markdown twin. The comparison programs can run without building the manual.
