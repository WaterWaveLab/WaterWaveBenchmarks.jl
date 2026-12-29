<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# WaterWaveBenchmarks.jl

Compare the work two solvers need on the same wave to reach the same final error.

## Install

Use Julia 1.10 or later. Start Julia in any folder and paste these lines once.

```text
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.activate("WaterWaveLab"; shared = true)
Pkg.add(["WaterWaveBenchmarks", "WaveTimeSteppers", "WaterWaveBase", "FFTW"])
```

Start Julia with `julia --project=@WaterWaveLab` for comparisons of your own and for the programs of these pages. Only the saved comparisons have [an environment of their own](repeat.md).

## The trap in a tolerance

At one tolerance, counting calls favours a run that misses the target. At final relative error 10⁻⁶, measured on a work-precision curve as in [Hairer1993a](@cite), §II.10, pp. 249 to 253, the order reverses. The example is chosen from the archive for this contrast. The wave, a random sea in the dispersive turbulence model of [Majda1997](@cite) and [Zakharov2001](@cite), has the name [wave](@number).

[fair](@table)

[The same trials shown against tolerance and final error. Filled marks give the two comparisons.](@drawing:switch)

Only the last column estimates a cost. See [fairness](@manual) for the experiment and [costs](costs.md) for its arithmetic.

The example deliberately shows a reversal. Among common tolerances 10⁻⁴, 10⁻⁵ and 10⁻⁶ look for a cheaper run that misses and a more expensive one that hits, with both prices bracketed. Maximise the smaller advantage in direct counts and in prices, restricting labels to 22 characters for the drawing. This does not measure how often the order reverses.

## Read a saved sweep

Prepare [the environment of the comparisons](repeat.md), then start `julia --project=comparisons` in the WaterWaveBenchmarks folder. Use a fresh session for each program.

[read](@example)

To repeat the opening comparison, pass the name [wave](@number) as a Julia symbol to `read_runs`. Match the method and setting in `runs` and look up the corresponding price. The first two entries of a price row identify the wave and method. The third is the cost at the first requested error, or `missing`. The table is sorted by that price within a wave and grid. The original `runs` keep the settings, errors and counts.

## Choose a path

With an equation and no solver yet, follow [a first solver](first-solver.md) through all four libraries. To benchmark whole solvers on exact basins, sloping beaches, dam-breaks, steep beds or dispersive solitary waves, read [analytical benchmarks](analytical.md), [compare whole solvers](solvers.md) and the four hands-on [tutorials](tutorials.md). Otherwise choose a [wave](waves.md), check the [reference](trust.md) and bring [your solver](visitor.md). For a comparison across many waves see [scores](scores.md). If a price is missing, [check the trial](problems.md). The [list of public names](reference.md) gives signatures and examples. The [reproduction page](repeat.md) distinguishes reading a table from replacing measurements.

## Choose an equation

Read the [models](models.md) for the fields, units and exact waves behind each test.

[models](@models)
