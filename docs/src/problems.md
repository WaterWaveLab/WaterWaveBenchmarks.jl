<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# When a comparison goes wrong

Trace a missing price, a failed trial or a surprising ranking back to the settings and measurements that produced it.

## Why is a price missing?

Inspect `failure` and the final errors in the original order. The [last miss](costs.md) can invalidate an earlier success. A run stopped by the budget supplies no final error. The column `smallest_error` of [`cost_at`](@ref) shows how close the solver came. A value near one means a wrong answer, often coefficients that lack the division by the number of points. If calls are missing, check whether the [solver](visitor.md) counts nonlinear evaluations. For a missing time check whether timing was requested for that setting.

## Why did a trial fail?

Check the number of fields, their axes and their element types against `w.initial`. Use a fresh copy of each array. If a field becomes nonfinite, follow the [time integration checks](https://waterwavelab.org/docs/WaveTimeSteppers/problems.html) before changing the budget.

## Why did the ranking change?

Compare the wave, grid, precision and [reference](trust.md) first, separating grid errors from time errors as in [Roache1997](@cite), p. 123. Then look at the [worst ratio](scores.md) and the wave that sets it. A single difficult wave can decide the order. A comparison at equal local tolerance answers a different question from a work-precision comparison at equal final error ([Hairer1993a](@cite), §II.10, pp. 249 to 253).
