<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Compare costs

Estimate how many nonlinear calls or seconds two solvers need to reach the same final error, and so which solver is faster. Comparing work against achieved global accuracy rather than nominal tolerance follows the work-precision standard of [Hairer1993a](@cite), §II.10, pp. 249 to 253, Figs. 10.5 and 10.6. Call [`compare`](@ref) for the raw trials and [`cost_at`](@ref) for prices at one or more positive final errors. Use `cost=:seconds` for elapsed time. Read `failure` before interpreting a missing price.

## Search the settings

Automatic sweeps reduce tolerances by decades from 0.01 or double step counts from eight. Two extra settings divide a crossing or an interval touching a budget stop into logarithmic thirds. A lone final success prompts a finer trial where possible. Explicit settings run in the order supplied without extra trials.

Each invocation gets a separate budget. The default is 200,000 nonlinear calls. The disturbed train and the extra travelling train grids use 5,000,000 per trial. The counter cannot interrupt work that never increments it.

For built-in methods order explicit tolerances strictly between zero and one from large to small, or positive whole counts from small to large. Equal neighbours are allowed. Use distinct method names. A solver of your own requires explicit settings.

The automatic coarse pass ends by `10^(−ceil(−log₁₀ ε))` or `2⁶⁰` steps. Stop earlier below the smallest target, at a budget stop that follows a trial within the budget or after three budget stops in a row. Test crossings in either direction. For confirmation halve the last tolerance or increase the count by a factor `2^(1/3)` rounded up. If a budget stop bounds this interval use the geometric midpoint, rounding counts down. Skip duplicates. See [search](@manual:sweep).

## Find the last miss

Preserve coarse-to-fine order. Remove budget stops, whose `failure` reads `evaluation budget exhausted`. Count breakdowns as misses. Starting at the fine end require two uninterrupted hits for an automatic sweep, one for an explicit list. The following extract shows the selected neighbours for [case](@number).

[turn](@table)

For calls, skip uncounted hits when choosing the price. They still test accuracy. Never merge groups with different targets, grids, parameters, precisions or sweep types. See [last](@manual).

Each row holds `wave`, `method`, `setting`, `error`, `evaluations`, `seconds`, `failure`, `points`, `reference`, `precision`, `parameters` and `automatic`. An empty `failure` means that the run finished. Filter these named tuples directly or use `show(io, MIME("text/csv"), table)`. For a document use `text/markdown`. The reference label hashes Julia’s full representation of the equation, duration, grid, wavenumbers, initial state and target. Compare labels within one Julia version and keep the states for comparisons across versions.

## Interpolate once

The opening pair gives the following brackets for a target of 10⁻⁶.

[bracket](@table)

Let the miss have error a and cost A and the hit error b and cost B. For a target `ε` with finite `a > ε > b > 0` and `0 < A < B` use `θ = log(ε/b)/log(a/b)` and `B^(1−θ) A^θ`. Otherwise use the observed hit if priced. With no qualifying hit leave the price missing. The last column, `smallest_error`, then tells how close the solver came. See [price](@manual) for the proof and limitations.

## Time a run

Use `repeats=0` for counts alone. The default warms up first and reports the shortest of two timed runs, stopping after the first timed run if it took at least half a second. Errors and counts must repeat exactly. Time includes internal solves. The calculation of the reference and the measurement of the error are outside the clock.

## When does a polynomial help?

For `u′ = λu + N`, generalized and modified Lawson methods, combining the integrating factor of [Lawson1967](@cite) with the polynomial force subtraction of [Eichwald2013](@cite), Chapter IV, pp. 61 to 64, can integrate a polynomial approximation to a slow force with the linear part. Otherwise the underlying Lawson method takes over. The scalar tests are as follows.

* Require `|Im(hλ)| + Re(hλ) ⩽ 1`.
* Require `|λu + N| ⩽ |N|`. For `Re(hλ) ⩽ −1` use `Re((λu + N) N̄) ⩽ |N|²` instead.
* From the second step require `|hN′| ⩽ |N|` and `|N′| ⩽ |N′ − λN|` for the last difference quotient.

Without arguments `GeneralizedLawson()` takes `LawsonDP54()` (using the pair of [Dormand1980](@cite)) and degree two. On the solitary packet `:soliton` degree one costs nearly the same.
