<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Add a solver or wave

Enter your own solver or wave in a comparison and check that the work is counted fairly. Give the solver a wave and one setting. Return the final state as Fourier coefficients with the same shape, field order and precision.

## Bring a solver

Count every nonlinear evaluation, including rejected steps and any extra stages. Calling `w.problem.nonlinear!` does this automatically. Otherwise increment `w.evaluations[]` yourself. Leave the original fields and rates unchanged. Returning a different element type in even one field fails the trial, and so does an exception. The table keeps its first line and the comparison goes on. The check cannot detect lower precision used internally.

The following program uses a midpoint in rotating coordinates, following the integrating-factor transformation of [Lawson1967](@cite), pp. 372 to 374, for a single diagonal field. It calls the same padded product as the built-in solver.

[visitor](@example)

Inspect `t` for the raw data and `p` for the prices. Every solver of the same call receives the same settings. Use [`equal_steps`](@ref) for a step count. For unrelated settings make separate calls with a common target and distinct names. Join their tables with `[t1; t2]`. The column `smallest_error` of the prices tells a wrong solver from a slow one. If it stays near one, check that your solver returns `fft(u) ./ length(u)`. See [visitor](@manual).

## Bring a solver that works with samples

This visitor advances samples of a real wave with an integrating factor and real transforms of its own, as Program 27 of [Trefethen2000](@cite) does. It starts from the coefficients in `w.initial`, returns coefficients, and counts its own products.

[samples](@example)

The target is the exact wave, so that the error of its derivatives counts as well as that of its steps. With the default target a solver is judged against the library's equations on the same grid. The coefficients of a real wave keep the symmetry `û₋ⱼ = ûⱼ*`. See [samples](@manual).

## Bring a wave

The cubic equation of [Zakharov1968](@cite) admits a single mode with `ω = k²/2 − a²`. This example gives an ordinary problem, the initial state and the exact wave to the constructor [`BenchmarkWave`](@ref), which counts the calls itself.

[add](@example)

Give the full spectrum `fft(u) ./ n` with the wavenumbers of `fftfreq(n, n)`, also for a real wave. Pass the resulting wave directly to [`compare`](@ref). For a wave of many modes evaluate the product on a finer zero-padded grid ([Canuto2006](@cite), §3.4.2, pp. 134 to 135), see [padding](@manual). A sea over a rectangle takes the pairs `x = (x, y)` and `k = (kx, ky)`, matrices of coefficients `fft(u) ./ length(u)` with x along the first axis, and an exact wave `profile(x, y, t)`. For a lasting addition register it in `src/waves.jl`, document parameters and units and test the equation independently. A new family member requires new comparisons and complete coverage for any score involving it. Keep single-frequency controls outside the ranking. See [new](@manual).

## What can the comparison detect?

Use at least two samples per axis. The initial fields set the common floating precision for axes and duration. The duration must remain finite and positive. Check again after conversion since the constructor checks the supplied value. A complete spectrum can still have the wrong scale or order. Check the transform independently.

Pass `parameters = (; envelope = true)` for a complex envelope or `parameters = (; envelope = false)` for a real field when a very small imaginary part matters. A complex return anywhere on the grid at either time endpoint identifies a complex profile. Without a profile the inverse sum v supplies evidence if `max |Im v| > 100ε max(1, max |v|)` in any field. Otherwise reconstruction can require an explicit choice.

Each visitor gets a fresh copy. Keep the axes, initial data and linear rates intact. Return finite fields of the same axes and element types. Under a call limit the count must never decrease. A refused call stops before the force is evaluated. Failures give infinite error. A warning asks about normalisation if there are successful finite trials but none below half relative error. The checks of [checks](@manual:inputs) cannot identify an unannounced change of equation. Keep the CSV rows for arithmetic since displayed prices are rounded.

## Compare two methods on a new wave

Here the same carrier runs on 65 points for five time units. The constructor accepts ranges for `x` and `k`. Supply `profile` to identify a complex wave from its values. For a real field without a profile set `parameters = (; envelope = false)`.

[plane](@example)

For one diagonal field read the linear rates from `w.problem.linear.rates[1]`. Each visitor starts fresh. A split step can be a visitor too. It alternates half a step of dispersion, a rotation of the samples from `ψ` to `ψ exp(ih|ψ|²)` and another half step of dispersion, as in [Agrawal2007a](@cite). For the packet `:soliton` ([Zakharov1972](@cite)) it takes the cubic term on the original 511 points. At the start this term differs from the padded product by about `2 × 10⁻¹²` in relative Euclidean norm. The difference grows on coarser grids. Transform lengths also differ, so equal counts need not mean equal times.
