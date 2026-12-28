<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Choose a wave

Read the [models](models.md) for the equations and units. Choose a wave that exposes a phase error, an unresolved crest or a missed balance. Use [`wave_names`](@ref) for the list and [`wave`](@ref) for a fresh problem. Each wave has private work arrays. Treat `w.initial`, `w.x`, `w.k` and the linear rates as read-only. Use `deepcopy(w.initial)` for the state.

## Check a phase

Use `:linear` for a gravity wave in elevation and surface potential. Use `:plane_wave` for a single nonlinear frequency. Their amplitudes can stay correct when the phases are wrong. Both are controls outside the rankings. See [model-small](@manual) and [model-mmt](@manual).

[The initial fields are solid. The dashes give the later fields at times 0.25 and 0.75 respectively.](@drawing:phase)

For linear and Serre waves, `volume` integrates `d + η` and `excess_volume` integrates `η` over a period per unit width. The Hamiltonian `energy` uses unit density and width. Each half of the linear travelling wave energy, kinetic and potential, has spatial mean `g a²/4`.

[period](@example)

## Follow a packet

Choose `:soliton` for translation, `:bound_state` for compression and recurrence, or `:breather` for a periodic peak. Measure the full complex error. See [packets](@manual).

[The envelope magnitudes start on the solid curves. The dashes show translation, compression and return towards a uniform state.](@drawing:packets)

For the translating packet reduce `z = x − vt` by the nearest multiple of the length L. The carrier matches at the seam since `vL = 12π`. The slopes of the tails can still differ. For the other two packets write `ψ = exp(iωt) P/F`. The identity `F Fₓₓ − Fₓ² = |P|² − I F²` removes the cubic term after differentiation. Use background intensity `I = 0` for the pair and `I = 1` for the breather. See [two checks](@manual:packet-proof) for the proof.

## Test a balance or a collision

Compare `:steady_train` with `:cnoidal`. The mean changes by one sixth. The field of `:disturbed_train` adds five Fourier pairs and needs a numerical target. See [trains](@manual).

The first sample moves when the grid changes. The library keeps the 65-point disturbance fixed in physical space by multiplying each original increment by `exp(iπ j (1/n − 1/65))`, with conjugate partners. When comparing coefficients across grids, express both states at the same origin.

[The two exact trains at zero and one, then the disturbed initial profile.](@drawing:trains)

## How are the cnoidal waves evaluated?

The quarter period K₀ of the Jacobi cosine at parameter one half fixes the speed and the mean depth of the periodic Serre wave. Start with `a = 1` and `b = 1/√2`. Replace both simultaneously by `(a+b)/2` and `√(ab)` until `a − b ⩽ 2ε`, where ε is the spacing above one. Take `K₀ = π/(a+b)`. The integral that defines K₀ keeps its value in each update, and the gap decreases quadratically. See [quarter](@manual) for the proof.

Write `p = π/K₀` and `q = exp(−π)`. For `Y = cn²(z | 1/2)` use the series

```text
Y = π/(2K₀²) + 4p² Σ j qʲ cos(jpz)/(1 − q²ʲ).
```

Start at one and stop before the first `j² qʲ ⩽ ε/100`. Replace the cosine by `−jp sin(jpz)` for the slope and use `Y″ = 1 − 3Y²`. Before rounding the omitted terms are below ε/7 for the value and ε/4 for the slope, see [nome](@manual). A large argument can lose phase in the product itself. The table counts mean updates and harmonics and gives the largest defect in `(Y′)² = 2Y(1 − Y²)` at 65 points in a period.

[elliptic](@table)

## How can a small answer overflow?

Use `:overtaking` to check crest positions after the encounter. The exact formula describes the line. Stay within the time window specified in [collision](@manual).

[The central region initially and at the meeting time.](@drawing:collision)

For the bound pair put `r = exp(−|x|)` and multiply both parts of the quotient by `2r⁴`. Each `cosh(jx)` then gives `r⁴⁻ʲ + r⁴⁺ʲ`. For the collision use four positive terms `V = (1, exp θ₁, exp θ₂, exp(θ₁+θ₂)/9)`. With `pⱼ = (log Vⱼ)′` the field is twice the weighted variance of the slopes. Form the weights W by subtracting `max(0, θ₁) + max(0, θ₂)` inside each exponential. Sum `2(pⱼ−pₗ)² Wⱼ Wₗ` over unordered pairs and divide by `(Σ Wⱼ)²`. The common scale cancels and `Σ Wⱼ ⩾ 1/9`. See [derivation](@manual:safe).

At time zero the third column counts nonfinite values in the direct complex quotient and in the unscaled sum of the four terms respectively. The last column compares the scaled single precision coefficients with double precision.

[scaling](@table)

The translating packet and the isolated Serre wave wrap their moving coordinates into the box. At time zero divide the larger modulus at the ends by the largest sampled modulus. Use elevation for Serre. A tail measures neither the jump nor the slope mismatch.

[ends](@table)

## Resolve a moving front or a growing mode

The cases `:viscous_bore` and `:carried_bore` put the same front in two currents. The latter includes the current in the relative error denominator. The case `:falling_film` has growing long modes and fast short-wave damping. See [model-burgers](@manual) and [model-film](@manual).

[Velocities initially and after five time units, then the initial film disturbance.](@drawing:viscous)

The velocity without the current is `u = −2ν φ_x/φ` for `φ = 1 + A exp(−νt) cos x`, `A = 0.99`, `ν = 0.05`. For the transformation see [Hopf1950](@cite), pp. 203 to 204, Eqs. (4) to (5), and [Cole1951](@cite), p. 230, Eqs. (20) to (21). At the periodic seam the initial slope is `−9.9`. The fastest mode decays by a factor of e in about `0.00024` time units. Write `q = A/(1 + √(1 − A²))`. The initial sine coefficients are `−4ν(−q)ʲ` for positive j, so the relative norm past mode 288 is `q²⁸⁸ < 2 × 10⁻¹⁸` and decreases afterwards.

The heat profile must stay positive. Require `0.99 exp(−νt) < 1` in the working precision, or `t > log(0.99)/ν` before rounding. At equality the logarithm is singular.

In the film, nonlinear transfer feeds short damped modes from growing modes with `0 < |k| < 1`. See [Oron1997](@cite), pp. 970–971, equations (6.2) and (6.7), for the moving frame. In [Saprykin2005](@cite), section I, take the streamwise equation without dispersion and put `u = 4H`. Check [time and space errors](trust.md) separately.

## Keep a random realisation fixed

For `:turbulence` and `:damped_turbulence` hold `largest` fixed when changing the odd grid size. It fixes the excited band and the high-frequency damping scale. See [random](@manual).

[The same initial modulus in the two experiments.](@drawing:seas)

Both `:focusing_sea` and `:defocusing_sea` require 511 points. Their stored coefficients follow a long preparation. The sign and the sink differ. See [developed](@manual).

[Initial magnitudes for the two developed seas on a common scale.](@drawing:developed)

The coefficient ν of the sink can vanish in single precision while `1024¹⁶` overflows. Form `ν × 1024¹⁶` in double precision before conversion and multiply by `(|k|/255)¹⁶`. Keep the zero mode fixed and remove the mean before and after the cubic product.

## Pay for a velocity solve

The equations of Serre, often named after Green and Naghdi as well, describe long waves that need not be low. Use `:serre_solitary` for a single crest or `:serre_cnoidal` for a periodic train. The state holds elevation and `G = H u − (H³ u_x)_x/3`. Recovering velocity is part of each nonlinear call. The grid preserves volume and the mean of `G`. The energy of the continuous equations can drift either way on the grid. See [water](@manual).

[The solitary and periodic elevations at zero and ten.](@drawing:depth)

For a wave of speed c and zero mean discharge, `H(u−c) = −cd` and `G = cη − cd(ηₓ² + Hηₓₓ)/3`. Integrating the equation of travelling waves gives `c²d² Hₓ²/3 = g(H−h₁)(H−h₂)(h₃−H)` with `c²d² = gh₁h₂h₃`, see [roots](@manual). Equal lower roots give the isolated crest. Equally spaced distinct roots give a periodic train with the mean fixed by the constant term of Y.

Recover u from `Au = Π(Hu) − ∂ₓΠ(H³uₓ)/3 = G`, with Π the projection onto the retained modes. Require `H = d + Re η > 0` at each fine node, also for energy. The inverse at rest has entries `Mⱼ = 1/(d + d³kⱼ²/3)`. Use the free rates `(−ikdMĜ, −ikgdη̂)` and subtract them from the full rates for the remainder. The frequency satisfies `ω² = gdk²/(1 + d²k²/3) < 3g/d`. At final error 10⁻⁶ the periodic wave costs an estimated [callsLaw](@number) calls for `LawsonDP54()` and [callsETD](@number) for `ETDRK43()`. The frequency bound alone cannot predict the cheaper method.

## How many conjugate gradient updates?

Start from `u = 0`, `r = G`, `p = Mr` and `ρ = ρ₀ = (r, p)` using the real part of the coefficient inner product. Before each of at most `2n` updates return if `ρ ⩽ ε²ρ₀`, including zero data. Otherwise take

```text
v = Ap,  α = ρ/(p,v)
u ← u + αp,  r ← r − αv
σ = (r,Mr),  p ← Mr + (σ/ρ)p,  ρ ← σ.
```

Exhausting the passes without a return fails the solve. For `l ⩽ H/d ⩽ r` with positive l, the eigenvalues after symmetric preconditioning lie between `a = min(l, l³)` and `b = max(r, r³)`. In exact arithmetic the error in the energy norm after s updates is at most `2((√b−√a)/(√b+√a))ˢ` times the initial error. See [iteration](@manual:velocity) for the iteration and [proof](@manual:conditioning) for the proof.

[velocity](@table)

Low and high give the extrema of the initial depth ratio. The bound is `b/a`. The fresh relative residual `‖Au−G‖/‖G‖` uses a different norm from the stopping test.

## Read the fields

The Fourier order on `n = 2K + 1` points is `0, …, K, −K, …, −1` with the phase origin at the first sample. The forward transform is divided by n. Use [`on_grid`](@ref) for physical fields. Read [grid](@manual) before changing grids or substituting a different nonlinear product.

Read the equation, parameters and source in `w.equation`, `w.parameters` and `w.source`. Use `exact_solution(w, t)` where a formula exists. The linear fields are `(η, ψ)` and the Serre fields are `(η, G)`. The library pads products before projection to avoid aliasing.

## How fine must the product grid be?

The supplied waves require odd `n ⩾ 5` and at least single precision. Load the package `GenericFFT` first for `T = BigFloat`, since FFTW transforms single and double precision alone. The disturbed train needs eleven points or more. The random seas need `2 ⩽ largest ⩽ K+1` and at least seven points with the default `floor(2K/3)`.

A product of p factors reaches mode pK. Avoid copies in the retained band by choosing the first power of two `m > (p+1)K`. Keep the first `K+1` entries, move the last K to the end and fill the gap with zeros. Multiply the unscaled inverse sums, divide the forward transform by m and read the same slots. The Serre flux `H³uₓ²` needs five factors. See [proof and trials](@manual:fine-grid).

[padding](@table)

Omitting padding changes the final coefficients by [aliasSea](@number) for the random sea on 63 points at time one and [aliasTrain](@number) for the travelling train on eleven points at time five, relative to the unpadded answers.
