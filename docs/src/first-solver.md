<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Write a first solver

Build a solver for long waves on shallow water from its equation, check it against an exact solitary wave, and compare the price of three ways to run it.

See [first-solver](@manual) for the printed tutorial. The program goes through all four libraries. WaveTimeSteppers advances the wave. WaterWaveBase gives the solver the names by which other programs call it. WaterWaveTestSuite checks it, and WaterWaveBenchmarks measures what it costs. Start `julia --project=@WaterWaveLab` in any folder and run these lines once.

```text
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.add(["WaterWaveBase", "WaveTimeSteppers", "WaterWaveTestSuite",
         "WaterWaveBenchmarks", "FFTW"])
```

Then paste the six parts below one after the other into the same session.

## The equation and its exact wave

In the approximation of [Boussinesq1877](@cite), for long waves of small height, waves that travel to the right over water of constant depth `d` satisfy

`η_t + c₀ η_x + (3c₀/2d) η η_x − (d²/6) η_xxt = 0` with `c₀ = √(gd)`.

This regularised equation was derived for the mean velocity of the water in [Peregrine1966](@cite), p. 322, Eq. (3). This velocity is `c₀η/d` to leading order. Its well-posedness and mathematical structure were analysed in [Benjamin1972a](@cite), pp. 48 to 50. On an unbounded line a solitary wave of any height `a > 0` solves it exactly,

`η = a sech²(κ(x − x₀ − ct))` with `c = c₀(1 + a/2d)` and `κ² = 3a/(2d²(2d + a))`.

To see this, insert a wave that moves at the speed `c` and integrate once. This leaves `(c₀ − c)η + (3c₀/4d)η² + (cd²/6)η″ = 0`. The profile obeys `η″ = 4κ²η − 6κ²η²/a`. The terms in `η` give `c − c₀ = (2/3)cd²κ²`, those in `η²` give `3c₀/4d = cd²κ²/a`, and together they give the two formulas. On the period of 240 m the tails of the wave are smaller than the rounding errors where the two ends meet.

In Fourier space the derivative in time is alone on its side after a division by `1 + d²k²/6`. With `G = −ik/(1 + d²k²/6)` each coefficient `û` of `η` follows `dû/dt = c₀Gû + (3c₀/4d)G F(η²)`, where `F(η²)` is the coefficient of `η²`. The first term is the linear part, which WaveTimeSteppers advances exactly. The second is the force. Following the two-thirds dealiasing rule of Orszag (1971) reviewed in [Canuto2006](@cite), §3.4.2, pp. 134 to 135, the program leaves the upper third of the wavenumbers out of the initial wave and of the force, before the product and after it. No product of two waves then comes back disguised as a longer one.

[first-1](@example)

[The exact crest starts at 96 m. Its height and width stay fixed as it moves to the right. The later profiles give the two positions at which the solver will be tested.](@drawing:first_crest)

A phase ratio below one says that the force changes more slowly once the rotation of the free waves is taken out. The [rule](https://waterwavelab.org/docs/WaveTimeSteppers/choose.html) of WaveTimeSteppers then proposes `LawsonDP54()`, which pairs the integrating factor of [Lawson1967](@cite) with the embedded pair of [Dormand1980](@cite).

## The solver

The equation keeps three integrals constant, see [Cheviakov2023](@cite), p. 3. For long waves of small height they approach the excess volume, the wave momentum `ρ ∫ ηv dx` with the velocity `v = c₀η/d`, and the energy, all per unit width,

`∫ η dx`, `ρ√(g/d) ∫ (η² + (d²/6)η_x²) dx` and `ρg ∫ (η² + η³/2d) dx`.

The waves travel one way only, so there is no velocity to turn round. The mirror image at the first point of the grid takes its place, since it conjugates the Fourier coefficients of a real field.

[first-2](@example)

## The checks

The three integrals of the exact wave are `2a/κ`, `ρ√(g/d)(4a²/3κ + 8a²d²κ/45)` and `ρg(4a²/3κ + 8a³/15dκ)`. The function `check_solver` compares them with those of the solver. It follows the wave to both times and compares the surface with the formula at every point. Then it sends the mirror image on its way for the same time, and compares the end with the mirror image of the start. The surface is measured in metres. Momentum and energy run into thousands of their units, so each has an allowance of its own.

[first-3](@example)

Each row shows the measured value and its bound. Read `report.unchecked` for what nobody has tested yet.

## A wrong sign

Give the force the wrong sign, a slip of the pen, and run the same checks.

[first-4](@example)

[Both waves start from the same profile. With the sign reversed, the numerical crest falls behind the exact one and a trough opens in its wake. The panels show the central part of the 240 m period.](@animation:first_sign)

The volume, the momentum and the way back still pass, because they hold for both signs. The energy notices, since its cubic term carries the sign. So does the exact wave, which is wrong by more than three quarters of its height. A quantity that both equations conserve cannot tell them apart.

## The price

Three methods follow the wave for ten seconds, compared on a common achieved final error as in the work-precision studies of [Hairer1993a](@cite), §II.10, pp. 249 to 253. The last column estimates the calls of the force that each needs for a final relative error of 10⁻⁶.

[first-5](@example)

The rule was right. The default needs four times as many calls on this wave. See [costs](costs.md) for the way in which this price is measured.

## A question without a formula

A high wave overtakes a low one. For the equation of [Korteweg1895](@cite) on the line, the two-soliton formula of [Hirota2004](@cite), pp. 43 and 49, shows that both come out in the end as they went in, only displaced. Here no formula is known, and the encounter leaves something behind, see [Cheviakov2023](@cite), p. 2. The period is 900 m long, and each wave passes its end once.

[first-6](@example)

[Above, the surface at the start (dashed) and after 235 seconds. Below, the same surface on a scale ten thousand times finer, where the two waves leave the frame.](@drawing:overtaken)

The high wave ends [ahead](@number) m ahead of the place that it would have reached alone, and the low one [behind](@number) m behind. A train of small waves follows them, within a tenth of a millimetre of still water. Is it real? We followed the waves again with 2187 and 3001 points, with a tolerance a hundred times larger, and with another method. On the first 310 m, behind both crests, the surfaces differ by less than one part in fifty thousand of the deepest trough. An error of the grid or of the steps would change from one run to the next, so the small waves belong to the equation.

## What to try next

The report also names six things that it did not check. Two of them matter here. For the order in time run the wave for four seconds with 8, 16 and 32 equal steps (`step = 4/8` and so on in place of `rtol`) and give the errors to [`check_order`](https://waterwavelab.org/docs/WaterWaveTestSuite/refine.html). Each halving divides the error by 32 or a little more, as it should for a method of order five. For the grid set `n` to 99, 129, 159 and 189 in the first part, and run the first two parts again each time. Then change the equation. To bring a wave of your own into the comparison, see [visitor](visitor.md).
