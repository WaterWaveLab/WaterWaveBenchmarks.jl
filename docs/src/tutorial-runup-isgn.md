<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial: Probe multi-precision run-up, dispersive ceilings and steep beds

Check physical-chart inversion on sloping bays across three precisions, test the smooth-crest ceiling of the improved-dispersion Serre–Green–Naghdi solitary wave and verify steep-bed modified Saint-Venant steady flow conservation. All three blocks below share one Julia session (start Julia as on [the first page](index.md); the complete script is `docs/examples/tut_runup_isgn.jl`).

## Step 1: Power-law bay run-up across Float32, Float64 and BigFloat

In a power-law bay `S(H) = C H^m` (`:carrier_greenspan_bay`, extending the sloping-beach transformation of [Carrier1958](@cite), pp. 98 to 101, as formulated in [Rybkin2014](@cite), §2, pp. 419 to 421), check dry-bed masking landward of [`shoreline`](@ref) and verify physical-chart inversion across `Float32`, `Float64` and 256-bit `BigFloat` (see [caustic Jacobian](@manual:cg-caustic)). The lower bound `delta_break` applies at the shoreline. The printed `J_c` is the Jacobian factor at an interior point.

[runup part 1](@example:tut_runup_isgn-1)

[The bay shoreline reverses direction at the highest and lowest water levels. Both plots use the same dimensionless physical time. Positive velocity points seaward.](@drawing:bay_contact)

[The circle marks the wet edge on the sloping bed. Each snapshot holds physical time fixed across the bay. The axes use dimensionless beach units.](@animation:bay_runup)

## Step 2: Improved Serre–Green–Naghdi ODE and smooth-crest ceiling

Check the improved-dispersion Serre–Green–Naghdi solitary wave (`:isgn_solitary`, [Clamond2015c](@cite), p. 251) against its steady differential equation in `Float64` and `BigFloat`, and test the smooth-crest ceiling `a/d < √6 − 1 ≈ 1.44949` (see [smooth-crest ceiling](@manual:isgn-ceiling)).

[runup part 2](@example:tut_runup_isgn-2)

[Both solitary waves have the same crest height and speed. Subtracting the classical elevation reveals a difference of several millimetres on the flanks, even though the improved wave decays more slowly far away.](@drawing:solitary_difference)

## Step 3: Steep-bed modified Saint-Venant steady flow

On steep-bed steady flow (`:msv_steady_flow`, [Dutykh2013](@cite), pp. 9770 to 9772; [Clamond2024](@cite), §4.7.3), verify discharge and steep-bed Bernoulli conservation to 10⁻¹⁴ and measure the gap against hydrostatic shallow-water theory (see [steep-bed cubic](@manual:msv-cubic)). Return to [all tutorials](tutorials.md).

[runup part 3](@example:tut_runup_isgn-3)
