<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial: Compare finite-volume schemes on bores and moving shorelines

We compare first-order Rusanov against second-order MUSCL–Hancock with hydrostatic reconstruction across discontinuous bores and moving shorelines. The schemes follow [Toro2009](@cite), §14.4, pp. 505 to 508, and [Audusse2004](@cite), §2, p. 2053, Eqs. (2.9) to (2.14), tested on the wet-bed dam-break of [Stoker1957](@cite), §10.8, pp. 334 to 337, and the parabolic canal of [Thacker1981](@cite), pp. 503 to 504 (see [shallow-water proofs](@manual:shallow-benchmarks)). All five blocks below share one Julia session (start Julia as on [the first page](index.md); the complete script is `docs/examples/tut_shallow.jl`).

## Step 1: Exact Rankine–Hugoniot jump, Thacker volume and numerical fluxes

First verify the exact Rankine–Hugoniot jump and Thacker's volume and define the numerical fluxes.

[tut_shallow-1](@example)

[Read upwards from the dam at time zero. The shaded rarefaction spreads left while the bore moves right. A region of uniform depth separates them.](@drawing:dam_fronts)

## Step 2: Minmod reconstruction and half-step MUSCL–Hancock predictor

Next implement minmod-limited linear reconstruction and the half-step MUSCL–Hancock predictor, verifying exact still-water preservation on a sloped stencil.

[tut_shallow-2](@example)

## Step 3: Hydrostatic reconstruction and wet-dry positivity

Now assemble the hydrostatic interface reconstruction and time loop, verifying exact lake-at-rest equilibrium (`H + z_b = const`, `u = 0`) and nonnegative depth `H ⩾ 0` on Thacker's partly dry parabolic bed.

[tut_shallow-3](@example)

[The circles follow both shorelines of the parabolic canal through an oscillation. Their separation stays at 20 m. At half a period the water has moved from the right bank towards the left.](@animation:canal_shores)

## Step 4: Confront bores and moving shorelines on 160 cells

On `N = 160` cells, first-order Rusanov smears Stoker's bore and rarefaction corner, whereas MUSCL–Hancock sharpens the front without oscillations, conserves total water volume to machine precision and locates Thacker's moving wet-dry shorelines within less than one cell width.

[Stoker dam-break finite-volume profiles and two-case work-precision curves across Stoker and Thacker benchmarks.](@drawing:tut_shallow)

[tut_shallow-4](@example)

## Step 5: Price, score and check leave-one-out stability

Sweep both schemes with [`compare_solvers`](@ref), price both work (`cost = :cost`) and wall-clock time (`cost = :seconds`) at relative depth error 0.02 (the estimated work for MUSCL–Hancock is [tutMusclStoker](@number) cell updates on Stoker and [tutMusclThacker](@number) on Thacker versus [tutRusStoker](@number) and [tutRusThacker](@number) for Rusanov), rank with [`score_methods`](@ref) and verify robustness with [`leave_one_out`](@ref). Work counts cells times sweeps. The filled markers in the right panel show interpolated work at the requested error. On the dam break, MUSCL–Hancock brackets the target with errors `0.02587` and `0.01715` at `2000` and `7840` cell updates. The first leader uses both problems and the next two omit one problem each. See [finite-volume tutorial](@manual:tut-shallow) and return to [all tutorials](tutorials.md).

[tut_shallow-5](@example)
