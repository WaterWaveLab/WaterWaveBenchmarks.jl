<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial: Verify a closed-basin potential-flow solver

Closed tanks with rigid sloping walls catch boundary-condition errors that periodic grids never see. Here we check the exact geometry, frequencies and right-wall impermeability `u = w` of the 45° V-shaped basin modes of [Lamb1916](@cite), §258, pp. 435 to 436 (`:v_basin_rocking` and `:v_basin_symmetric`, see [closed basins](@manual:basins)), then compare a harmonic Trefftz boundary-collocation Dirichlet–Neumann solver ([Kita1995](@cite), §1, p. 3) with and without rigid-wall rows. All four blocks below share one Julia session (start Julia as on [the first page](index.md); the complete script is `docs/examples/tut_basin.jl`).

## Step 1: Exact basin geometry, frequencies and wall impermeability

[tut_basin-1](@example)

[The arrows show the symmetric mode at 0.4 s in the resting basin. An arrow of length 0.1 m represents a speed of 0.011 m/s. Along either wall the velocity points along the slope.](@drawing:basin_flow)

## Step 2: Harmonic Trefftz basis and machine-precision rocking mode

With the complex harmonic powers `((z + d + i x)/(√2 d))ⁿ`, Laplace's equation holds identically inside the fluid. Because the rocking mode is a degree-two harmonic polynomial, `M = 4` reproduces both `ψ` and `w = φ_z` to machine precision.

[tut_basin-2](@example)

[The next test uses the symmetric mode. Two nodes stay fixed as the sides rise and the centre falls. Elevation is measured in centimetres above the resting surface, with position in metres.](@animation:basin_nodes)

## Step 3: Controlled breakdown from omitting wall rows

At degree twelve, omitting the impermeable side-wall rows still fits `ψ` on `z = 0` to 10⁻⁹ on the symmetric two-node mode, yet the vertical velocity `w` stalls above thirty per cent error because harmonic polynomials leak through the submerged walls.

[tut_basin-3](@example)

## Step 4: Work-precision sweep with compare_solvers and cost_at

Sweeping `M ∈ {4, 6, 8, 10, 12}` with [`compare_solvers`](@ref) and pricing at Dirichlet–Neumann error 10⁻⁶ with [`cost_at`](@ref) separates the wall-enforced solver cleanly from the leaking shortcut. See [closed-basin tutorial](@manual:tut-basin) and return to [all tutorials](tutorials.md).

[tut_basin-4](@example)

[Without the wall conditions, the potential error drops below the target at degree ten while the velocity error stays large. Enforcing both walls brings the velocity error below the same line at degree twelve.](@drawing:basin_walls)
