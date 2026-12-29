<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Analytical benchmarks

Evaluate fourteen exact solver-agnostic water-wave benchmarks in arbitrary precision, with bathymetry, moving shorelines and analytical invariants. Use [`benchmark_names`](@ref) for the full list and [`benchmark`](@ref) to build a problem in `Float32`, `Float64`, `Double64` or `BigFloat`. Every benchmark lives on a `WaterWaveBase` domain (`BoundedBasinDomain`, `CoastalGridDomain` or `PeriodicBoxDomain`), queried with [`domain`](@ref), [`bathymetry`](@ref), [`evaluate`](@ref), [`shoreline`](@ref) and [`conserved_quantities`](@ref).

## Standing modes in closed basins

Use `:rectangular_sloshing` for linear standing waves in a closed tank ([Dean1991](@cite), pp. 62 to 63; [Lamb1916](@cite), §257, p. 433, Eqs. (1) to (5)), `:v_basin_rocking` for Lamb's antisymmetric rocking mode and `:v_basin_symmetric` for Lamb's even two-node mode in a 45° V-shaped basin ([Lamb1916](@cite), §258, pp. 435 to 436, Eqs. (2) to (5) and (11) to (13)). Query `evaluate(b, x, t)` for surface fields `(η, ψ, u, w)` or `evaluate(b, x, z, t)` for the interior potential and velocity `(η, φ, u, w)`. See [closed basins](@manual:basins) for the full derivations, including the exact linear energy `(g a² d / 8)(sec² s + sech² s)` of the symmetric mode where `tan s + tanh s = 0` and the missing factor `1/g` in Eq. (13) of [Lamb1916](@cite), p. 436.

[Exact standing modes in a 45-degree V-shaped basin and a closed rectangular tank at peak potential energy.](@drawing:basins)

[basins](@example)

## Moving shorelines and sloping beaches

Use `:carrier_greenspan_periodic` (plane beach, `m = 1`, [Carrier1958](@cite), pp. 98 to 101, Eqs. (2.1) to (2.14); see also [Synolakis1987](@cite), §2, pp. 524 to 526), `:carrier_greenspan_bay` (power-law bay `S(H) = C H^m`, default `m = 3/2`, [Rybkin2014](@cite), §2, pp. 419 to 421, Eqs. (2.15) to (2.28)) and `:carrier_greenspan_packet` (three-harmonic Bessel packet) for exact nonlinear shallow-water run-up. Pass `chart = :hodograph` to evaluate directly in `(σ, λ)` with `σ = 4√(m H)`, or use the default `chart = :physical` to invert `(x, t)` to machine precision whenever `Σ |A_j| k_j³ < 1`. Normalized Bessel eigenfunctions `calJ(ν, z) = ₀F₁(; ν + 1; −z²/4)` are computed in pure Julia across all floating-point precisions using Miller's stable downward recurrence ([Press2007](@cite), §5.4.1, pp. 220 to 221).

Use `:thacker_planar` for a one-dimensional planar oscillation in a parabolic canal ([Thacker1981](@cite), pp. 503 to 504, Eqs. (33) to (35)) and `:thacker_bowl` for a two-dimensional axisymmetric paraboloid in a circular bowl ([Thacker1981](@cite), pp. 504 to 505, Eqs. (43), (50) and (51)), both with optional Coriolis parameter `f`. Query `shoreline(b, t)` for the exact moving wet-dry boundaries. See [run-up and bowls](@manual:runup) for the caustic Jacobian proof and the exact bowl volume `V = π L² d₀/2` correcting the printed factor `η` in Eq. (47) of [Thacker1981](@cite), p. 505.

[Exact nonlinear moving-shoreline profiles on a Carrier-Greenspan beach and in a Thacker parabolic canal.](@drawing:runup)

[runup](@example)

## Dam-breaks, steep beds and dispersive waves

Use `:ritter_dambreak` for the dry-bed rarefaction wave (`H = 4h_L/9` and `u = 2c_L/3` at the dam site, [Stoker1957](@cite), §10.5, pp. 312 to 313) and `:stoker_dambreak` for the wet-bed rarefaction plus Rankine–Hugoniot hydraulic bore ([Stoker1957](@cite), §10.8, pp. 334 to 337). Use `shoreline(b, t)` to track the rarefaction tail, rarefaction head and shock front.

Use `:msv_steady_flow` for exact supercritical (`branch = :supercritical`) and subcritical (`branch = :subcritical`) steep-bed steady flows of the modified Saint-Venant equations over a smooth bump. The normalised depth `Z = H/d₀` solves `Z³ − (d(x)/d₀ + Fr²/2) Z² + (Fr²/2)(1 + d_x²) = 0` whenever `4α³ > 27β`, restoring the exact depth term `d(x)/d₀` in Eq. (2.24) of [Dutykh2013](@cite), p. 9771, and Eq. (4.87) of [Clamond2024](@cite), p. 58.

Use `:isgn_solitary` for the exact solitary wave of the improved-dispersion Serre–Green–Naghdi equations ([Clamond2015c](@cite), p. 251, Eqs. (47) to (50)), reducing to classical Serre at `β = 0` and attaining fourth-order linear dispersion at `β = 2/15` for smooth amplitudes `a/d < √(1 + 2/(3β)) − 1`, with the parametric quadrature evaluated by adaptive Gauss–Legendre panels ([Press2007](@cite), §4.6.1, pp. 183 to 184). Use `:bbm_solitary` for the dimensional solitary wave of [Peregrine1966](@cite), pp. 322 to 323, Eq. (3), and [Benjamin1972a](@cite), pp. 48 to 50, with its three exact invariants ([Cheviakov2023](@cite), p. 3, Eqs. (2.8) to (2.11)), and `:linear_2d` for an oblique two-dimensional linear gravity wave on a periodic rectangle ([Craik2004](@cite), pp. 5 to 6; [Dean1991](@cite), p. 62; [Lannes2013](@cite), §1.3.2, pp. 14 to 15). See [shallow-water and dispersive benchmarks](@manual:shallow-benchmarks) for every proof.

[Dam-break profiles, steep-bed modified Saint-Venant steady flows and improved-dispersion Serre solitary waves.](@drawing:shallow)

## Independent sixty-digit checks

Run `python3 docs/checks/analytical.py` with `mpmath` from the library folder to re-verify the analytical formulas of all fourteen benchmarks independently to forty to sixty decimal digits, including the closed-basin energy identity, Carrier–Greenspan hodograph equations, rotating Thacker bowls, Rankine–Hugoniot jumps, corrected steep-bed Bernoulli invariant and `iSGN(β)` steady differential equation. The Julia test suites `test/analytical.jl` and `test/solvers.jl` separately verify the public Julia evaluator and exported fifty-digit atlas values, including adaptive near-limit `iSGN(β)` inversion, non-finite coordinate guards and multi-threaded precision isolation.
