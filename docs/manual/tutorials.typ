// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Hands-on tutorials <tutorials>

A wave can look right at the surface and still cross a solid wall. Start by comparing the surface potential and the vertical velocity in a closed basin. Then follow a bore and a moving shore, check how far a smooth wave can grow, and ask what a trip back to the initial state proves. Run each section in order in a fresh Julia session with `WaterWaveBenchmarks`. The reversal test also imports `WaterWaveBase`. Timings depend on the machine.

== Verifying a closed-basin potential-flow solver <tut-basin>

Closed basins with rigid sloping walls expose boundary-condition errors that periodic Fourier grids cannot detect. Here the decision is whether a boundary-collocation Dirichlet–Neumann solver for linear potential flow genuinely enforces impermeability on the sloping walls of a $45 degree$ V-shaped basin, rather than merely fitting the free-surface potential on $z=0$.

*Analytical baseline.* On the $45 degree$ basin of still depth $d=1$ m (`:v_basin_rocking` and `:v_basin_symmetric` from @basins, following #cite(<Lamb1916>,supplement:[§258, pp. 435--436])), the still depth is $d(x)=d-abs(x)$, the outward unit normal on the right sloping wall $x=z+d$ is $(1\/sqrt(2),-1\/sqrt(2))$, and the impermeability condition $partial_n φ=0$ reduces to $u=w$ along that wall. For the symmetric mode, the wavenumber $k$ satisfies $s=k d approx 2.36502$, the root of $tan s + tanh s = 0$ between $π/2$ and $π$. The first block checks the geometry, both angular frequencies ($ω_"rock"=sqrt(g\/d)$ and $ω_"sym"=sqrt(g k tanh s)$), the moving contact line of the rocking mode, and the interior normal-flux residual directly against #name("evaluate").

#example("tut_basin-1")

#drawing("basin_flow", placement:none, width:98%, caption:[The arrows show the symmetric mode at 0.4 s in the resting basin. An arrow of length 0.1 m represents a speed of 0.011 m/s. Along either wall the velocity points along the slope.]) <fig-basin_flow>

*Harmonic Trefftz Dirichlet–Neumann solver.* In an indirect Trefftz method, see #cite(<Kita1995>,supplement:[§1, p. 3]), the interior velocity potential $φ(x,z)$ is represented as a finite linear combination of real and imaginary parts of complex powers $((z+d+i x)\/(sqrt(2) d))^n$ for $0 lt.eq.slant n lt.eq.slant M$. Every basis function satisfies Laplace's equation $φ_(x x)+φ_(z z)=0$ identically throughout the fluid, so only boundary residuals on the free surface $z=0$ and on the rigid walls $x=plus.minus(z+d)$ need be solved in the least-squares sense. The wall rows use $d partial_n φ$. The factor of one half comes from the unit normal and the scale of the complex coordinate. Because the rocking mode of @v-rock is a degree-two harmonic polynomial $A x(z+d)$, any expansion with $M gt.eq.slant 2$ reproduces both $ψ(x,t)$ and the vertical surface velocity $w(x,t)=φ_z (x,0,t)$ to machine precision.

#example("tut_basin-2")

#animation("basin_nodes", placement:none, width:98%, caption:[The next test uses the symmetric mode. Two nodes stay fixed as the sides rise and the centre falls. Elevation is measured in centimetres above the resting surface, with position in metres. (Animated on the online tutorial page.)]) <fig-basin_nodes>

*Controlled breakdown.* A tempting shortcut is to fit the free-surface potential $ψ(x,t)$ on $z=0$ alone and omit the rigid-wall impermeability rows from the linear system. On the symmetric two-node mode of @basins, the surface potential $ψ$ is still fitted to better than $10^(-9)$ at $M=12$, yet the vertical velocity $w$ stalls above thirty per cent error because unforced harmonic polynomials leak fluid freely through the submerged walls.

#example("tut_basin-3")

*Principled recovery and work-precision pricing.* Passing both variants to #name("compare_solvers") over $M in {4,6,8,10,12}$ and pricing them with #name("cost_at") at relative Dirichlet–Neumann error $10^(-6)$ using `cost = :cost` (number of rows times the square of the number of columns) separates the two methods cleanly. Enforcing impermeability on both walls restores spectral convergence and first reaches the target of $10^(-6)$ at $M=12$ on this sweep, whereas omitting the wall rows never reaches the target and leaves its price blank. The third column of `vb_prices` estimates the work at the target using @interpolation.

#example("tut_basin-4")

#drawing("basin_walls", placement:none, width:98%, caption:[Without the wall conditions, the potential error drops below the target at degree ten while the velocity error stays large. Enforcing both walls brings the velocity error below the same line at degree twelve.]) <fig-basin_walls>

== Comparing finite-volume schemes on bores and moving shorelines <tut-shallow>

Hyperbolic shallow-water solvers must capture discontinuous bores without oscillations, remain well-balanced over uneven bathymetry and preserve nonnegative water depth at moving wet-dry shorelines. Here the decision is whether upgrading a first-order Rusanov finite-volume solver to a second-order MUSCL–Hancock scheme with hydrostatic reconstruction pays back its extra stencil work across both shock-dominated and moving-shoreline regimes.

*Analytical baseline.* Pair the wet-bed dam-break of #cite(<Stoker1957>,supplement:[§10.8, pp. 334--337]) (`:stoker_dambreak`, $h_L=2$ m, $h_R=0.5$ m) with the one-dimensional parabolic canal of #cite(<Thacker1981>,supplement:[pp. 503--504]) (`:thacker_planar`, $d_0=1$ m, $L=10$ m, $η_0=2$ m), proved in @runup and @shallow-benchmarks. Before writing a single time step, verify the exact Rankine–Hugoniot jump $S(H_m-h_R)=H_m u_m$ and Thacker's conserved area $V=4 d_0 L\/3$, and define the physical flux, the minmod slope limiter and the Rusanov numerical flux.

#example("tut_shallow-1")

#drawing("dam_fronts", placement:none, width:98%, caption:[Read upwards from the dam at time zero. The shaded rarefaction spreads left while the bore moves right. A region of uniform depth separates them.]) <fig-dam_fronts>

*Second-order slope limiting and MUSCL–Hancock predictor.* To reach second-order accuracy without spurious oscillations near bores, apply minmod-limited linear reconstruction to depth $H$, free surface $η$ and velocity $u$ together with the half-step predictor of #cite(<Toro2009>,supplement:[§14.4, pp. 505–508]). Reconstructing the bed from $z_b=η-H$ preserves flat still water on a sloped cell stencil identically.

#example("tut_shallow-2")

*Hydrostatic reconstruction and well-balancing.* To preserve lake-at-rest equilibria ($H+z_b="const"$, $u=0$) and nonnegative depths across dry banks, apply the hydrostatic interface reconstruction of #cite(<Audusse2004>,supplement:[§2, p. 2053, Eqs. (2.9)–(2.14)]): set the upwind interface bed level $z_* = max(z_L, z_R)$ and nonnegative interface depths $h_(L*) = max(0, h_L+z_L-z_*)$ and $h_(R*) = max(0, h_R+z_R-z_*)$, balancing the interface pressure jump $(g\/2)(h^2-h_*^2)$ inside each cell. On Thacker's partly dry parabolic canal, the scheme holds a still lake to machine precision.

#example("tut_shallow-3")

#animation("canal_shores", placement:none, width:98%, caption:[The circles follow both shorelines of the parabolic canal through an oscillation. Their separation stays at 20 m. At half a period the water has moved from the right bank towards the left. (Animated on the online tutorial page.)]) <fig-canal_shores>

*Controlled confrontation on shocks and moving fronts.* Wrapping the solver in a lightweight callable struct and running both schemes on $N=160$ cells exposes the weakness of first-order dissipation: on Stoker's dam-break at $t=1$ s, first-order Rusanov smears both the rarefaction corner and the Rankine–Hugoniot bore (@fig-tut_shallow, left), whereas MUSCL–Hancock sharpens the bore without overshoot and cuts the relative depth error nearly in half. On Thacker's parabolic canal at half a period, MUSCL–Hancock preserves $H gt.eq.slant 0$ everywhere, conserves total water volume to floating-point precision and locates both moving wet-dry shorelines within less than one cell width.

#drawing("tut_shallow",width:95%,placement:none,caption:[Left: Stoker wet-bed dam-break depth profile ($h_L=2$ m, $h_R=0.5$ m, $t=1$ s, $N=160$ cells) comparing exact solution (dotted), first-order Rusanov (dashed) and second-order MUSCL–Hancock with hydrostatic reconstruction (solid). Right: work-precision curves across Stoker (solid navy and dashed wine, filled circle and square at relative depth error $0.02$) and Thacker (dash-dot navy and dotted wine, filled diamonds at $0.02$).]) <fig-tut_shallow>

#example("tut_shallow-4")

*Work at the requested accuracy.* Each sweep updates every cell. The filled markers give the work at the requested error using @interpolation. On the dam break, MUSCL–Hancock brackets the target with errors $0.02587$ and $0.01715$ at $2000$ and $7840$ cell updates. Passing both schemes to #name("compare_solvers") over coarse-to-fine grids on both benchmarks and pricing at relative depth error $0.02$ with #name("cost_at") gives estimated work of #number("tutMusclStoker") cell updates for MUSCL–Hancock on Stoker and #number("tutMusclThacker") on Thacker, compared with #number("tutRusStoker") and #number("tutRusThacker") for first-order Rusanov (more than an order-of-magnitude reduction on both problems). Calling #name("score_methods") and #name("leave_one_out") confirms that MUSCL–Hancock wins on both operation count (`cost = :cost`) and wall-clock time (`cost = :seconds`) in this run. Each work ratio uses the cheaper method on that problem as its denominator. The first name in the last line uses both problems. The other two omit one problem each.

#example("tut_shallow-5")

== Probing multi-precision run-up, dispersive ceilings and steep beds <tut-runup-isgn>

Exact analytical solutions become sharp diagnostic instruments when evaluated in multiple precisions and pushed right up to their mathematical validity boundaries. Three compact exercises demonstrate how `WaterWaveBenchmarks` supports mixed-precision convergence studies, enforces exact regularity bounds and quantifies modelling differences on steep topography.

*Multi-precision Carrier–Greenspan bay inversion.* In an inclined power-law bay of cross-section $S(H)=C H^m$ (`:carrier_greenspan_bay`, default $m=3\/2$), extending the sloping-beach transformation of #cite(<Carrier1958>,supplement:[pp. 98--101]) as in #cite(<Rybkin2014>,supplement:[§2, pp. 419--421, Eqs. (2.15)--(2.28)]), evaluating `chart = :hodograph` maps $(σ,λ) mapsto (x,t,H,u)$ algebraically while `chart = :physical` inverts that map by damped Newton iteration using the Jacobian of @cg-caustic. The block below checks exact dry-bed masking landward of `shoreline(b, λ)` and measures the round-trip inversion accuracy across `Float32`, `Float64` and 256-bit `BigFloat` against the shared rational parameters `A = 1//5`, `k = 1`, `m = 3//2`. The number `delta_break` bounds the shoreline factor $J_c$ from below. The printed $J_c$ is its value at the sampled interior point.

#example("tut_runup_isgn-1")

#drawing("bay_contact", placement:none, width:98%, caption:[The bay shoreline reverses direction at the highest and lowest water levels. Both plots use the same dimensionless physical time. Positive velocity points seaward.]) <fig-bay_contact>

#animation("bay_runup", placement:none, width:98%, caption:[The circle marks the wet edge on the sloping bed. Each snapshot holds physical time fixed across the bay. The axes use dimensionless beach units. (Animated on the online tutorial page.)]) <fig-bay_runup>

*Improved-dispersion solitary wave and smooth-crest ceiling.* For `:isgn_solitary` (#cite(<Clamond2015c>,supplement:[p. 251, Eqs. (47)--(50)])), fourth-order central-difference checks in `Float64` and 256-bit `BigFloat` verify @isgn-ode to $10^(-12)$ and $10^(-60)$ respectively, confirming that optimal dispersion $β=2\/15$ keeps the classical Serre phase speed $c=sqrt(g(d+a))$ while reducing the decay rate in the tails ($κ_"iSGN" < κ_"Serre"$). Pushing the amplitude across the smooth-crest ceiling $a\/d < sqrt(1+2\/(3β))-1 = sqrt(6)-1 approx 1.44949$ of @isgn-ceiling succeeds at $a\/d=1.44$ and raises an explicit `ArgumentError` at $a\/d=1.45$ rather than returning a cusped or singular profile.

#example("tut_runup_isgn-2")

#drawing("solitary_difference", placement:none, width:98%, caption:[Both solitary waves have the same crest height and speed. Subtracting the classical elevation reveals a difference of several millimetres on the flanks, even though the improved wave decays more slowly far away.]) <fig-solitary_difference>

*Steep-bed Bernoulli conservation versus hydrostatic shallow water.* Over the steep bump of `:msv_steady_flow` (#cite(<Dutykh2013>,supplement:[pp. 9770--9772]); #cite(<Clamond2024>,supplement:[§4.7.3])), both supercritical and subcritical smooth branches conserve the discharge $H u$ and the non-hydrostatic Bernoulli head $g η + u^2(1+d_x^2)\/2$ of @msv-bernoulli to $10^(-14)$. Evaluating the classical hydrostatic Bernoulli head $g η + u^2\/2$ on the same exact fields reveals a large physical discrepancy caused by the omitted bottom-slope inertia $d_x^2$, giving a direct quantitative measure of when steep topography breaks the classical shallow-water approximation.

#example("tut_runup_isgn-3")

== Checking time-reversal symmetry and fifty-digit reference atlases <tut-atlas-reversal>

Two practical questions arise whenever a water-wave solver leaves the regime of short-time single-language tests: how to detect subtle numerical dissipation over long runs without an exact nonlinear formula, and how to export verified reference data for codes written in Fortran, C++, Python or Rust.

*Reversible linear gravity-wave testbed.* Start from the periodic linear gravity wave `wave(:linear)` ($ω = sqrt(g k tanh(k d))$, @Craik2004; @Lannes2013) and compare two fixed-step integrators sharing the exact reversal involution $R(η,ψ)=(η,-ψ)$: the symmetric implicit midpoint rule, which is $R$-reversible in the sense of #cite(<Hairer2002>,supplement:[§V.1, pp. 143--144, Eq. (1.2)]), and classical explicit fourth-order Runge–Kutta (`RK4`, #cite(<Hairer1993a>,supplement:[§II.1, pp. 134--136])), whose stability polynomial satisfies $abs(μ(i ω h)) < 1$ at the step and frequency used here.

#example("tut_atlas_reversal-1")

#drawing("reversal_forward", placement:none, width:98%, caption:[The markers show all seventeen grid values after twenty seconds on the outward leg. The midpoint wave retains its amplitude but lags in phase. The fourth-order wave has already lost height.]) <fig-reversal_forward>

*Separating phase error from geometric dissipation.* Running #name("time_reversal_benchmark") up to half-trip duration $T=20$ s at a coarse step $h=0.2$ s ($ω h approx 0.886$) exposes a vital distinction. The midpoint wave lags after twenty seconds. The printed value $1.04$ measures the larger relative error of the two fields. Both the return error and the energy drift remain near roundoff, as expected from @reversal-growth. Classical `RK4`, despite its higher local order, damps the amplitude on both the forward and backward legs, accumulating over forty-five per cent return error and seventy per cent energy loss by $T=20$ s.

#example("tut_atlas_reversal-2")

#animation("reversal_return", placement:none, width:98%, caption:[Each frame shows a completed round trip. Increasing the duration T of each leg leaves the midpoint wave at its starting height while the RK4 wave shrinks. (Animated on the online tutorial page.)]) <fig-reversal_return>

#drawing("reversal_errors", placement:none, width:98%, caption:[The left panel separates forward and return errors on a logarithmic scale. The right panel compares the relative return error with the fraction of energy lost by RK4.]) <fig-reversal_errors>

*Generating fifty-digit reference tables.* Calling #name("reference_atlas") with a benchmark symbol and exact rational coordinates computes every field in extended-precision `BigFloat` and formats fifty significant decimal figures ready for cross-language verification. Passing an already constructed `Float64` benchmark with `digits = 50` is rejected with an `ArgumentError` so that unverified trailing digits can never be printed silently.

#example("tut_atlas_reversal-3")

*Check the exported fields.* Write each fifty-digit #name("Table") as CSV and Markdown. Read the numerical fields from CSV into 256-bit `BigFloat` values and compare them with fresh evaluations to within $5 times 10^(-50)$. Check that each floating-point field appears with the same digits in Markdown.

#example("tut_atlas_reversal-4")

#pagebreak(weak:true)
= Write a first solver <first-solver>

A wrong sign can leave volume and momentum unchanged. Can we detect it by following a single crest? The #link("https://waterwavelab.org/docs/WaterWaveBenchmarks/first-solver.html")[online tutorial] and the six parts below use the same program. Start Julia in the comparisons environment of @repeat and run the parts in order. After the sign test, compare costs and follow the wake of two interacting waves.

*Predict the motion.* Use the regularised long-wave equation of #cite(<Peregrine1966>,supplement:[pp. 322–323]) and #cite(<Benjamin1972a>,supplement:[pp. 48–50]) with the solitary wave of @model-bbm. The water is two metres deep. A crest of height $0.4$ m starts at $x=96$ m on a period of $240$ m. The program removes the upper third of the Fourier modes before and after the product, as described in #cite(<Canuto2006>,supplement:[§3.4.2, pp. 134–135]).

#example("first-1")

#drawing("first_crest", placement:none, width:98%, caption:[The exact crest starts at 96 m. Its height and width stay fixed as it moves to the right. The later profiles give the two positions at which the solver will be tested.]) <fig-first_crest>

*Advance the wave.* The phase ratio below one means that removing the linear rotation slows the variation of the force. The state stores Fourier coefficients. Reflection conjugates them and reverses the direction of travel. The three integrals of #cite(<Cheviakov2023>,supplement:[§2.2, p. 3]) provide independent checks.

#example("first-2")

*Test the result.* Compare the computed elevation with the formula at four and ten seconds. Each integral has its own scale and error allowance.

#example("first-3")

*Reverse one sign.* Change only the sign of the nonlinear force. The volume, momentum and reflection checks still pass. The energy and the comparison with the solitary wave expose the mistake.

#example("first-4")

#animation("first_sign", placement:none, width:98%, caption:[Both waves start from the same profile. With the sign reversed, the numerical crest falls behind the exact one and a trough opens in its wake. The panels show the central part of the 240 m period. (Animated on the online tutorial page.)]) <fig-first_sign>

*Compare the cost.* Restore the sign. Ask how many calls to the nonlinear force each method needs to reach a relative error of one part in a million after ten seconds.

#example("first-5")

*Let a higher wave catch a lower one.* On a longer period the two waves pass through the seam and separate again. The second panel below magnifies the small disturbances left in their wake.

#example("first-6")

#drawing("overtaken", placement:none, width:98%, caption:[Above, the surface at the start (dashed) and after 235 seconds. Below, the same surface on a scale ten thousand times finer, where the two waves leave the frame.]) <fig-overtaken>
