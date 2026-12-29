// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Hands-on tutorials <tutorials>

Each tutorial in this chapter puts a concrete numerical or physical decision in front of the reader and answers it end to end using only `WaterWaveBenchmarks` and standard Julia libraries. Following the same four-stage progression across all four studies, every tutorial starts with an analytical prediction that can be checked by hand, confronts a working numerical solver with the exact field, introduces a controlled breakdown where a plausible shortcut fails visibly, and recovers the expected accuracy with assertions. Every code block inside a tutorial shares one Julia session, so copying the blocks of a section in order reproduces every displayed number verbatim.

== Verifying a closed-basin potential-flow solver <tut-basin>

Closed basins with rigid sloping walls expose boundary-condition errors that periodic Fourier grids cannot detect. Here the decision is whether a boundary-collocation Dirichlet–Neumann solver for linear potential flow genuinely enforces impermeability on the sloping walls of a $45 degree$ V-shaped basin, rather than merely fitting the free-surface potential on $z=0$.

*Analytical baseline.* On the $45 degree$ basin of still depth $d=1$ m (`:v_basin_rocking` and `:v_basin_symmetric` from @basins, following #cite(<Lamb1916>,supplement:[§258, pp. 435--436])), the still depth is $d(x)=d-abs(x)$, the outward unit normal on the right sloping wall $x=z+d$ is $(1\/sqrt(2),-1\/sqrt(2))$, and the impermeability condition $partial_n φ=0$ reduces to $u=w$ along that wall. The first block checks the geometry, both exact angular frequencies ($ω_"rock"=sqrt(g\/d)$ and $ω_"sym"=sqrt(g k tanh s)$), the moving contact line of the rocking mode, and the interior normal-flux residual directly against #name("evaluate").

#example("tut_basin-1")

*Harmonic Trefftz Dirichlet–Neumann solver.* In an indirect Trefftz method, see #cite(<Kita1995>,supplement:[§1, p. 3]), the interior velocity potential $φ(x,z)$ is represented as a finite linear combination of real and imaginary parts of complex powers $((z+d+i x)\/(sqrt(2) d))^n$ for $0 lt.eq.slant n lt.eq.slant M$. Every basis function satisfies Laplace's equation $φ_(x x)+φ_(z z)=0$ identically throughout the fluid, so only boundary residuals on the free surface $z=0$ and on the rigid walls $x=plus.minus(z+d)$ need be solved in the least-squares sense. Because the rocking mode of @v-rock is a degree-two harmonic polynomial $A x(z+d)$, any expansion with $M gt.eq.slant 2$ reproduces both $ψ(x,t)$ and the vertical surface velocity $w(x,t)=φ_z (x,0,t)$ to machine precision.

#example("tut_basin-2")

*Controlled breakdown.* A tempting shortcut is to fit the free-surface potential $ψ(x,t)$ on $z=0$ alone and omit the rigid-wall impermeability rows from the linear system. On the symmetric two-node mode of @basins, the surface potential $ψ$ is still fitted to better than $10^(-9)$ at $M=12$, yet the vertical velocity $w$ stalls above thirty per cent error because unforced harmonic polynomials leak fluid freely through the submerged walls.

#example("tut_basin-3")

*Principled recovery and work-precision pricing.* Passing both variants to #name("compare_solvers") over $M in {4,6,8,10,12}$ and pricing them with #name("cost_at") at relative Dirichlet–Neumann error $10^(-6)$ using `cost = :cost` (dense least-squares operation count) separates the two methods cleanly. Enforcing impermeability on both walls restores spectral convergence and crosses $10^(-6)$ well before $M=12$, whereas omitting the wall rows never reaches the target and leaves its price blank.

#example("tut_basin-4")

== Comparing finite-volume schemes on bores and moving shorelines <tut-shallow>

Hyperbolic shallow-water solvers must capture discontinuous bores without oscillations, remain well-balanced over uneven bathymetry and preserve nonnegative water depth at moving wet-dry shorelines. Here the decision is whether upgrading a first-order Rusanov finite-volume solver to a second-order MUSCL–Hancock scheme with hydrostatic reconstruction pays back its extra stencil work across both shock-dominated and moving-shoreline regimes.

*Analytical baseline.* Pair the wet-bed dam-break of #cite(<Stoker1957>,supplement:[§10.8, pp. 334--337]) (`:stoker_dambreak`, $h_L=2$ m, $h_R=0.5$ m) with the one-dimensional parabolic canal of #cite(<Thacker1981>,supplement:[pp. 503--504]) (`:thacker_planar`, $d_0=1$ m, $L=10$ m, $η_0=2$ m), proved in @runup and @shallow-benchmarks. Before writing a single time step, verify the exact Rankine–Hugoniot jump $S(H_m-h_R)=H_m u_m$ and Thacker's conserved area $V=4 d_0 L\/3$, and define the physical flux, the minmod slope limiter and the Rusanov numerical flux.

#example("tut_shallow-1")

*Second-order slope limiting and MUSCL–Hancock predictor.* To reach second-order accuracy without spurious oscillations near bores, apply minmod-limited linear reconstruction to depth $H$, free surface $η$ and velocity $u$ together with the half-step predictor of #cite(<Toro2009>,supplement:[§14.4, pp. 505–508]). Reconstructing the bed from $z_b=η-H$ preserves flat still water on a sloped cell stencil identically.

#example("tut_shallow-2")

*Hydrostatic reconstruction and well-balancing.* To preserve lake-at-rest equilibria ($H+z_b="const"$, $u=0$) and nonnegative depths across dry banks, apply the hydrostatic interface reconstruction of #cite(<Audusse2004>,supplement:[§2, p. 2053, Eqs. (2.9)–(2.14)]): set the upwind interface bed level $z_* = max(z_L, z_R)$ and nonnegative interface depths $h_(L*) = max(0, h_L+z_L-z_*)$ and $h_(R*) = max(0, h_R+z_R-z_*)$, balancing the interface pressure jump $(g\/2)(h^2-h_*^2)$ inside each cell. On Thacker's partly dry parabolic canal, the scheme holds a still lake to machine precision.

#example("tut_shallow-3")

*Controlled confrontation on shocks and moving fronts.* Wrapping the solver in a lightweight callable struct and running both schemes on $N=160$ cells exposes the weakness of first-order dissipation: on Stoker's dam-break at $t=1$ s, first-order Rusanov smears both the rarefaction corner and the Rankine–Hugoniot bore (@fig-tut-shallow, left), whereas MUSCL–Hancock sharpens the bore without overshoot and cuts the relative depth error nearly in half. On Thacker's parabolic canal at half a period, MUSCL–Hancock preserves $H gt.eq.slant 0$ everywhere, conserves total water volume to floating-point precision and locates both moving wet-dry shorelines within less than one cell width.

#drawing("tut_shallow",width:95%,placement:none,caption:[Left: Stoker wet-bed dam-break depth profile ($h_L=2$ m, $h_R=0.5$ m, $t=1$ s, $N=160$ cells) comparing exact solution (dotted), first-order Rusanov (dashed) and second-order MUSCL–Hancock with hydrostatic reconstruction (solid). Right: work-precision curves across Stoker (solid navy and dashed wine, filled circle and square at relative depth error $0.02$) and Thacker (dash-dot navy and dotted wine, filled diamonds at $0.02$).]) <fig-tut-shallow>

#example("tut_shallow-4")

*Work-precision sweep, minimax ranking and sensitivity.* Passing both schemes to #name("compare_solvers") over coarse-to-fine grids on both benchmarks and pricing at relative depth error $0.02$ with #name("cost_at") shows that MUSCL–Hancock costs #number("tutMusclStoker") flux evaluations on Stoker and #number("tutMusclThacker") on Thacker, compared with #number("tutRusStoker") and #number("tutRusThacker") for first-order Rusanov (more than an order-of-magnitude reduction on both problems). Calling #name("score_methods") and #name("leave_one_out") confirms that MUSCL–Hancock wins on both operation count (`cost = :cost`) and wall-clock time (`cost = :seconds`), and remains the minimax leader whichever benchmark case is omitted.

#example("tut_shallow-5")

== Probing multi-precision run-up, dispersive ceilings and steep beds <tut-runup-isgn>

Exact analytical solutions become sharp diagnostic instruments when evaluated in multiple precisions and pushed right up to their mathematical validity boundaries. Three compact exercises demonstrate how `WaterWaveBenchmarks` supports mixed-precision convergence studies, enforces exact regularity bounds and quantifies modelling differences on steep topography.

*Multi-precision Carrier–Greenspan bay inversion.* In an inclined power-law bay of cross-section $S(H)=C H^m$ (`:carrier_greenspan_bay`, default $m=3\/2$), extending the sloping-beach transformation of #cite(<Carrier1958>,supplement:[pp. 98--101]) as in #cite(<Rybkin2014>,supplement:[§2, pp. 419--421, Eqs. (2.15)--(2.28)]), evaluating `chart = :hodograph` maps $(σ,λ) mapsto (x,t,H,u)$ algebraically while `chart = :physical` inverts that map by damped Newton iteration using the Jacobian of @cg-caustic. The block below checks exact dry-bed masking landward of `shoreline(b, λ)` and measures the round-trip inversion accuracy across `Float32`, `Float64` and 256-bit `BigFloat` against the shared rational parameters `A = 1//5`, `k = 1`, `m = 3//2`.

#example("tut_runup_isgn-1")

*Improved-dispersion solitary wave and smooth-crest ceiling.* For `:isgn_solitary` (#cite(<Clamond2015c>,supplement:[p. 251, Eqs. (47)--(50)])), fourth-order central-difference checks in `Float64` and 256-bit `BigFloat` verify @isgn-ode to $10^(-12)$ and $10^(-60)$ respectively, confirming that optimal dispersion $β=2\/15$ keeps the classical Serre phase speed $c=sqrt(g(d+a))$ while broadening the wave ($κ_"iSGN" < κ_"Serre"$). Pushing the amplitude across the smooth-crest ceiling $a\/d < sqrt(1+2\/(3β))-1 = sqrt(6)-1 approx 1.44949$ of @isgn-ceiling succeeds at $a\/d=1.44$ and raises an explicit `ArgumentError` at $a\/d=1.45$ rather than returning a cusped or singular profile.

#example("tut_runup_isgn-2")

*Steep-bed Bernoulli conservation versus hydrostatic shallow water.* Over the steep bump of `:msv_steady_flow` (#cite(<Dutykh2013>,supplement:[pp. 9770--9772]); #cite(<Clamond2024>,supplement:[§4.7.3])), both supercritical and subcritical smooth branches conserve the discharge $H u$ and the non-hydrostatic Bernoulli head $g η + u^2(1+d_x^2)\/2$ of @msv-bernoulli to $10^(-14)$. Evaluating the classical hydrostatic Bernoulli head $g η + u^2\/2$ on the same exact fields reveals a large physical discrepancy caused by the omitted bottom-slope inertia $d_x^2$, giving a direct quantitative measure of when steep topography breaks the classical shallow-water approximation.

#example("tut_runup_isgn-3")

== Checking time-reversal symmetry and fifty-digit reference atlases <tut-atlas-reversal>

Two practical questions arise whenever a water-wave solver leaves the regime of short-time single-language tests: how to detect subtle numerical dissipation over long runs without an exact nonlinear formula, and how to export verified reference data for codes written in Fortran, C++, Python or Rust.

*Reversible linear gravity-wave testbed.* Start from the periodic linear gravity wave `wave(:linear)` ($ω = sqrt(g k tanh(k d))$, @Craik2004; @Lannes2013) and compare two fixed-step integrators sharing the exact reversal involution $R(η,ψ)=(η,-ψ)$: the symmetric implicit midpoint rule, which is $R$-reversible in the sense of #cite(<Hairer2002>,supplement:[§V.1, pp. 143--144, Eq. (1.2)]), and classical explicit fourth-order Runge–Kutta (`RK4`, #cite(<Hairer1993a>,supplement:[§II.1, pp. 134--136])), whose stability polynomial satisfies $abs(μ(i ω h)) < 1$ on the imaginary axis.

#example("tut_atlas_reversal-1")

*Separating phase error from geometric dissipation.* Running #name("time_reversal_benchmark") up to half-trip duration $T=20$ s at a coarse step $h=0.2$ s ($ω h approx 0.886$) exposes a vital distinction. Although the implicit midpoint rule accumulates a substantial forward phase error over twenty seconds, its round-trip return error and energy drift remain at $10^(-14)$ because its discrete flow satisfies @reversal-growth identically. Classical `RK4`, despite its higher local order, damps the amplitude on both the forward and backward legs, accumulating over forty-five per cent return error and seventy per cent energy loss by $T=20$ s.

#example("tut_atlas_reversal-2")

*Generating fifty-digit reference tables.* Calling #name("reference_atlas") with a benchmark symbol and exact rational coordinates computes every field in extended-precision `BigFloat` and formats fifty significant decimal figures ready for cross-language verification. Passing an already constructed `Float64` benchmark with `digits = 50` is rejected with an `ArgumentError` so that unverified trailing digits can never be printed silently.

#example("tut_atlas_reversal-3")

*CSV and Markdown round-trip verification.* Serialising each fifty-digit #name("Table") to `MIME("text/csv")` and `MIME("text/markdown")`, reparsing every printed string into 256-bit `BigFloat` and checking it against fresh 256-bit evaluations confirms that every exported number matches the exact solution to within $5 times 10^(-50)$ across all three benchmarks.

#example("tut_atlas_reversal-4")
