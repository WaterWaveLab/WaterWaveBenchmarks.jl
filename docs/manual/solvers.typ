// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= How do whole solvers compare? <solvers>

Two numerical solvers for the same physical wave can use different meshes, different time integrators and even different state variables. Holding the spatial equation fixed, as #name("compare") does for time steppers, is then impossible. Following the code-verification discipline of #cite(<Roache1997>,supplement:[p. 123]) and the work-precision framework of #cite(<Hairer1993a>,supplement:[§II.10, pp. 249--253]), what stays fixed is the physical benchmark, the error measured on agreed physical observables, and the work required to deliver that accuracy.

WaterWaveBenchmarks provides four solver-agnostic tools for this wider comparison: #name("compare_solvers") sweeps arbitrary whole solvers over coarse-to-fine settings and times both runtime and memory allocations; #name("time_reversal_benchmark") probes long-horizon geometric integrity without needing an exact formula; #name("score_methods") and #name("leave_one_out") turn multi-case price tables into family-weighted rankings and sensitivity tables; and #name("reference_atlas") exports fifty-digit exact tables in CSV or Markdown for verifying solvers written in any language.

#drawing("solvers",width:95%,placement:none,caption:[Left: work-precision curves from `compare_solvers` on `:bbm_solitary` ($L=50$ m, $T=2$ s) comparing Fourier pseudospectral differentiation against second-order centred finite differences across $N in {32,64,128,256,512,1024}$; filled markers show the interpolated work prices at relative error $10^(-3)$. Right: long-horizon return error from `time_reversal_benchmark` for an implicit midpoint integrator versus explicit Euler over half-trip durations up to $10$ s.]) <fig-solvers>

== Comparing different spatial discretisations <compare-solvers>

Pass any benchmark (`AnalyticalBenchmark`, `BenchmarkWave`, a symbol or a custom object) and one or more `"name" => solver` pairs to #name("compare_solvers"), together with an ordered sequence of `settings` from coarse to fine. Each solver either returns a named tuple carrying `error` (and optionally `linf_error`, `cost`, `invariant_drift` and `points`) or returns its computed state while the optional callbacks `error_of`, `cost_of` and `invariant_drift` evaluate outside the clock.

Like #name("compare"), every setting runs one warm-up trial followed by up to `repeats` timed runs, stops early once a timed run lasts at least half a second, requires exact agreement in error and work across repeats, and isolates exceptions in `failure` so one failing discretisation never aborts the sweep. The resulting #name("Table") carries a `case` column instead of `wave` and feeds directly into #name("cost_at") with `cost = :cost`, `cost = :seconds` or `cost = :bytes`. Because a whole-solver sweep intentionally varies spatial resolution across settings, `cost_at` on a `case` table groups by `(case, method, precision, parameters)` rather than splitting each grid count `points` into a separate curve.

On the dimensional solitary wave of @Peregrine1966, @Benjamin1972a and @Cheviakov2023 in @fig-solvers (posed on the periodic interval $[-L,L]$ of half-length $L=50$ m), Fourier pseudospectral differentiation (@Trefethen2000) reaches relative error $10^(-3)$ at an estimated work price of #number("bbmSpecWork") stage-points, whereas second-order centred finite differences require #number("bbmFdWork") stage-points (nearly two orders of magnitude more work for the same final accuracy). The spectral error levels off near $6 times 10^(-7)$ once spatial truncation drops below the tiny periodic wrap-around tail $sech^2(κ(L - c T))$ of the solitary wave at the boundary $x=plus.minus L$.

#align(center)[#numbers-table("solver_prices",compact:true)]

#example("solvers")

== Measuring long-horizon geometric integrity <reversal>

When a nonlinear wave has no closed-form solution over hundreds of periods, an exact time-reversal test in the sense of #cite(<Hairer2002>,supplement:[§V.1, pp. 143--146]) still gives a sharp, solver-agnostic check. Let $Phi_T$ denote the exact flow map of a conservative water-wave system over duration $T>0$, and let $R$ denote the flow-reversal involution ($R^2 = "id"$): negating velocity or surface potential $(η,ψ) mapsto (η,-ψ)$ for bidirectional systems, conjugating a complex envelope, or mirroring a unidirectional wave across the grid origin.

#proposition[If a conservative continuous flow satisfies $R compose Phi_T compose R = Phi_T^(-1)$, then the round-trip map $Psi_T = R compose Phi_T compose R compose Phi_T$ equals the identity for every $T>0$. For a numerical approximation $tilde(Phi)_T$ that is strictly time-reversible ($R compose tilde(Phi)_T compose R = tilde(Phi)_T^(-1)$), the return error $norm(tilde(Psi)_T (u_0) - u_0)$ vanishes in exact arithmetic for every $T>0$. For any linear single-mode one-step scheme whose complex amplification factor $μ$ satisfies $abs(μ) eq.not 1$ and commutes with the conjugation reversal $R$, the relative return error after $n$ steps per leg is bounded below by $abs(abs(μ)^(2n)-1)$.] <reversal-growth>
#proof[
By definition of reversibility, $R compose Phi_T compose R = Phi_T^(-1)$. Applying this identity to $Psi_T = (R compose Phi_T compose R) compose Phi_T$ gives $Psi_T = Phi_T^(-1) compose Phi_T = "id"$. The exact same algebra applies to any strictly reversible numerical integrator $tilde(Phi)_T$, leaving only floating-point rounding in $norm(tilde(Psi)_T (u_0)-u_0)$.

For a single harmonic mode of angular frequency $ω$ written in complex amplitude $z = q + i p$ with step $h = T\/n$, one forward step multiplies $z$ by $μ$, so after $n$ forward steps $z_1 = μ^n z_0$. Reversing velocity acts as complex conjugation $R(z) = overline(z)$, which preserves the modulus and produces $overline(z_1) = overline(μ)^n overline(z_0)$. Applying $n$ forward steps again gives $z_2 = μ^n overline(μ)^n overline(z_0) = abs(μ)^(2n) overline(z_0)$, and the final reversal yields $z_"end" = R(z_2) = abs(μ)^(2n) z_0$. Therefore the exact relative return error on that mode is
$ abs(z_"end" - z_0) / abs(z_0) = abs(abs(μ)^(2n) - 1), $
whether the scheme amplifies ($abs(μ) > 1$) or damps ($abs(μ) < 1$). In particular, explicit Euler has $μ = 1 - i ω h$ and $abs(μ) = sqrt(1 + ω^2 h^2) > 1$, so by Bernoulli's inequality its return error equals $(1 + ω^2 h^2)^n - 1 > n ω^2 h^2 = ω^2 T h$.
]

The function #name("time_reversal_benchmark") automates this experiment for any `WaterWaveBase` solver implementing `evolve!` and `reverse_flow!` (or custom `advance` and `reverse!` callbacks), checking both the involution error $norm(R(R(u_0))-u_0)$ and the full round-trip return error and energy drift across a sequence of durations.

#example("reversal")

== Scoring methods and checking sensitivity <scoring-api>

The multi-family minimax and equal-family-weight geometric-mean scoring protocol of @scores is available directly as two public functions: #name("score_methods") and #name("leave_one_out"). Both accept any raw comparison table from #name("compare") or #name("compare_solvers"), price each case with #name("cost_at") at the requested `target_error` and `cost` metric, include every method present in the table when computing each case's minimum-cost denominator $min_j C_(j w)$, and rank the chosen `candidates`. Because #name("leave_one_out") prints a baseline row (`omitted = :none`, all cases kept) followed by one row for each omitted case, a two-case table produces three rows.

#proposition[Multiplying all prices on one benchmark case $w$ by any positive constant $λ_w > 0$ leaves every per-case ratio $R_(m w)$, every family geometric mean $G_(m F)$, the overall score $G_m$, the minimax worst ratio $W_m$ and every leave-one-out ordering of #name("leave_one_out") strictly unchanged.] <scoring-invariance>
#proof[
Replacing $C_(m w)$ by $λ_w C_(m w)$ for all $m$ multiplies $min_j C_(j w)$ by $λ_w > 0$, so the ratio $(λ_w C_(m w))\/(λ_w min_j C_(j w)) = C_(m w)\/min_j C_(j w) = R_(m w)$ is invariant. Because $G_(m F)$, $G_m$, $W_m$ and the fixed-denominator leave-one-out scores depend on the prices exclusively through the ratios $R_(m w)$, none of them changes.
]

== Fifty-digit reference atlas <atlas>

Solvers written in Fortran, C++, Python or Rust can verify their exact values against WaterWaveBenchmarks without running Julia in their own test suite. The function #name("reference_atlas") constructs any analytical benchmark in `BigFloat` at working precision $max(256, ceil("digits" dot log_2 10) + 64)$ bits (using the arbitrary-precision special-function and quadrature algorithms of @Press2007) and formats the requested physical fields to `digits` significant figures (fifty by default) inside a #name("Table") ready for CSV or Markdown export. Passing an already constructed `Float64` benchmark with a request exceeding fifteen decimal digits raises an error rather than printing unverified trailing digits. Two-entry coordinates $(x,t)$ for closed-basin modes evaluate the free surface $z=0$ (where $ψ(x,t)=φ(x,0,t)$); passing coordinate tuples `(x, z)` evaluates the fluid interior.

#align(center)[#numbers-table("atlas_sample",compact:true)]

#example("scoring")
