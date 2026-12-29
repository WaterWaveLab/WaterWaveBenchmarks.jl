// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Which exact waves test whole solvers? <analytical>

Comparing time integrators on one periodic Fourier grid answers one question. Comparing whole water-wave solvers that use different meshes, boundary conditions, domains or variables requires exact analytical solutions stated directly in physical space and arbitrary floating-point precision. Every solver then computes the same physical field, tracks the same moving shoreline or measures the same invariant without sharing a single line of discretisation code.

The function #name("benchmark") returns fourteen solver-agnostic problems as #name("AnalyticalBenchmark") values in any precision at least as fine as single precision (`Float32`, `Float64`, `Double64` or `BigFloat`). Use #name("benchmark_names") for the full list, #name("domain") for the underlying geometry (`BoundedBasinDomain`, `CoastalGridDomain` or `PeriodicBoxDomain`), #name("bathymetry") for the still-water depth $d(x)$ or $d(x,y)$, #name("evaluate") for the exact surface or interior fields, #name("shoreline") for moving contact lines, wet-dry fronts or bores, and #name("conserved_quantities") for exact analytical invariants. All fourteen formulas are verified to at least forty to sixty decimal digits by independent arbitrary-precision differentiation and quadrature.

#figure(
  {
    set text(size: 8.5pt)
    set par(justify: false)
    table(
      columns: (auto, auto, auto, 1fr, auto),
      align: (left, center, left, left, left),
      inset: (x: 4pt, y: 3.5pt),
      table.header(strong[Benchmark], strong[Dim], strong[Domain], strong[Default parameters], strong[Evaluated fields]),
      [`rectangular_sloshing`], [1D], [Basin], [$L=2π$, $d=1$, $a=0.01$, $m=1$], [$η,ψ,u,w$ (or $φ$)],
      [`v_basin_rocking`], [1D], [Basin], [$d=1$, $g=9.81$, $a=0.01$], [$η,ψ,u,w$ (or $φ$)],
      [`v_basin_symmetric`], [1D], [Basin], [$d=1$, $g=9.81$, $a=0.01$], [$η,ψ,u,w$ (or $φ$)],
      [`carrier_greenspan_periodic`], [1D], [Coastal], [$A=0.2$, $k=1$, $m=1$], [$H,η,u,φ,J_c,"wet"$],
      [`carrier_greenspan_bay`], [1D], [Coastal], [$A=0.2$, $k=1$, $m=3\/2$], [$H,η,u,φ,J_c,"wet"$],
      [`carrier_greenspan_packet`], [1D], [Coastal], [3 modes, $m=1$], [$H,η,u,φ,J_c,"wet"$],
      [`thacker_planar`], [1D], [Coastal], [$d_0=1$, $L=10$, $η_0=2$, $f=0$], [$H,η,u,v,"wet"$],
      [`thacker_bowl`], [2D], [Coastal], [$d_0=1$, $L=10$, $η_0=0.4$, $f=0$], [$H,η,u,v,"wet"$],
      [`ritter_dambreak`], [1D], [Coastal], [$h_L=2$, $g=9.81$, $x_0=0$], [$H,η,u,"region"$],
      [`stoker_dambreak`], [1D], [Coastal], [$h_L=2$, $h_R=0.5$, $g=9.81$], [$H,η,u,"region"$],
      [`msv_steady_flow`], [1D], [Coastal], [$d_0=1$, $u_0=2$, `supercritical`], [$H,η,u,w_"bed",U,d_x$],
      [`isgn_solitary`], [1D], [Coastal], [$d=1$, $a=0.25$, $β=2\/15$], [$H,η,u$],
      [`bbm_solitary`], [1D], [Periodic], [$d=1$, $a=0.2$, $L=50$], [$η,H,u$],
      [`linear_2d`], [2D], [Periodic], [$L_x=L_y=2π$, $d=1$, $a=0.01$], [$η,ψ,u,v,w$ (or $φ$)],
    )
  },
  kind: table,
  caption: [Summary of all fourteen solver-agnostic analytical benchmarks returned by `benchmark`. Carrier–Greenspan problems use dimensionless beach units ($g=1$); all other problems use SI units ($g=9.81$ m/s² by default, except $g=1$ in `:msv_steady_flow` and `:isgn_solitary`).],
) <tab-analytical>

== Standing gravity modes in closed basins <basins>

Closed tanks with rigid impermeable walls expose boundary-condition errors, corner singularities and contact-line geometry that periodic grids never test. The library supplies three linear potential-flow benchmarks in bounded domains: standing modes of arbitrary mode number in a rectangular tank (#cite(<Dean1991>,supplement:[pp. 62--63]); #cite(<Lamb1916>,supplement:[§257, p. 433, Eqs. (1)--(5)])) and both exact analytical modes of #cite(<Lamb1916>,supplement:[§258, pp. 435--436, Eqs. (2)--(5) and (11)--(13)]) in a $45 degree$ V-shaped basin (@fig-basins).

#drawing("basins",width:95%,placement:none,caption:[Exact standing free-surface elevations (amplified to $a=0.08$ m for visibility and drawn strictly up to their rigid-wall intersections) at peak potential energy $ω t=π\/2$ above the rigid bed shaded in sand. Left: antisymmetric rocking mode (solid) and symmetric two-node mode (dashed) in the $45 degree$ V-shaped basin of still depth $d=1$ m. Right: first and second standing modes in a closed rectangular tank of length $L=2π$ m and depth $d=1$ m.]) <fig-basins>

#model("sloshing")

*Rectangular tank.* For `:rectangular_sloshing` on $(0,L) times (-d,0)$ with mode index $m gt.eq.slant 1$, wavenumber $k=m π\/L$ and angular frequency $ω=sqrt(g k tanh(k d))$, the exact potential and surface elevation are
$ η(x,t) &= a cos(k x) sin(ω t), \
  φ(x,z,t) &= (a g)/ω cos(k x) (cosh(k(z+d)))/(cosh(k d)) cos(ω t). $ <rect-mode>
To prevent overflow in deep water or arbitrary precision, the vertical factors are formed from nonpositive exponentials as $(e^(k z) plus.minus e^(-k(z+2d)))\/(1+e^(-2k d))$. Both side walls satisfy $φ_x=0$ because $sin(0)=sin(m π)=0$, the flat bed satisfies $φ_z=0$ at $z=-d$, and the free-surface conditions $η_t=φ_z$ and $φ_t+g η=0$ hold identically on $z=0$. Integrating $g η(x,π\/(2ω))^2\/2$ from $0$ to $L$ yields the exact linear energy $ℋ=L g a^2\/4$.

*Antisymmetric V-basin rocking mode.* In the $45 degree$ V-shaped basin $abs(x) lt.eq.slant z+d$ ($-d lt.eq.slant z lt.eq.slant 0$), Lamb's antisymmetric mode (`:v_basin_rocking`) has frequency $ω=sqrt(g\/d)$ and bilinear potential
$ φ(x,z,t)=A x(z+d) cos(ω t), quad η(x,t)=(a/d) x sin(ω t), quad A=(a ω)/d. $ <v-rock>
Because $φ_(x x)=φ_(z z)=0$, Laplace's equation holds trivially. On the sloping walls $x=plus.minus(z+d)$, the outward normal is proportional to $(plus.minus 1,-1)$, so $plus.minus φ_x-φ_z=A(plus.minus(z+d)-x)=0$ identically. Note that Eq. (13) on p. 436 of #cite(<Lamb1916>) omits the factor $1\/g$ in the surface elevation; dividing by $g$ yields $η=(a\/d) x sin(ω t)$, consistent with $φ_t+g η=0$. At peak potential energy $ω t=π\/2$, integrating $g η^2\/2$ over $[-d,d]$ gives $ℋ=g a^2 d\/3$.

*Symmetric two-node V-basin mode.* Lamb's even mode (`:v_basin_symmetric`) uses $F(x,z)=cosh(k x) cos(k(z+d))+cos(k x) cosh(k(z+d))$ with $s=k d in (π\/2,π)$ solving $tan s+tanh s=0$, so $s approx 2.3650203724$, and frequency $ω=sqrt(g k tanh s)$. Direct differentiation gives $F_(x x)+F_(z z)=0$, and on $x=plus.minus(z+d)$ the terms $plus.minus F_x$ and $F_z$ cancel pairwise. Scaling $φ(x,z,t)=B F(x,z) cos(ω t)$ with $B=a g\/(ω F(d,0))$ sets the wall amplitude to $a$, where $F(d,0)=2 cos s cosh s$. The surface profile vanishes at two symmetric interior nodes $plus.minus x_"node"$ ($x_"node" approx 0.55168 d$).

#proposition[With $s in (π\/2,π)$ solving $tan s+tanh s=0$, the total linear energy of the symmetric two-node mode of wall amplitude $a$ in the $45 degree$ V-shaped basin is
$ ℋ = (g a^2 d)/8 (sec^2 s + sech^2 s). $] <v-basin-energy>
#proof[
At $ω t=π\/2$ the velocity vanishes and the entire linear energy is gravitational potential energy,
$ ℋ = g/2 integral_(-d)^d η(x,π\/(2ω))^2 dif x = (g a^2)/(2 F(d,0)^2) integral_(-d)^d (cosh(k x) cos s + cos(k x) cosh s)^2 dif x. $
Expand the square and substitute $u=k x$ ($k d=s$). For the pure hyperbolic square,
$ integral_(-s)^s cosh^2 u dif u = s + sinh s cosh s. $
For the pure trigonometric square,
$ integral_(-s)^s cos^2 u dif u = s + sin s cos s. $
For the cross term, integrate twice by parts using $(cosh u sin u+sinh u cos u)'=2 cosh u cos u$:
$ 2 integral_(-s)^s cosh u cos u dif u = 2(cosh s sin s + sinh s cos s) = 0, $
because $tan s+tanh s=0$ is equivalent to $sin s cosh s+cos s sinh s=0$. Substituting the three integrals and factoring $cos s cosh s$ out of the remaining trigonometric and hyperbolic terms gives
$ integral_(-d)^d F(x,0)^2 dif x = d/s (s(cos^2 s + cosh^2 s) + cos s cosh s(sin s cosh s + cos s sinh s)) = d(cos^2 s + cosh^2 s). $
Finally, divide by $2 F(d,0)^2 = 8 cos^2 s cosh^2 s$ and multiply by $g a^2$:
$ ℋ = (g a^2 d)/(8 cos^2 s cosh^2 s) (cos^2 s + cosh^2 s) = (g a^2 d)/8 (sec^2 s + sech^2 s). $
]

#example("basins")

== Nonlinear sloping-beach and parabolic-bowl run-up <runup>

Tracking a moving wet-dry shoreline tests positivity preservation, mass conservation and nonlinear wave steepening without artificial walls. The library provides three hodograph run-up solutions following #cite(<Carrier1958>,supplement:[pp. 98--101, Eqs. (2.1)--(2.16)]), #cite(<Synolakis1987>,supplement:[§2, pp. 524--526]), and #cite(<Rybkin2014>,supplement:[§2, pp. 419--421, Eqs. (2.15)--(2.28)]), together with both parabolic-basin oscillations of #cite(<Thacker1981>,supplement:[pp. 503--505]) (@fig-runup).

#drawing("runup",width:95%,placement:none,caption:[Exact moving-shoreline profiles with dry beds shaded in sand and instantaneous contact points marked by hollow circles. Left: Carrier–Greenspan periodic standing wave ($A=0.6$, $k=1$) on a plane sloping beach at maximum run-up (solid) and maximum run-down (dashed). Right: Thacker planar surface oscillation ($d_0=1$ m, $L=10$ m, horizontal shoreline excursion $η_0=3$ m) in a parabolic canal at $t=0$ (solid) and $t=T\/2$ (dashed).]) <fig-runup>

#model("shallow_1d")

*Power-law bay hodograph transformation.* Consider a sloping beach or power-law bay of cross-sectional area $S(H)=C H^m$ ($m>0$, with $m=1$ a plane beach) in dimensionless variables where $g=1$ and still depth is $d(x)=x$. Introducing the seaward hodograph chart $σ=4 sqrt(m H) gt.eq.slant 0$ and $λ=2(u-t)$ together with the potential $φ(σ,λ)$ satisfying $u=(m\/σ) φ_σ$ transforms the nonlinear shallow-water system into the single linear wave equation
$ φ_(λ λ) = φ_(σ σ) + (2m-1)/σ φ_σ. $ <cg-pde>
Separation of variables produces exact modes in terms of the normalised Bessel eigenfunction
$ cal(J)_ν (z) = ""_0 F_1 (; ν+1; -z^2\/4) = 2^ν Γ(ν+1) z^(-ν) J_ν (z), quad ν=m-1. $
For any finite superposition $φ(σ,λ)=sum_j A_j cal(J)_(m-1) (k_j σ) cos(k_j λ + θ_j)$, differentiation via $cal(J)'_ν (z) = -z cal(J)_(ν+1) (z)\/(2(ν+1))$ gives exact closed expressions for $u$, $u_σ$, $u_λ$, $H=σ^2\/(16m)$, $η=φ_λ\/4-u^2\/2$, $x=H-η$ and $t=u-λ\/2$. To support every floating-point precision without external libraries, the library computes $cal(J)_ν (z)$ by its positive-term power series for $abs(z) lt.eq.slant 2$ and by Miller's stable downward recurrence from order $ν+ceil(z^2\/2)$ for $abs(z)>2$ (#cite(<Press2007>,supplement:[§5.4.1, pp. 220--221])).

#proposition[For any power-law bay exponent $m>0$ and finite harmonic superposition $φ(σ,λ)=sum_j A_j cal(J)_(m-1) (k_j σ) cos(k_j λ+θ_j)$, the hodograph coordinate map $(σ,λ) mapsto (x,t)$ has Jacobian determinant
$ det (partial(x,t))/(partial(σ,λ)) = -σ/(16 m) J_c, quad J_c = (1 - 2 u_λ)^2 - (2 u_σ)^2. $
At the moving shoreline $σ=0$, where $u_σ (0,λ)=0$, the sufficient condition $sum_j abs(A_j) k_j^3 < 1$ guarantees $dif t_s \/ dif λ < 0$ everywhere and prevents wave breaking at the shoreline.] <cg-caustic>
#proof[
From $x=σ^2\/(16 m)-η$, $η=φ_λ\/4-u^2\/2$, $t=u-λ\/2$ and $φ_σ=(σ\/m) u$, differentiate $x$ and $t$ with respect to $σ$ and $λ$:
$ x_σ = σ/(8m) - (σ/(4m)) u_λ + u u_σ, quad x_λ = -φ_(λ λ)/4 + u u_λ, quad t_σ = u_σ, quad t_λ = u_λ - 1/2. $
Form the determinant $x_σ t_λ - x_λ t_σ$: the terms $u u_σ u_λ$ cancel identically. Because $φ_σ = (σ\/m) u$, differentiating gives $φ_(σ σ) = (1\/m) u + (σ\/m) u_σ$, and @cg-pde yields
$ φ_(λ λ) = φ_(σ σ) + (2m-1)/σ φ_σ = 1/m u + σ/m u_σ + (2m-1)/m u = 2 u + σ/m u_σ. $
Substituting $x_λ = -φ_(λ λ)\/4 + u u_λ = -u\/2 - (σ\/(4m)) u_σ + u u_λ$ into $x_σ t_λ - x_λ t_σ$ cancels the term $-u u_σ\/2$ against $+u u_σ (-1\/2)$ and leaves
$ x_σ t_λ - x_λ t_σ = -σ/(16m) (1 - 2 u_λ)^2 + σ/(4m) u_σ^2 = -σ/(16m) ((1 - 2 u_λ)^2 - (2 u_σ)^2). $
At the shoreline $σ=0$, $cal(J)_m (0)=1$ gives $u_σ (0,λ)=0$ and $u_λ (0,λ)=sum_j (A_j k_j^3\/2) sin(k_j λ+θ_j)$, so $abs(u_λ (0,λ)) lt.eq.slant (1\/2) sum_j abs(A_j) k_j^3$. Whenever $sum_j abs(A_j) k_j^3 < 1$, we obtain $t_λ (0,λ) = u_λ (0,λ) - 1\/2 < 0$ strictly for all $λ$, so the shoreline time $t_s (λ)$ is strictly decreasing and globally invertible and $J_c (0,λ) gt.eq.slant (1 - sum_j abs(A_j) k_j^3)^2 > 0$.
]

The library supplies `:carrier_greenspan_periodic` (plane beach, $m=1$), `:carrier_greenspan_bay` (power-law bay, default $m=3\/2$), and `:carrier_greenspan_packet` (three-harmonic plane-beach packet with amplitudes $0.12, 0.03, 0.012$ at wavenumbers $1, 2, 3$). Call #name("evaluate") with `chart = :hodograph` to evaluate directly in $(σ,λ)$ or with the default `chart = :physical` to invert $(x,t) mapsto (σ,λ)$ to machine precision by damped Newton iteration using the exact Jacobian above.

*Thacker's one-dimensional planar canal.* For `:thacker_planar`, water in the parabolic canal $d(x)=d_0 (1-(x\/L)^2)$ oscillates as a tilting flat plane with angular frequency $ω=sqrt(f^2+2 g d_0\/L^2)$, moving shorelines $x_(plus.minus)(t)=η_0 cos(ω t) plus.minus L$ and conserved area $V=4 d_0 L\/3$. Here $η_0 > 0$ denotes the horizontal shoreline excursion in metres (whereas in the two-dimensional bowl below, $η_0$ denotes the central vertical elevation). Inside the wet interval $abs(x - η_0 cos(ω t)) < L$, the exact free surface, total depth and spatially uniform velocities are
$ η(x,t) &= (2 η_0 d_0)/L cos(ω t) (x/L - η_0/(2 L) cos(ω t)), \
  H(x,t) &= d_0 (1 - ((x - η_0 cos(ω t))/L)^2), \
  u(t) &= -η_0 ω sin(ω t), quad v(t) = -η_0 f cos(ω t). $ <thacker-1d>

#model("shallow_2d")

*Thacker's two-dimensional axisymmetric bowl.* For `:thacker_bowl`, a curved paraboloid of revolution oscillates inside $d(x,y)=d_0 (1-(x^2+y^2)\/L^2)$ with angular frequency $ω=sqrt(8 g d_0\/L^2+f^2)$ and dimensionless amplitude parameter $A=((d_0+η_0)^2-d_0^2)\/((d_0+η_0)^2+d_0^2) in (-1,1)$, where $η_0 > -d_0$ is the initial central vertical elevation. Inside the wet circle $r = sqrt(x^2+y^2) < R(t)$, the total depth is $H(r,t)=d_0 q(t)(1-(r^2\/L^2) q(t))$ with $q(t)=sqrt(1-A^2)\/(1-A cos(ω t))$, and the horizontal velocity field varies linearly in $(x,y)$ as
$ u(x,y,t) = (r_a x - r_o y)/(1 - A cos(ω t)), quad v(x,y,t) = (r_o x + r_a y)/(1 - A cos(ω t)), $ <thacker-2d>
where $r_a = (ω A\/2) sin(ω t)$ is the radial breathing rate and $r_o = (f\/2)(sqrt(1-A^2) + A cos(ω t) - 1)$ is the Coriolis swirl rate.

#proposition[In Thacker's axisymmetric rotating parabolic bowl, the wet radius is $R(t)=L (1-A^2)^(-1\/4) sqrt(1-A cos(ω t))$ and the conserved total water volume is $V=π L^2 d_0\/2$, independent of the initial amplitude $η_0$ and time $t$.] <thacker-volume>
#proof[
Write $q(t)=sqrt(1-A^2)\/(1-A cos(ω t))$, so that $R(t)^2 = L^2\/q(t)$ and the total depth inside $r lt.eq.slant R(t)$ is $H(r,t)=d_0 q(t)(1-(r^2\/L^2) q(t))$. Integrating in polar coordinates with $s=q(t) r^2\/L^2 in [0,1]$ ($2 r dif r = (L^2\/q(t)) dif s$) gives
$ V(t) = integral_0^(R(t)) 2 π r H(r,t) dif r = π L^2 d_0 integral_0^1 (1-s) dif s = (π L^2 d_0)/2. $
Because $q(t)$ cancels identically between $H$ and $r dif r$, the volume depends neither on $t$ nor on $η_0$. Equation (47) on p. 505 of #cite(<Thacker1981>) inadvertently prints $η$ in place of $D_0$ ($d_0$ here) in this volume formula, whereas Eqs. (48) and (51) of the same page are exact.
]

#example("runup")

== Dam-breaks, steep-bed flows and dispersive solitary waves <shallow-benchmarks>

Beyond linear basins and smooth run-up, practical water-wave codes must resolve shock-forming bores, steep topography where hydrostatic pressure fails, and high-order dispersion (@fig-shallow).

#drawing("shallow",width:95%,placement:none,caption:[Three shallow-water benchmarks. Top: Ritter dry-bed rarefaction (solid) and Stoker wet-bed rarefaction with Rankine–Hugoniot bore (dashed) at $t=1$ s ($h_L=2$ m, $h_R=0.5$ m). Middle: supercritical (solid) and subcritical (dashed) steady flows of the modified Saint-Venant equations over a steep bump. Bottom: classical Serre ($β=0$, solid) versus improved-dispersion $i"SGN"(2\/15)$ (dashed) solitary waves at $a\/d=0.5$.]) <fig-shallow>

*Ritter and Stoker dam-breaks.* Removing a vertical barrier at $x=x_0$ between still depths $h_L > h_R gt.eq.slant 0$ produces a self-similar solution in $ξ=(x-x_0)\/t$. For a dry downstream bed ($h_R=0$, `:ritter_dambreak`), the rarefaction spans $-c_L < ξ < 2 c_L$ with $c_L=sqrt(g h_L)$, $H=(2c_L-ξ)^2\/(9g)$ and $u=2(c_L+ξ)\/3$, keeping constant depth $4h_L\/9$ and constant speed $2c_L\/3$ at $x=x_0$, see #cite(<Stoker1957>,supplement:[§10.5, pp. 312–313, Eqs. (10.5.7)–(10.5.9)]). For a wet downstream bed ($0 < h_R < h_L$, `:stoker_dambreak`), a constant plateau $(h_m,u_m)$ connects the rarefaction head $ξ=u_m-c_m$ to a hydraulic bore moving at speed $S=q c_R > c_R$ ($c_R=sqrt(g h_R)$). Combining the Rankine–Hugoniot mass and momentum jumps with the rarefaction Riemann invariant $u_m+2c_m=2c_L$ gives Stoker's scalar equation, see #cite(<Stoker1957>,supplement:[§10.8, p. 336, Eq. (10.8.7)]):
$ F(q) = q - (1 + r)/(4 q) + 2 sqrt((r-1)/2) = (2 c_L)/c_R, quad r = sqrt(1 + 8 q^2). $ <stoker-eq>

#proposition[For every $q>1$, the function $F(q)$ in @stoker-eq satisfies $F'(q)>0$, $F(1)=2$ and $lim_(q -> infinity) F(q) = infinity$. Consequently every wet-bed dam-break with $h_L>h_R>0$ admits a unique bore speed $S=q c_R > c_R$.] <stoker-monotone>
#proof[
Write $r=sqrt(1+8q^2)>3$ for $q>1$, so $r'=8q\/r$. Differentiating the first two terms of $F(q)$ gives
$ dif/(dif q) (q - (1+r)/(4q)) = 1 + (1+r)/(4q^2) - 2/r = (r-2)/r + (1+r)/(4q^2) > 0, $
because $r>3>2$. Differentiating the third term gives
$ dif/(dif q) (2 sqrt((r-1)/2)) = (r')/(sqrt(2(r-1))) = (8q)/(r sqrt(2(r-1))) > 0. $
Both pieces are strictly positive for every $q>1$, so $F'(q)>0$. At $q=1$ we have $r=3$, giving $F(1)=1-1+2=2$. Since $h_L>h_R>0$ implies $2c_L\/c_R > 2$, the intermediate value theorem and strict monotonicity yield a unique root $q>1$.
]

#model("msv")

*Steep-bed steady flow of the modified Saint-Venant equations.* Over a smooth bump $d(x)=d_0-a((x\/b)^2-1)^2$ for $abs(x)<b$ and $d(x)=d_0$ outside, with uniform upstream depth $d_0$ and speed $u_0$, the steady MSV equations (`:msv_steady_flow`) integrate to $H u = d_0 u_0$ and
$ g(H - d(x)) + 1/2 u^2 (1 + d_x^2) = 1/2 u_0^2. $ <msv-bernoulli>

#proposition[Setting $Z=H\/d_0$ and $"Fr"=u_0\/sqrt(g d_0)$, @msv-bernoulli is equivalent to the cubic
$ Z^3 - α(x) Z^2 + β(x) = 0, quad α(x) = (d(x))/d_0 + "Fr"^2/2, quad β(x) = "Fr"^2/2 (1 + d_x (x)^2). $ <msv-cubic-eq>
Positive smooth supercritical ($Z^-$) and subcritical ($Z^+$) branches exist everywhere if and only if $4 α(x)^3 > 27 β(x)$ along the bed.] <msv-cubic>
#proof[
Substitute $u = d_0 u_0 \/ H = u_0 \/ Z$ into @msv-bernoulli and divide by $g d_0$:
$ Z - (d(x))/d_0 + "Fr"^2/(2 Z^2) (1 + d_x^2) = "Fr"^2/2. $
Multiplying through by $Z^2 > 0$ gives $Z^3 - (d(x)\/d_0 + "Fr"^2\/2) Z^2 + ("Fr"^2\/2)(1 + d_x^2) = 0$, which is @msv-cubic-eq. Differentiating $P(Z)=Z^3-α Z^2+β$ yields $P'(Z)=Z(3Z-2α)$, with local minimum at $Z_*=2α\/3>0$. Since $P(0)=β>0$ and $lim_(Z -> infinity) P(Z)=infinity$, $P$ has two distinct positive roots $0 < Z^- < 2α\/3 < Z^+$ if and only if $P(2α\/3) = β - 4α^3\/27 < 0$, that is $4α^3 > 27β$.

*Correction to the literature.* Equation (2.24) and Remark 5 on pp. 9771–9772 of #cite(<Dutykh2013>), and Eq. (4.87) and Remark 4.10 on pp. 58–59 of #cite(<Clamond2024>), print $1+"Fr"^2\/2$ in place of $d(x)\/d_0+"Fr"^2\/2$ because $g η = g(H-d(x))$ was inadvertently replaced by $g H$ before dividing by $g d_0$. As a concrete counterexample, take water at rest ($u_0=0$, $"Fr"=0$) over a sill of height $a=d_0\/2$ ($d(0)=d_0\/2$): the printed cubic gives $Z^3-Z^2=0$, yielding $H(0)=d_0$ and an unphysical hump $η(0)=d_0\/2$ in still water, whereas @msv-cubic-eq yields $Z=d(0)\/d_0=1\/2$, so $H(0)=d(0)$ and $η(0)=0$ identically.
]

#model("isgn")

*Improved Serre–Green–Naghdi solitary wave.* For `:isgn_solitary`, let $F=1+a\/d$ and $r=H\/d in [1,F]$. Eliminating $u=c(1-d\/H)$ in the steady variational equations of #cite(<Clamond2015c>,supplement:[p. 251, Eqs. (47)--(50)]) yields the first-order differential equation
$ ((dif r)/(dif x))^2 = (6 (r-1)^2 (F-r))/(d^2 ((2+3β) F - 3β r^3)), $ <isgn-ode>
whose parametric quadrature $x(ξ)$ is evaluated by adaptive Gauss–Legendre panels computed via #cite(<Press2007>,supplement:[§4.6.1, pp. 183--184, Eqs. (4.6.10) and (4.6.16)]).

#proposition[For $β>0$, the solitary wave of @isgn-ode is smooth at its crest $r=F$ if and only if $a\/d < sqrt(1+2\/(3β))-1$. Under this bound, the substitution $r(ξ)=1+(F-1) sech^2(κ ξ\/2)$ with $κ d = sqrt(6(F-1)\/((2+3β)F-3β))$ maps $ξ in RR$ strictly monotonically onto $x in RR$ via
$ (dif x)/(dif ξ) = sqrt(((β + 2/3) F - β r(ξ)^3)/((β + 2/3) F - β)) > 0. $] <isgn-ceiling>
#proof[
The denominator $(2+3β)F - 3β r^3$ decreases with $r$ for $β>0$ and attains its minimum on $[1,F]$ at the crest $r=F$, where it equals $F(2+3β - 3β F^2)$. Positivity holds if and only if $3β F^2 < 2+3β$, that is $F < sqrt(1+2\/(3β))$, or $a\/d < sqrt(1+2\/(3β))-1$ (at the optimal dispersion value $β=2\/15$, this ceiling is $sqrt(6)-1 approx 1.44949$). Whenever this holds, both numerator and denominator inside the square root for $dif x\/dif ξ$ are strictly positive for all $ξ$. Direct differentiation of $r(ξ)$ gives $(dif r\/dif ξ)^2 = κ^2 (r-1)^2 (F-r)\/(F-1) = 6(r-1)^2(F-r)\/(d^2((2+3β)F-3β))$. Dividing by $(dif x\/dif ξ)^2$ cancels $((2+3β)F-3β)$ and recovers @isgn-ode identically. At $β=0$, $dif x\/dif ξ=1$ and the classical Serre solitary wave is recovered.
]

#model("bbm")

*BBM solitary wave and two-dimensional oblique linear wave.* The benchmark `:bbm_solitary` packages the exact dimensional solitary wave $η(x,t)=a sech^2(κ(x-x_0-c t))$ with $c=c_0(1+a\/(2d))$, $κ=sqrt(3a\/(2d^2(2d+a)))$ of #cite(<Peregrine1966>,supplement:[pp. 322--323, Eq. (3)]) and #cite(<Benjamin1972a>,supplement:[pp. 48--50]), together with all three exact invariants (`excess_volume`, `momentum` and `energy`) from #cite(<Cheviakov2023>,supplement:[§2.2, p. 3, Eqs. (2.8)--(2.11)]), ready to test spatial discretisations on a single dimensional benchmark. Finally, `:linear_2d` extends @model-small (#cite(<Craik2004>,supplement:[pp. 5--6]); #cite(<Dean1991>,supplement:[p. 62]); #cite(<Lannes2013>,supplement:[§1.3.2, pp. 14--15])) to two horizontal dimensions $(x,y)$ on a periodic rectangle with oblique wavevector $(k_x,k_y)$, interior velocity potential $φ(x,y,z,t)$ and exact energy $L_x L_y g a^2\/2$.
