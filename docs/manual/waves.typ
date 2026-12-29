// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Which wave can expose the error? <waves>

A wave can travel too far without losing any height. Two colliding waves can emerge with the right shapes at the wrong places. A group can narrow and spread again between two observations. Choose the motion that matters to you, then ask what a solver could get wrong while still passing a test of amplitude.

WaterWaveBenchmarks supplies eighteen experiments. The two single frequencies in @fig-phase are controls. The other sixteen enter five families for the score in @scores. Only `linear` uses metres and seconds. All other cases use scaled variables, marked with the unit 1. A formula on the line gives samples on a finite interval. The periodic grid joins the ends. Even a periodic formula need not solve the grid equations exactly because its higher harmonics can fall outside the retained band.

#drawing("phase",width:95%,placement:none,caption:[Solid lines join initial samples. Dashes show the formula, at $t=0.25$ for the elevation $η$ in `linear` and at $t=0.75$ for the real part of $ψ$ in `plane_wave`. Both waves move to the right.]) <fig-phase>

*Two ways to tell the time.* In the upper panel a crest travels to the right because of the initial velocity of the water. Change the sign of the potential and it travels to the left. In the lower panel the amplitude itself changes the frequency. Compare @model-small and @model-mmt. A solver can absorb a known frequency into a rotation, so neither control has a vote in the ranking.

== What exactly does a solver receive? <grid>

The call #name("wave") returns a #name("BenchmarkWave"). Let $L$ be its period, $n=2K+1$ its point count and $T$ its duration in the equation's units. The vector `w.x` starts at $x_0$ and omits the repeated endpoint. The grid is centred, $x_0=-L\/2+L\/(2n)$, except for the film and the four seas, which start at $x_0=0$. With $x_l=x_0+l L/n$, the stored coefficients and their reconstruction are
$ hat(u)_j = 1/n sum_(l=0)^(n-1) u(x_l) e^(-2π i j l\/n), quad
  u(x_l)=sum_(j=-K)^K hat(u)_j e^(2π i j l\/n). $ <fft>
The entries follow $0,1,…,K,-K,…,-1$ with $k_j=2π j/L$. The origin matters. Sampling the same band-limited wave from $x_0+s$ on multiplies each resolved coefficient by $exp(i k_j s)$. The first coefficient is the mean. Averaging a product of two basis functions, one conjugated, gives zero for distinct indices by the geometric sum. Consequently
$ sum_j abs(hat(u)_j)^2 = 1/n sum_l abs(u(x_l))^2. $
This is why the Fourier norm measures root mean square error without reconstructing the field. The keyword `T` of #name("wave") chooses the number type. FFTW transforms only single and double precision, so load the package `GenericFFT` before you ask for `T=BigFloat`. Use #name("on_grid") for plots. For real fields it takes the real part, so a plot can hide a violation of conjugate symmetry.

== Why does a product need more points? <padding>

A product of $p$ factors supported on modes $-K,…,K$ reaches $p K$ in modulus. On $m$ equally spaced points an unwanted mode $q$ aliases into a retained mode $j$ only if $q-j$ is a nonzero multiple of $m$. Since $abs(q-j) lt.eq.slant (p+1) K$, the strict inequality $m>(p+1)K$ prevents every such collision. At equality, for $K gt.eq.slant 1$, the product of $p$ copies of the last positive harmonic folds into $-K$.

Following the zero-padding dealiasing rule of Orszag (1971) analysed in #cite(<Canuto2006>,supplement:[§3.4.2, pp. 134--135, Eqs. (3.4.9)--(3.4.16)]) and #cite(<Gottlieb1977>,supplement:[§10, pp. 117--118]), the library pads to the smallest power of two satisfying this test, multiplies on the fine grid and retains the original band. A solver using pointwise multiplication on the original grid changes the equation. It can converge in time to a different answer. Note also that the test says nothing about the error from discarding the modes outside the band.

== What can an integral check? <integrals>

Use #name("conserved_quantities") to check scales. For the linear and Serre waves the volume per unit width is $L(d+hat(η)_0)$ and the excess is $L hat(η)_0$. The energy $ℋ$ uses unit density and `mean_energy` is $ℋ/L$. For Serre this is a diagnostic of the continuous equations. The grid can change it even before any error in time.

The remaining measurements are spatial means. For a pulse on the line the means depend on the length of the box. The optional `problem.energy` tests a quadratic invariant, for example the mean square of a train. A damped sea keeps only its mean, and its tuple of measurements is empty. The viscous fronts and the film give their mean as `mass`. In the proofs below take smooth periodic fields, continuous time and exact arithmetic. Write $⟨ f ⟩$ for the mean and $Π$ for orthogonal projection onto the retained Fourier band. Inside an integral against a retained mode, a projection on the other factor changes nothing. The constant mode is retained.

== How many points does a product cost? <fine-grid>

A repeated doubling is enough. Take the smallest power of two $m⩾(p+1)K+1$. The quadratic fluxes of the trains, collision, fronts and film need $p=2$. The cubic envelope equations need three factors. In the Serre flux $H^3 u_x^2$ needs five. The velocity calculation uses the same size even for $H^3 u_x$.

#align(center)[#numbers-table("padding",compact:true)]

*Where does each mode go?* Count slots from one. Copy the first $K+1$ coefficients to the same slots, the remaining ones from slot $j$ to slot $j+m-n$, and fill the gap with zeros. The last slots now have indices $m-K,…,m-1$ when counted from zero, and hence represent $-K,…,-1$ modulo $m$. The unscaled inverse sum in @fft evaluates the interpolant at $x_0+l L/m$. Multiply there and take the forward transform divided by $m$. Read the same slots. The geometric sum selects precisely the frequencies congruent to the requested one, and @padding leaves just that one.

*Which equation changes?* On 63 points take `turbulence` to time one with `LawsonDP54()` at relative tolerance $10^(-10)$. Compare the final coefficients with those obtained by multiplying on the original grid. With the latter as denominator the relative distance is #number("aliasSea"). For `cnoidal` on eleven points at time five with `ETDRK43()` and tolerance $10^(-11)$ it is #number("aliasTrain"). A smaller tolerance alone cannot restore a discarded product.

*Which grids are admitted?* The supplied examples require an odd number of points $n⩾5$ and a number type at least as fine as single precision. An odd mesh gives each nonzero mode a distinct partner. The two controls need the second harmonic. The disturbed train needs at least eleven samples for five pairs. In the two seas with prescribed random phases, `largest` is the first absent positive index. It must be an integer from two to $K+1$. Its default $floor(2K/3)$ needs at least seven points. The developed seas use exactly 511 points to keep both their starting spectrum and the position of the sink. For other grids of your own see @inputs.

#model("small")

*Which way does the crest travel?* The case `linear` uses $(L,n,T)=(2π,17,10)$, $κ=2$, $a=0.1$, $d=2$ and $g=9.81$, instantiating the linearised surface system of #cite(<Craig1993>,supplement:[§2, p. 75, Eqs. (2.7) and (2.10)]) and #cite(<Lannes2013>,supplement:[§1.3.2, pp. 14--15, Eqs. (1.18) and (1.22)]) with the dispersion history of #cite(<Craik2004>,supplement:[pp. 3 and 6]) and the potential sign convention of #cite(<Dean1991>,supplement:[p. 62, Eqs. (3.42)--(3.43)]). At nonzero wavenumber the harmonic potential between bed and surface has vertical factor $cosh(k(z+d))\/cosh(k d)$, with zero derivative at the bed. Its vertical derivative at the still surface $z=0$ supplies the first multiplier. The second equation is the linear pressure condition. Eliminating the potential gives a harmonic oscillator. Taking $ω>0$ sends the crest to the right. Reversing the sign of the initial potential sends it to the left.

*What a sign error can preserve.* The zero mode of $η$ stays fixed since the multiplier vanishes there. With $M_j=k_j tanh(k_j d)$ the energy is
$ ℋ = L/2 sum_j (g abs(hat(η)_j)^2 + M_j abs(hat(ψ)_j)^2). $
For each mode the derivative is proportional to $"Re"(overline(hat(η)_j) hat(ψ)_j-overline(hat(ψ)_j) hat(η)_j)=0$. For the travelling sine, $M_2 g=ω^2$ on this grid, so both terms contribute $g a^2\/4$ to the mean energy.

#model("schrodinger")

*What the envelope measures.* Following the deep-water modulation equation of #cite(<Zakharov1968>,supplement:[pp. 192--193, Eqs. (2.9) and (2.11)]), let a carrier wave have the amplitude $a$, the wavenumber $k$, the steepness $ε=k a$ and the frequency $ω=sqrt(g k)$. Write the leading surface wave as $a "Re"(overline(ψ) exp(i(k X-ω τ)))$, with the position $X$ and the time $τ$ of the laboratory. For waves along the carrier direction the dispersion curvature is $-ω\/(4k^2)$. One scaling for deep water takes $x=sqrt(2) ε k(X-ω τ\/(2k))$ and $t=ω ε^2 τ\/2$. Here the overline denotes complex conjugation. It fixes the sign of the phase. For example, a uniform envelope $ψ=exp(i t)$ raises the carrier frequency by $ω ε^2\/2$. Compare the complex field even when only its modulus is visible.

*Two checks for a packet.* Write $R=abs(ψ)^2$. The library reports action $A$ and momentum $M$,
$ A=⟨ R ⟩=sum_j abs(hat(ψ)_j)^2, quad M=⟨ "Im"(overline(ψ) ψ_x) ⟩=sum_j k_j abs(hat(ψ)_j)^2. $ <packet-laws>
Let $i ψ_t=F$. Differentiate both quantities and integrate by parts in space in the second one to obtain
$ A'=2 "Im" ⟨ overline(ψ) F ⟩, quad M'=2 "Re" ⟨ overline(ψ_x) F ⟩. $
The linear part of $F$ multiplies each mode by a real number, giving zero in both rates. For the cubic term $-Π(R ψ)$ the first average is real. The second has real part $-⟨ (R^2)_x ⟩\/4=0$.

== Can a packet narrow and recover? <packets>

The three packets of @fig-packets have exact solutions. The first travels unchanged, the second narrows and recovers, and the third sinks back into a uniform wave.

#drawing("packets",width:87%,placement:auto,caption:[The solid curves are initial magnitudes. Dashes show the translated pulse at $t=10$, the bound pair at $t=π\/4$ and the breather at $t=5$. The middle panel catches a compression that the final time $π\/2$ misses.]) <fig-packets>

*Translation.* For `soliton` take $(L,n,T)=(24π,511,10)$, $v=1\/2$ and $z=x-v t$ wrapped into the central period. The solution is $ψ=sech(z) exp(i(v z+(1+v^2)t/2))$. The identity $sech''=sech-2 sech^3$ cancels the cubic after the phase cancels the transport. This line solution has small tails at the join.

*Compression.* For `bound_state` take $(64,1023,π\/2)$. The line solution is
$ ψ=4 e^(i t\/2) (cosh(3x)+3 e^(4i t) cosh x)/(cosh(4x)+4 cosh(2x)+3 cos(4t)). $
Its modulus recurs while its phase advances. The inverse-scattering derivation of the bright soliton appears in #cite(<Zakharov1972>,supplement:[pp. 62--63, Eqs. (3) and (6)]), and both line solutions appear with propagation distance $t$ and retarded time $x$ in #cite(<Agrawal2007a>,supplement:[pp. 130, 132, 135, 172]), which credits Satsuma and Yajima (1974) for the bound pair. Use unit amplitude, frequency $-v$ and zero shifts in Eq. (5.2.13) for the pulse and Eq. (5.2.23) for the pair.

*Return to a background.* For `breather` take $(2π/sqrt(2),63,5)$. Put $b=cos(sqrt(2)x)\/(sqrt(2)cosh t)$. Then $ψ=e^(i t)(b+i tanh t)\/(1-b)$. The phase convention above uses zero shift, matching the periodic modulation solution of #cite(<Akhmediev1985>,supplement:[pp. 895--896, Eqs. (9) and (11)]), #cite(<Akhmediev1986>,supplement:[p. 1090, Eq. (11)]), and #cite(<Akhmediev1987>,supplement:[pp. 814 and 818]). Check the background phase as the crest subsides.

== Why do both packet formulas solve the same equation? <packet-proof>

A useful test separates the phase from the compression. Write $ψ=e^(i ω t) P/F$ with $F$ real and positive. Choose a real background intensity $I$. Two identities suffice,
$ F F_(x x) - F_x^2 &= abs(P)^2 - I F^2, \
  i(P_t F-P F_t) + (P_(x x) F-2 P_x F_x+P F_(x x))/2 + (I-ω)P F &= 0. $ <packet-check>
Indeed multiplying the cubic equation by $F^3 e^(-i ω t)$ gives $F$ times the second left side plus $P$ times the first right side minus $P$ times the first left side. This check uses the line solutions before any periodic join.

*Breather.* Put $X=cos(sqrt(2)x)$, $C=sqrt(2) thin cosh t$ and $S=sqrt(2) thin sinh t$. Multiply the quotient in @packets by $C$ above and below. Then $P=X+i S$, $F=C-X$, $ω=I=1$. Use $X_(x x)=-2X$, $X_x^2=2(1-X^2)$ and $C^2-S^2=2$. Both sides of the first identity become $2C X-2$. In the second the time term is $C X-2-i X S$ and the space term is its negative. The denominator stays positive since $C⩾sqrt(2)$.

*Bound pair.* One can check all harmonics without differentiating a quotient. Put $E=e^(4i t)$, $U=4 thin cosh(3x)$, $V=12 thin cosh x$, $D=cosh(4x)+4 thin cosh(2x)$ and $a=3\/2$. Then $P=U+V E$, $F=D+a(E+E^(-1))$, $ω=1\/2$ and $I=0$.


In the first identity the constant and the two other coefficients reduce to
$ D D''-(D')^2=U^2+V^2, quad a D''=U V. $
For the second write $J(R)=R D''/2-R'D'$. Since $U''=9U$ and $V''=V$, the outer powers $E^(-1)$ and $E^2$ cancel. The coefficients of one and $E$ vanish by
$ J(U)+4U D=8a V, quad J(V)-4V D=-8a U. $
Each equality follows by writing $2 thin cosh(j x)=y^j+y^(-j)$ with $y=e^x$ and collecting like powers. For instance the coefficient of $y^(j+l)$ in $D D''-(D')^2$ contributed by a pair of distinct exponents is the product of their coefficients times $(j-l)^2$. This also gives a check at the centre without differentiating $abs(x)$ in the scaled formula of @safe.

#model("kdv")

*What moves with the observer?* In the footnote of #cite(<Boussinesq1877>,supplement:[p. 360, Eq. (283 bis)]), take still water and the positive speed $c_0=sqrt(g d)$. Its $h',H,s$ become elevation $η$, depth $d$ and laboratory position $X$. With the three factors $k,k',k''$ set to one the flux inside the derivative is $η+3η^2\/(4d)+d^2η_(X X)\/6$. For a length scale $ℓ$ and the time $τ$ of the laboratory make the substitution
$ x=(X-c_0 τ)/ℓ, quad t=(c_0 d^2 τ)/(6ℓ^3), quad η=(2d^3)/(3ℓ^2) u. $
The moving frame cancels the linear transport. The remaining terms give the coefficients six and one above. Thus the stationary train travels at $c_0$ in the laboratory.

*Two balances.* Write the rate as $-∂_x Π(3u^2+u_(x x))$. Its mean vanishes. Multiplying by $u$ and integrating by parts gives
$ 1/2 dif/(dif t) ⟨ u^2 ⟩=⟨ u_x (3u^2+u_(x x)) ⟩=⟨ (u^3+u_x^2/2)_x ⟩=0. $
A spurious translation would pass both checks.

== Can two large terms cancel? <trains>

Write $Y(z)="cn"^2(z | 1\/2)$ with elliptic parameter one half, and let $K_0$ be the complete elliptic integral of the first kind at that parameter. Each train of @fig-trains has $(L,n,T)=(2K_0,65,5)$.

#drawing("trains",width:90%,placement:auto,caption:[The first two panels show the initial profile (solid) and the exact one at $t=1$ (dashed) on the same scale. The two lines of `steady_train` coincide. The last panel shows only the initial state of `disturbed_train`.]) <fig-trains>

*Balance and travel.* In `steady_train` set $c=0$, and in `cnoidal` set $c=1$. For both use $Y$ as the varying part of the profile. These periodic trains were named cnoidal waves after the Jacobian elliptic cosine in #cite(<Korteweg1895>,supplement:[pp. 424, 428 and 431--434, Eq. (11) and §III]); see also #cite(<Whitham1974>,supplement:[pp. 469--470, Eqs. (13.108)--(13.116)]) and #cite(<Drazin1989>,supplement:[p. 28, Eq. (2.14)]). In the scaled equation the roots of #cite(<Ablowitz2011>,supplement:[p. 190, Eq. (8.5)]) are $c\/6-1,c\/6,c\/6+1$. Their sum is $c\/2$. The ratio of the upper gap to the full gap gives the parameter $1\/2$, the square of the modulus. The first integral becomes $(Y')^2=2Y(1-Y^2)$. Differentiation and continuity give $Y''=1-3Y^2$ and $Y'''=-6Y Y'$. The speed term cancels the added mean exactly. In the stationary test both parts of the evolution are active although their sum vanishes.

*If you open that book.* The two integration constants printed below Eq. (8.5) of #cite(<Ablowitz2011>,supplement:[p. 190]) are twice too large, and the first $γ$ there stands for the speed $C$. On p. 191 the wavelength lacks a square root. It is $2K\/sqrt((γ-α)\/2)$.

*Release of free modes.* For `disturbed_train` start with the moving train. Add $abs(hat(u)_1) 2^(1-j) exp(i j^2)/10$ to modes $j=1,…,5$ and the conjugate increments to their partners. Use the unperturbed 65-point amplitude throughout. The new state needs the numerical reference in @trust. Its free waves see frequencies proportional to $abs(k)^3$ even though the undisturbed harmonics move together.

*When refining.* These increments refer to the first sample, $x_0=-L/2+L/(2n)$. In the basis $e^(i k_j x)$ each acquires a factor $e^(-i k_j x_0)$ by @fft. Without correction the phase would change by $π j(1/65-1/n)$ from the original grid. The library cancels this change by multiplying the original increments by $exp(i π j(1/n-1/65))$, with conjugate partners. Compare modes after shifting them to a common origin.

== How long is one period? <quarter>

A small error in a period spoils a phase comparison after many turns. The period of $Y$ in @trains is $2K_0$. To find $K_0$, apply Gauss's arithmetic–geometric mean iteration as analysed in #cite(<Borwein1984>,supplement:[§3, pp. 354--355, Eqs. (3.6)--(3.9)]): start with $a=1$, $b=1/sqrt(2)$ and replace both at once by
$ a_1=(a+b)/2, quad b_1=sqrt(a b). $
Stop before the next update when $a-b lt.eq.slant 2 ε_"mach"$ and take $π/(a+b)$. Here $ε_"mach"$ is the distance from one to the next larger number of the machine.

#proposition[In exact arithmetic the two values bracket a common limit $M$. With $b_0=1/sqrt(2)$ every pair $a⩾b$ of the iteration satisfies
$ 0⩽a_1-b_1⩽(a-b)^2/(8 b_0), quad 0⩽ K_0-π/(a+b) ⩽ (π(a-b)^2)/(16 b_0^3). $]
#proof[
The arithmetic and geometric means lie between $b$ and $a$, in increasing order from the geometric to the arithmetic. Their difference is $(a-b)^2/(2(sqrt(a)+sqrt(b))^2)$. This proves the first bound and convergence. To identify the limit put
$ I(a,b)=integral_0^(π/2) (dif θ)/sqrt(a^2 thin cos^2 θ + b^2 thin sin^2 θ)
=integral_0^∞ (dif t)/sqrt((a^2+t^2)(b^2+t^2)) , $
where $t=b thin tan θ$. Now $s=(t-a b/t)/2$ runs through the real line. Since $sqrt(s^2+b_1^2)=(t+a b/t)/2$ and $s^2+a_1^2=(a^2+t^2)(b^2+t^2)/(4t^2)$, the transformed integral is half the integral for $a_1,b_1$ over the whole line. Evenness gives $I(a,b)=I(a_1,b_1)$. The root in the angular integrand lies between $b$ and $a$, so the integrand tends uniformly to $1/M$ and $K_0=I(1,b_0)=π/(2M)$. Subtract $π/(2a_1)$ and use $0⩽a_1-M⩽a_1-b_1$.
]

At the stop the last bound is at most $(π\/sqrt(2)) ε_"mach"^2$, so the rule loses nothing to rounding.

*How many harmonics?* Put $q=e^(-π)$ and $p=π/K_0$. Following the classical Jacobi nome expansions of #cite(<Whittaker1996>,supplement:[§22.6, pp. 510--511, and §22.735, p. 520]), the formula proved in @nome is
$ Y(z)=π/(2 K_0^2)+4p^2 sum_(j⩾1) (j q^j thin cos(j p z))/(1-q^(2j)). $ <cn-series>
Sum while $j^2 q^j>ε_"mach"/100$, replacing the cosine by $-j p thin sin(j p z)$ for the first derivative. For the second use $1-3Y^2$. The next table counts mean updates and terms. The last column gives the largest defect in $(Y')^2=2Y(1-Y^2)$ at 65 equally spaced points starting at zero in one period.

#align(center)[#numbers-table("elliptic",compact:true)]

The bounds on truncation exclude rounding. In particular, forming $j p z$ can lose the phase for large $abs(z)$ before the trigonometric functions see it.

== Why does the series give the right crest and mean? <nome>

The mean fixes the depth of the periodic Serre wave. An error in it changes the speed. We derive both parts of @cn-series by integrating around the rectangle with the corners $±K_0$ and $±K_0+2i K_0$.

*Where is the pole?* Define $s(x)=sin θ$, $c(x)=cos θ$ and $d(x)=sqrt(1-s(x)^2/2)$, where $θ'=d(x)$ and $θ(0)=0$. The angle reaches $π/2$ at $K_0$ and increases by $π$ every $2K_0$. The square $c^2$ has the initial data and equation of $Y$ in @trains. For $w=x+i y$ put
$ C(w)=(c(x)c(y)-i s(x)d(x)s(y)d(y))/(1-d(x)^2 s(y)^2). $
This formula supplies the continuation directly. Indeed $s'=c d$, $c'=-s d$ and $(s d)'=c^3$. Writing $C=U+i V$ and $D$ for its denominator gives
$ U_x= -s(x)d(x)c(y)(1-s(x)^2 s(y)^2/2)/D^2=V_y $
by the quotient rule. Likewise $U_y=-V_x=c(x)s(y)d(y)(c(x)^2-d(x)^2 s(y)^2)/D^2$.
Thus $Y=C^2$ is analytic wherever $D≠0$ and has periods $2K_0$ and $2i K_0$. In $abs(x)⩽K_0$, $0⩽y⩽2K_0$ the denominator $c(y)^2+s(x)^2 s(y)^2/2$ vanishes only at $i K_0$. Near it $D$ is comparable to $abs(w-i K_0)^2$ and the numerator vanishes to first order. On the imaginary axis $Y(i y)=1/Y(y)$ and $Y(K_0+t)=t^2/2+O(t^4)$ by the differential equation. Hence the principal part is $-2/(w-i K_0)^2$ with no simple term.

*Harmonics.* Integrate $Y(w)e^(i j p w)$ anticlockwise for $j⩾1$. The sides cancel and the top is $-q^(2j)$ times the bottom. The residue is $-2i j p q^j$. Thus
$ (1-q^(2j)) integral_(-K_0)^(K_0) Y(x) e^(i j p x) dif x=4π j p q^j . $
Divide the integral by $K_0$ for the cosine coefficient. Evenness excludes sines.

*Mean.* The functions $-Y(K_0+i y)$ and $Y(K_0+y)$ solve the same second order equation with zero value and slope at zero. Thus they agree. For $w Y(w)$ the bottom and top together contribute $-2i K_0$ times the integral of $Y$ over a period. The two sides contribute the same by this identity. The residue is $-2$, so the period integral is $π/K_0$. This proves the mean in @cn-series. Exponential decay gives absolute convergence even after differentiation.

*Remainders.* Let $J$ be the first omitted index. Successive majorants $j q^j$ and $j^2 q^j$ have ratios at most $2q$ and $4q$. Using $K_0>1.85$ from the second arithmetic mean and $q<0.044$, the errors in value and slope are bounded by
$ (4p^2 J q^J)/((1-q^2)(1-2q)) < 13 J q^J < ε_"mach"/7, quad
 (4p^3 J^2 q^J)/((1-q^2)(1-4q)) < 24 J^2 q^J < ε_"mach"/4 . $

== Does the collision leave the right phase? <collision>

The case `overtaking` solves the same Korteweg–de Vries equation on a box of length 80 with 513 points until $T=4$. A narrow, tall crest catches a wider one (@fig-collision). A solver can recover the right heights and still misplace both crests.

#drawing("collision",width:98%,placement:auto,caption:[Central part of the box. The two incoming waves at time zero are solid. Dashes show the interaction at time two. The outgoing profile at time four is the mirror image of the incoming one in the line $x=0$.]) <fig-collision>

Take $κ_1=1$, $κ_2=1\/2$, $P_j=2κ_j$ and $s=t-2$. Define
$ θ_j=P_j x-P_j^3 s+ln 3, quad b=((P_1-P_2)/(P_1+P_2))^2=1/9, \
  F=1+e^(θ_1)+e^(θ_2)+b e^(θ_1+θ_2), quad u=2 ∂_(x x) ln F. $ <tau>
The formula follows #cite(<Hirota2004>,supplement:[pp. 43, 49, 195, Eqs. (1.222)–(1.225)]), which cites the paper of 1971 for the bilinear form. For the spectral approach #cite(<Ablowitz2011>,supplement:[pp. 194, 198]) credits Gardner, Greene, Kruskal and Miura (1967) for inverse scattering and Lax (1968) for the operator formulation. With $1+e^(θ_j)$ alone in place of $F$ the formula gives a solitary wave $2κ_j^2 sech^2(θ_j/2)$ of speed $4κ_j^2$, so the two speeds are four and one.

#proposition[The expression in @tau solves the equation on the line and gives #box[$u(-x,4-t)=u(x,t)$].]
#proof[
Set $f=ln F$. Dividing
$ F F_(x t)-F_x F_t+F F_(x x x x)-4 F_x F_(x x x)+3F_(x x)^2 $
by $F^2$ gives $f_(x t)+f_(x x x x)+6 f_(x x)^2$. To see that it vanishes, pair the exponentials in $F$. A pair with differences $p,q$ of the coefficients of $x,t$ contributes its product times $p q+p^4$. This vanishes for a difference of one phase. The two remaining products have the same exponential with total coefficient
$ 3 P_1 P_2 (b(P_1+P_2)^2-(P_1-P_2)^2)=0. $
Differentiate the divided expression in $x$ and multiply by two to obtain the equation. Reflection replaces each $e^(θ_j)$ by $9 e^(-θ_j)$, so $F$ is multiplied by $9 e^(-θ_1-θ_2)$. Its logarithm changes by an affine function.
]

Only a finite window of the line solution is sampled. Before extending the run check the distance to the boundary. The formula in the library is restricted to $-3 ⩽ t ⩽ 7$.

== How can an exact wave overflow? <safe>

A small answer can be a quotient of two very large numbers. Even a zero returned without warning can be wrong. In the bound pair $cosh(4x)$ can already exceed the range of single precision when the numerator is still finite.

*Bound pair.* Put $r=exp(-abs(x))$. Multiply above and below by $2r^4$, so that each $cosh(j x)$ becomes $r^(4-j)+r^(4+j)$. The result is
$ ψ=4 e^(i t\/2) (r+r^7+3 e^(4i t)(r^3+r^5))/(1+r^8+4(r^2+r^6)+6r^4 thin cos(4t)). $
The denominator is at least $1+r^8+4r^2(1-r^2)^2+2r^4$. Underflow far out in a tail can still remove a small value.

*Collision.* For @tau take the terms $V=(1,e^(θ_1),e^(θ_2),b e^(θ_1+θ_2))$ and their logarithmic slopes $p=(0,P_1,P_2,P_1+P_2)$. Since $V'_j=p_j V_j$, differentiation gives twice the variance of these slopes,
$ u=2(F F''-(F')^2)/F^2
   = (2 sum_(j<l) (p_j-p_l)^2 W_j W_l)/(sum_j W_j)^2 . $
Indeed pairing the two cross terms gives the squared difference. Only now replace $V$ by $W=e^(-m) V$, where $m=max(0,θ_1)+max(0,θ_2)$. Subtract $m$ inside each exponential. The common scale cancels. All exponents are nonpositive and at least one is zero. Thus $b⩽sum_j W_j⩽3+b$, even when the largest exponential carries the factor $b=1\/9$. No subtraction of nearly equal moments is needed.

#align(center)[#numbers-table("scaling",compact:true)]

At time zero the third column counts nonfinite values of the direct complex quotient and of the unscaled $F$, respectively, in single precision. Both scaled waves stay finite. The distance compares their initial Fourier coefficients with double precision, including the rounding of the grid and transforms.

*Where do the ends meet?* Centre a moving coordinate by subtracting $L$ times the nearest integer to $z/L$, breaking ties towards the even integer. For the packet $v L=12π$, so the carrier matches as well as the even amplitude. The slopes of the tails need not match. The same centring is used for the isolated Serre crest. The collision instead has a fixed window in space and a limited interval of time.

#align(center)[#numbers-table("ends",compact:true)]

At time zero divide the larger modulus at the two ends by the largest sampled modulus on the original grid. Use elevation for the Serre wave. This measures a tail. Equal values at the ends give zero jump however large the tail.

#model("burgers")

*What does a current change?* Both fronts use $(L,n,T)=(2π,577,5)$. Set $U=0$ for `viscous_bore` and $U=1$ for `carried_bore`. With $z=x-U t$ and $b$ as above, put $φ=1+b cos z$. At fixed $z$, $φ_t=ν φ_(z z)$ and $φ>0$ for $t gt.eq.slant 0$. More generally require $b<1$, or $t>ln(0.99)\/ν$ here. At equality the heat solution touches zero. The test uses the rounded $b$. Thus $f=ln φ$ satisfies $f_t=ν(f_(z z)+f_z^2)$. Differentiate and multiply by $-2ν$ to obtain the velocity equation for $-2ν f_z$. The added current cancels the translation term but remains in the computed flux. See #cite(<Hopf1950>,supplement:[pp. 203--204, Eqs. (4)--(5)]), #cite(<Cole1951>,supplement:[p. 230, Eqs. (20)--(21)]), and #cite(<Whitham1974>,supplement:[pp. 97--98, Eqs. (4.6)--(4.7)]).

*Where the loss comes from.* The flux $u^2\/2-ν u_x$ gives a constant mean, initially $U$ since $f_z$ integrates to zero. Multiply by $u$ and integrate. Advection contributes the derivative of $u^3\/3$ and integration by parts leaves
$ 1/2 dif/(dif t) ⟨ u^2 ⟩=-ν ⟨ u_x^2 ⟩. $
The same absolute error gives a smaller relative error in a unit current since the mean square increases by one.

== Is the front sharp enough to trouble the grid? <bore>

#drawing("viscous",width:91%,placement:auto,caption:[Initial velocities (solid) and their exact profiles after five time units (dashed), then the initial disturbance of the film. In the first two panels the front at the two ends is one continuous front across a periodic seam.]) <fig-viscous>

*One front at two ends.* The point $z=π$ is also $z=-π$ on the periodic interval. The initial slope there is $-2ν b\/(1-b)=-9.9$. To see what the grid misses, set $q=b\/(1+sqrt(1-b^2))$. Then
$ 1+b cos z=((1+q e^(i z))(1+q e^(-i z)))/(1+q^2). $
Expand both logarithms in powers of $q$ and differentiate. The velocity relative to the current is
$ u-U=-4ν sum_(j=1)^∞ (-q)^j sin(j z). $
The squared coefficients form a geometric sequence. Beyond the last mode $K$ the relative norm of the omitted tail of $u-U$ is $q^K$. At the start $K=288$ gives less than $2 times 10^(-18)$, and the fraction falls as the front smooths. Yet the last mode has decay time $1\/(ν K^2)$, about $0.00024$. The test separates a very small tail from a very short time scale.

#model("film")

*Which modes grow?* For `falling_film` take $(L,n,T)=(32π,193,30)$ and the initial condition of #cite(<Kassam2005>,supplement:[p. 1222, Eq. (3.3)]),
$ u(x,0)=cos(x/16)(1+sin(x/16)). $
In the streamwise equation without dispersion of #cite(<Saprykin2005>,supplement:[§I, p. 117105-1]), set $u=4H$. This absorbs the factor four in front of the quadratic term. The survey in #cite(<Oron1997>,supplement:[pp. 970--971, Eqs. (6.2) and (6.7)]) also cites Nepomnyashchy (1974), Kuramoto and Tsuzuki (1975, 1976) and Sivashinsky (1977). The last field in @fig-viscous is a perturbation of thickness, unlike the two velocities above it.

*What feeds the short waves?* The flux $u^2\/2+u_x+u_(x x x)$ gives a constant mean. As for Burgers the nonlinear term drops out of the mean square. Integrate by parts once for the second derivative and twice for the fourth,
$ 1/2 dif/(dif t) ⟨ u^2 ⟩=⟨ u_x^2-u_(x x)^2 ⟩=sum_j (k_j^2-k_j^4) abs(hat(u)_j)^2. $
The linear part amplifies modes with $0<abs(k)<1$ and damps those with $abs(k)>1$. The nonlinearity transfers the disturbance to other modes. The last positive mode has $k=6$ and rate $-1260$. A time step chosen from the initial shape alone can miss this transfer to fast scales. Use the two fixed-step integrations in @trust.

#model("mmt")

*One nonlinear frequency.* The second wave in @fig-phase is `plane_wave` with $(L,n,T)=(2π,15,10)$, amplitude $3\/4$ and $κ=2$, following the model of #cite(<Majda1997>,supplement:[p. 11, Eq. (2.1)]), the sign convention of #cite(<Cousins2014>,supplement:[p. 49, Eq. (1)]), and the exact nonlinear plane-wave dispersion of #cite(<Du2023>,supplement:[§2, p. 5, after Eq. (4)]). The modulus is constant. Three factors of $κ^(-1/4)$ in the cubic and a fourth outside it give $1\/κ$, so the frequency rises by $9\/32$. A test of amplitude alone misses that shift.

*Two balances with drag.* Now let $A$ denote action as in @packet-laws and $M$ momentum. The operator $W$ has a real symbol and commutes with differentiation. In the first average for the rates the cubic term therefore gives $⟨ abs(φ)^4 ⟩$. In the second its real part gives $⟨ (abs(φ)^4)_x ⟩\/4$. As for a packet, neither changes the two totals. Each linear decay rate $γ$ contributes $-2γ$ times the squared modulus of that mode. Thus
$ A'=-2 sum_j γ(abs(k_j)) abs(hat(ψ)_j)^2, quad M'=-2 sum_j k_j γ(abs(k_j)) abs(hat(ψ)_j)^2. $ <action>
The mean of $ψ$ stays fixed because all the multipliers vanish at zero. The signed momentum can increase or decrease.

== Can a mode lose action? <random>

The cases `turbulence` and `damped_turbulence` both use $(L,n,T)=(2π,1023,5)$. For `plane_wave` and `turbulence` set $γ=0$. For `damped_turbulence` set $γ(0)=0$. The damping law uses $J=floor(2K\/3)=340$ by default on this grid. The eighth power makes the damping sensitive to the cutoff. These two seas begin with exactly the same field (@fig-seas).

#drawing("seas",width:92%,placement:auto,caption:[The repeated initial modulus checks the control experiment. The distribution of phases and amplitudes is held fixed as damping is switched on. Both references use a second integration.]) <fig-seas>

For $0<abs(j)<J$ take $hat(ψ)_j=0.35 abs(j)^(-4/5) e^(i θ_j)$ and zero elsewhere. The grid begins at zero. Visit $1,-1,2,-2,…$ starting with integer $s=1$. Update $s$ before each mode using row C1 of #cite(<Press2007>,supplement:[p. 348]). In the library this reads
$ s &← (3935559000370003845 s + 2691343689449507681) mod 2^64, \
  θ_j &= (2π)/2^32 floor(s/2^32). $
Set `largest` to the same $J$ on both grids in a refinement test. Otherwise the initial band and the high-frequency loss both change.

In the undamped case compare action drift with the error of the full field. With drag use the time integral of @action to check the loss. Neither test detects an erroneous phase rotation.

#model("forced")

*How much action enters?* Both stored seas have zero mean. The projection removes the mean from the cubic as well, so this mode stays zero. On the other modes the proof of @action applies with $W=P$ and either real sign $λ$. A forced mode contributes $2 F(k_j) abs(hat(ψ)_j)^2$ to the input of action before the losses. For a single mode the projected cubic multiplies its coefficient by a real number, so only $γ$ changes its modulus.

*Where is the fastest decay?* The negative sign applies to `focusing_sea` and the positive sign to `defocusing_sea`. The forced and damped formulation in #cite(<Zakharov2001>,supplement:[pp. 575 and 591--592, Eqs. (2.1) and (12.1) and Section 13]) prints $k_j in [6,9]$. The loss from the sixteenth power at the cutoff is $ν 1024^16$. Omitting the rescaling changes that loss by a factor $(1024/255)^16$. Even in the focusing case this term is less than 31 throughout the band. From $abs(k)=2$ onwards drag contributes less than one. The strongest damping is therefore at $abs(k)=1$.

== What if the sea has already developed? <developed>

The two preceding seas begin with prescribed magnitudes. The next two begin after many interactions have redistributed the action. Both use $(L,n,T)=(2π,511,2)$. The stored starting fields (@fig-developed) fix a realisation, so comparing the solvers requires no statistical averaging.

#drawing("developed",width:94%,placement:auto,caption:[Magnitudes $abs(ψ)$ at the beginning of the timed interval, on a common scale. The two fields belong to different seas. The sign of the interaction and the small-scale loss both change.]) <fig-developed>

The two starting states follow preparation to time 1000. Their complex coefficients are in Fourier order from origin zero. The benchmark resets the clock at the stored state and uses a numerical reference during the next two units. All precisions start from the same double precision data. The focusing case tests how a solver follows isolated high crests. The defocusing case has a smaller loss at the last mode. Check both ends of the spectrum when choosing the time step.

*Why scale the sink first?* In single precision the coefficient $ν$ of the sixteenth power rounds to zero and $1024^16$ overflows. Form the product $ν thin 1024^16$ first in double precision. Convert once and multiply by $(abs(k)/255)^16$ in the working precision. The gain belongs to the linear rate. Leave the zero mode unchanged and remove the mean both before and after the cubic product.

#model("serre")

*How expensive is one call?* Measure length in still water depths and velocity in units of the long wave speed. The duration is $T=10$. In the conservation-law variables $(H,G)$ of #cite(<LeMetayer2010>,supplement:[p. 2038, Eqs. (10)--(12)]), #cite(<Dutykh2011a>,supplement:[p. 766, Eqs. (2.13)--(2.15) at $β=1\/3$]), and #cite(<Zoppou2017>,supplement:[p. 74, Eqs. (12)--(13)]), evaluating the flux first requires recovering $u$. Multiplication by $u$ and periodic integration give
$ integral u G dif x = integral (H u^2 + 1/3 H^3 u_x^2) dif x. $
For positive depth the operator is positive and, by integration against a second velocity, symmetric. The solver iterates with the constant-depth inverse as preconditioner. A call includes all these iterations. A count alone cannot compare their cost on two different grids.

*Which momenta agree?* Both rates are spatial derivatives, even after projection. Volume and the integral of $G$ therefore stay fixed. The mean of $G$ equals the mean of $H u$ since the derivative in its definition integrates to zero. This is the `momentum` of the library.

== How closely should the energy agree? <water>

*Continuous equations.* Write $G_∗=H u-(H^3 u_x)_x\/3$ and $B=g η-u^2\/2-H^2 u_x^2\/2$. Before projection $G=G_∗$. At fixed depth the map from $u$ to $G$ is symmetric. Differentiating its quadratic form therefore gives
$ ℋ=1/2 integral (g η^2+u G) dif x, quad ℋ'=integral (B H_t + u G_t) dif x. $
Indeed $integral (u G_t-G u_t) dif x=integral (u^2+H^2 u_x^2)H_t dif x$ by parts. Write $S=g H^2\/2-2H^3 u_x^2\/3$. Direct differentiation gives $S_x=H B_x+G_∗ u_x$. Substitution of the two rates and one integration by parts now give
$ ℋ'=integral (H u B_x+u u_x G_∗-u S_x) dif x=0. $

*Finite band.* Let $Q=1-Π$. The grid solves $G=Π G_∗$ with $u$ in the band. The derivative of the quadratic form is unchanged since both $u$ and $u_t$ are retained. In the integral against $u_x$ one can drop the projection of the second flux. The first rate omits $-∂_x Q(H u)$. In the second flux $u G$ replaces $u G_∗$. Subtracting the preceding zero and using orthogonality gives
$ ℋ'\/L=⟨ (Q B) ∂_x Q(H u)-Q(u u_x) Q G_∗ ⟩. $
Small tails in these four factors give small drift by the Cauchy–Schwarz inequality. There is no preferred sign. On the period $2π$ keep modes $abs(j) ⩽ 1$ and take $H=1+cos(x)\/2$, $u=cos x+sin(x)\/3$. Substitution gives $-49\/648$. Reversing the velocity gives $+49\/648$. The velocity solve and the time steps can add errors of their own.

#drawing("depth",width:83%,placement:auto,caption:[Exact surface elevations at the start (solid) and after ten time units (dashed). The long box contains one isolated crest. The short box contains one period.]) <fig-depth>

For both waves of @fig-depth set $z=x-c t$. Substituting $u=c η\/H$ gives $G=c η-c d (η_x^2+H η_(x x))\/3$. The first integral and solitary limit appear in #cite(<Serre1953a>,supplement:[pp. 862–864]).

*Isolated crest.* For `serre_solitary` take $(L,n)=(96,341)$, $a=1\/4$, $c=sqrt(1+a)$ and $η=a sech^2(z sqrt(3a/(1+a))/2)$, wrapping $z$ into the box. Check for interaction with the next copy.

*Train.* For `serre_cnoidal` take $b=1\/8$, $h_1=1-b(1+π/(2K_0^2))$, $P=h_1(h_1+b)(h_1+2b)$, $c=sqrt(P)$ and $κ=sqrt(3b/(2P))$. With $Y$ from @trains, $H=h_1+b(1+Y(κ z))$ and $(L,n)=(2K_0/κ,65)$. The three depths in #cite(<El2006>,supplement:[p. 027104-4, Eqs. (8)--(10)]) and #cite(<Carter2011>,supplement:[pp. 260--261, Eqs. (6)--(9)]) are $h_1$, $h_1+b$ and $h_1+2b$, for the fully nonlinear system of @Serre1953a, @Su1969 and @Green1976. Here one can test the velocity solve without a seam error.

== Which depths give the two travelling waves? <roots>

A check on $η$ alone can miss a sign in the second field. Let $H>0$ travel at speed $c$ with zero flux in the laboratory on average for a train, or water at rest at infinity for a solitary wave. The first equation gives $H(u-c)=-c d$ since the train has mean depth $d$. Thus $u=c η/H$ and $H^3 u'=c d H H'$, giving the expression for $G$ in @water. Here primes denote differentiation in $z=x-c t$.

*The three depths.* Put $Q=c^2 d^2$. Integration of the second equation gives $(u-c)G+g H^2/2-2H^3(u')^2/3="constant"$. On substituting $u,G$ and absorbing the constant $-c^2 d$ we get
$ Q/H+g H^2/2+Q/3 (H''-(H')^2/H)=A. $
Multiply by $2 H'/H^2$. The last bracket with this multiplier is the derivative of $(H'/H)^2$. Integrating and multiplying by $H^2$ gives
$ Q/3 (H')^2=-g H^3+B H^2-2A H+Q. $
Choose the constants so the cubic is $g(H-h_1)(H-h_2)(h_3-H)$ with positive ordered depths. Its constant term gives $Q=g h_1 h_2 h_3$. Take the positive speed and the branch between $h_2$ and $h_3$. For either smooth nonconstant profile below, dividing by $H^2$ and differentiating recovers the preceding equation away from the turning points, and continuity covers the rest.

*Double root.* Take $(d,d,d+a)$ with $a>0$. Then $c^2=g(d+a)$ and $η=a sech^2(κ z/2)$, where $κ^2=3a/(d^2(d+a))$. Indeed $(η')^2=κ^2 η^2(1-η/a)$. To form $G$ use
$ η'=-κ η thin tanh(κ z/2), quad η''=κ^2 η(1-3η/(2a)). $

*Three distinct roots.* Take $h_2=h_1+b$ and $h_3=h_1+2b$, and put $P=h_1 h_2 h_3$ and $H=h_1+b(1+Y(κ z))$. The cubic is $g b^3 Y(1-Y^2)$. The first integral of @trains therefore gives $κ^2=3b/(2P)$ and $c=sqrt(g P)/d$. Use $η'=b κ Y'$ and $η''=b κ^2(1-3Y^2)$. The constant term in @cn-series fixes $h_1=d-b(1+π/(2K_0^2))$, and $b>0$ must leave $h_1$ positive. This sets the continuous mean. On a mesh even a smooth profile can contribute higher harmonics to the sampled mean.

== How many iterations does a velocity cost? <velocity>

The two fields advanced in time are $η$ and $G$. At each evaluation form $H=d+"Re" η$ on the fine grid of @fine-grid. Stop if any value is nonpositive. The energy measurement makes the same check. Positive samples alone do not rule out a dry point between nodes.

*Which part moves freely?* Write $A u=Π(H u)-∂_x Π(H^3 u_x)/3$. At rest its inverse is diagonal with entries $M_j=(d+d^3 k_j^2/3)^(-1)$. In the two fluxes retain terms of first degree about $η=G=0$. Then $η_t=-d u_x$ and $G_t=-g d η_x$. Hence the free matrix has zero diagonal and upper and lower entries
$ b_j=-i k_j d M_j, quad c_j=-i k_j g d, quad
 ω_j^2=-b_j c_j=(g d k_j^2)/(1+d^2 k_j^2/3)<(3g)/d. $
For the remainder form both full fluxes on the fine grid with the recovered velocity, project, multiply by $-i k_j$ and subtract $(b_j hat(G)_j,c_j hat(η)_j)$. On the periodic Serre wave at error $10^(-6)$ the prices in @price are #number("callsLaw") calls for `LawsonDP54()` (@Lawson1967; @Dormand1980) and #number("callsETD") for `ETDRK43()` (@Cox2002; @Kassam2005). The frequency bound alone cannot predict that ordering.

*How to recover the velocity.* Use the diagonal inverse $M$ to precondition the conjugate gradient iteration of #cite(<Hestenes1952>,supplement:[pp. 409--411]). In coefficient space put $(a,b)="Re" sum_j overline(a_j) b_j$. Start from $u=0$, $r=G$, $p=M r$ and $ρ_0=ρ=(r,p)$. At the start of each pass return $u$ if $ρ lt.eq.slant ε_"mach"^2 ρ_0$, with the $ε_"mach"$ of @quarter. This includes $G=0$. Otherwise form $v=A p$ by the two products above. Take
$ α=ρ/((p,v)), quad u←u+α p, quad r←r-α v, \
  σ=(r,M r), quad p←M r+(σ/ρ)p, quad ρ←σ . $
After $2n$ passes without a return the solve fails. The last update has no further test.

#align(center)[#numbers-table("velocity",compact:true)]

These are the initial states in double precision. Low and high are the extreme values of $H/d$. The bound is the ratio $b\/a$ of @conditioning, which limits the condition number of the system after preconditioning. The last column uses a fresh multiplication, $norm(A u-G)/norm(G)$. This can exceed $ε_"mach"$ because the recurrence measures a different norm and accumulates rounding errors.

== Why can a finer grid cost so few extra iterations? <conditioning>

A derivative multiplies a coefficient by $i k_j$. The inverse at rest compensates for two such derivatives. What remains depends on the range of depths, which determines the Chebyshev convergence bound of #cite(<Trefethen1997>,supplement:[Lecture 38, pp. 298--299, Theorem 38.5]).

#proposition[Let $d>0$ and let $0<h_- ⩽ h_+$ bound $H/d$ below and above at all fine nodes. Put $a=min(h_-,h_-^3)$ and $b=max(h_+,h_+^3)$. The eigenvalues of $B=M^(1\/2) A M^(1\/2)$ lie in $[a,b]$. In exact arithmetic the error after $s⩾1$ updates, or zero after earlier convergence, satisfies
$ norm(u_s-u)_A ⩽ 2 ((sqrt(b)-sqrt(a))/(sqrt(b)+sqrt(a)))^s norm(u_0-u)_A . $]
#proof[
Projection is the adjoint of evaluation with the mean on the fine grid. Moving the derivative across the inner product changes its sign. Thus $A$ is Hermitian and
$ norm(v)_A^2=(v,A v)=⟨ H abs(v)^2+H^3 abs(v_x)^2/3 ⟩_m . $
Here the brackets denote the mean over the $m$ fine nodes. Since $m>2K$, distinct modes of the band stay orthogonal on them, and replacing $H$ by $d$ gives $(v,M^(-1)v)$ as in @fft. The ratio lies between $a$ and $b$ term by term. Put $v=M^(1\/2)w$ for the asserted bounds. If $a=b$, the transformed matrix is scalar and one update suffices.

*Why minimisation?* Set $w=M^(-1\/2)u$ and transform residuals to $z=M^(1\/2)r$ and directions to $M^(-1\/2)p$. Write $p$ for this new direction. The recurrence in @velocity now uses $B$ and the identity preconditioner. After $s$ updates the directions already used span the space generated by $z_0,B z_0,…,B^(s-1) z_0$. They are mutually orthogonal for the $B$ inner product and $z_s$ is orthogonal to that space in the ordinary product.

To see this by induction, start with $p_0=z_0$. The new direction adds to $z_s$ a multiple of $p_(s-1)$. Since $z_s$ is orthogonal to the old space, $(z_s,p_s)=norm(z_s)^2$. Thus $p_s$ vanishes only with the residual, and the step length is defined until then. For $j<s-1$, $B p_j=(z_j-z_(j+1))/α_j$ belongs to the old space. For the last direction $(z_s,B p_(s-1))=-norm(z_s)^2/α_(s-1)$, exactly cancelled by the added multiple since $α_(s-1)(p_(s-1),B p_(s-1))=norm(z_(s-1))^2$. The direction thus enlarges the space by one unless the residual is zero. The step length makes the next residual orthogonal to it and preserves the earlier orthogonalities.

Consequently the error is $B$ orthogonal to every available correction and minimises the $B$ norm, equal to the original $A$ norm. These errors are $P(B)$ times the starting error with $P(0)=1$ and degree at most $s$, since $z_0$ is minus $B$ times that error. Choose
$ P(x)=frac(T_s ((a+b-2x)/(b-a)),T_s ((a+b)/(b-a))). $
The polynomial $T_s (cos θ)=cos(s θ)$ has modulus at most one on the interval from $-1$ to $1$. By the cosine recurrence the denominator is $(t^s+t^(-s))/2$ with $t=(sqrt(b)+sqrt(a))/(sqrt(b)-sqrt(a))$. Expansion in orthonormal eigenvectors gives the bound.
]

The estimate deteriorates as the least depth approaches zero. It neither fixes the iteration count nor guarantees success in finite precision.
