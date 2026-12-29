// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= How much can we trust the answer? <trust>

A solver can reproduce a wrong answer to many digits. Following the verification separation of #cite(<Roache1997>,supplement:[p. 123]), start by separating three states. Let $s$ be the exact solution of the finite system of ordinary differential equations, $r$ the stored target and $q$ the sampled solution of the continuum equation when known. For a computed state $u$ at the same final time,
$ u-q=(u-s)+(s-q). $
The first term includes time integration and arithmetic. The second includes how the domain, grid and projection represent the continuum problem. These vectors can cancel. In particular the smallest error against a formula need not indicate the most accurate integration of the finite system.

== A common target for all methods <recipe>

The function #name("reference") takes two integration paths. The first supplies `state`. The column `difference` measures the second against the first. The column `distance_to_exact` measures the first against the formula, when present. The methods have separate stage formulas and share the same spatial code.

For the ordinary undamped problems use `LawsonVerner(9)` and `LawsonVerner(7)`, combining the integrating factor of @Lawson1967 with the high-order embedded pairs of @Verner1978. When `damped` is true use `LawsonVerner(6)` and `LawsonTsit54()` (@Tsitouras2011) to avoid backwards stages. With the $ε_"mach"$ of @quarter the relative tolerances are $50 ε_"mach"$ and $5000 ε_"mach"$. For the disturbed train both are $50 ε_"mach"$. Each absolute tolerance multiplies the corresponding relative tolerance by the largest initial coefficient modulus in that field. The film (@Kassam2005) is an exception. Use `Krogstad4()` (@Krogstad2005) and `HochbruckOstermann4()` (@Hochbruck2005; @Hochbruck2010) with 10,000 equal steps each. The refinement of the travelling train in @long uses the formula directly.

#align(center)[#numbers-table("checks",compact:true)]

Both columns are relative errors on the ranking grid. A dash means no formula. The two controls are outside this table. A large discrepancy relative to the requested tolerance calls for a tighter check before attaching meaning to a small cost difference.

== What can agreement prove? <evidence>

For one field write $e(u,r)=norm(u-r)/norm(r)$, with the second argument setting the scale. Against zero the value is zero for zero and infinite otherwise. For two fields #name("relative_error") takes the larger of their separate relative errors. This prevents the larger field from hiding a poor result in a smaller one. It also makes a nearly vanishing reference field a demanding test.

#proposition[For one field, the errors of the two integrations satisfy $max(norm(r-s),norm(v-s)) ⩾ norm(v-r)/2$. Agreement alone gives no upper bound.]
#proof[
Use $norm(v-r) ⩽ norm(v-s)+norm(s-r)$. For the converse take $r=v=s+b$. The discrepancy is zero for every common bias $b$. A shared error in a dispersion sign is one way for that to happen.
]

#proposition[Suppose each nonzero reference field satisfies $norm(r-s) ⩽ δ norm(r)$ for a known $0 ⩽ δ < 1$. For one or more such fields write $E$ for the largest measured relative error and $E_s$ for its counterpart against the true fields. Then
$ (max(0,E-δ))/(1+δ) ⩽ E_s ⩽ (E+δ)/(1-δ). $] <uncertainty>
#proof[
For each field the true denominator lies between $(1-δ)norm(r)$ and $(1+δ)norm(r)$. The numerator changes by at most $δ norm(r)$ by the reverse triangle inequality. Divide and take maxima. For the lower bound use the field attaining $E$.
]

The second integration supplies no such $δ$ by itself. Where a formula is available, the last column of the table in @recipe helps directly. It gives $δ_q=e(r,q)$, the distance of the target from the sampled formula on the scale of the formula, and the larger of the two for a pair. The error $E_q$ of a run against the formula then satisfies
$ (1-δ_q)E-δ_q ⩽ E_q ⩽ (1+δ_q)E+δ_q. $
Indeed $norm(u-q)$ differs from $norm(u-r)=E norm(r)$ by at most $norm(r-q)=δ_q norm(q)$, and $norm(r)$ lies between $(1-δ_q)norm(q)$ and $(1+δ_q)norm(q)$. Divide by $norm(q)$. For a pair apply the upper bound to each field and the lower bound to the field that attains $E$. No condition on the size of $δ_q$ is needed.

#example("trust")

== How do we check a reference independently? <probes>

*Why these exceptions?* On the film the most negative free rate is $λ=6^2-6^4=-1260$. With the step $h=30\/10000$ this gives $h abs(λ)=3.78$. Both exponential formulas carry that decay exactly for the homogeneous equation. This observation alone does not establish accuracy with the flux present. On the disturbed train with 257 points, changing just the check from $5000 ε_"mach"$ to $50 ε_"mach"$ reduces the discrepancy from #number("loose") to #number("tight"). The larger discrepancy exceeds the smallest target. This does not tell us which integration erred.

*Checking the formulas.* Substitute each of the twelve profiles at ten random space and time pairs. With 60 decimal digits, numerical differentiation and the exact multiplier on a single tone, the largest absolute equation residual was below $4.2 times 10^(-51)$. For the Serre profiles this includes the definition of $G$. For derivative order $j$ at working precision $p$ bits use $h=2^(-p-10)$ and the centred difference
$ (2h)^(-j) sum_(l=0)^j (-1)^(j-l) binom(j,l) f(x+(2l-j)h). $
The binomial expansion gives the $j$-fold difference. On smooth data its leading term is the derivative since each centred difference divided by $2h$ is $∂_x+O(h^2)$ by Taylor expansion. Evaluate with $(p+20)(j+1)$ bits to allow for cancellation, repeating the rule at the current precision for nested derivatives. The profile check uses $10^(-55)$ for the mean gap and the series cutoff of @quarter. These samples test neither the periodic join of a line solution nor its projection.

*Checking the six other waves.* On the default grids a third run at relative tolerance $10^(-10)$ gave the following discrepancies against $r$. With `LawsonDP54()` (@Lawson1967; @Dormand1980) they were $8.83 times 10^(-13)$ and $6.20 times 10^(-13)$ for the undamped and damped random seas and $4.43 times 10^(-12)$ for the disturbed train. With `GeneralizedLawson(LawsonDP54(), 1)` (@Eichwald2013) they were $1.491 times 10^(-11)$ for the film, $1.495 times 10^(-11)$ for the focusing sea and $4.427 times 10^(-12)$ for the defocusing sea. These runs still share spatial code. Compare common modes on finer grids separately.

*How to check a change of grid.* For the film compare the modes common to the two meshes after removing any difference of origin as in @trains. Divide the norm of their difference by the norm on the coarse grid. Separately divide the norm of all higher modes by the full fine norm. Orthogonality makes these different tests. The first can be small when the second is large.
