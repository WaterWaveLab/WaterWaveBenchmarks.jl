// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= Can one number represent sixteen waves? <scores>

On each wave $w$ let $C_(m w)$ be the work-precision price (#cite(<Hairer1993a>,supplement:[§II.10, pp. 249--253])) of method $m$ for the same error and cost unit. The denominator is the least available positive price on that wave. Include specialists and calibrated fixed steps when forming it. A solver eligible on only one wave can therefore raise everyone else's ratio there.
$ R_(m w)=C_(m w)/(min_j C_(j w)), quad W_m=max_w R_(m w). $ <ratios>
Every ratio is at least one. Multiplying every price on a given wave by the same positive constant changes none of them. Thus an expensive collision cannot dominate merely because it lasts longer. Conversely a very cheap equilibrium can determine the worst ratio.

== Who gets a vote? <families>

The five families in order are the three Schrödinger packets (@Zakharov1968), the four seas (@Majda1997; @Zakharov2001), the three Korteweg–de Vries trains with the collision (@Boussinesq1877; @Korteweg1895), the two Serre waves (@Serre1953a) and the two viscous fronts with the film (@Hopf1950; @Cole1951; @Oron1997). Controls and extra grids receive no votes. For each family $F$ use
$ ln G_(m F)=1/abs(F) sum_(w in F) ln R_(m w), quad
 ln G_m = 1/5 sum_F ln G_(m F). $ <means>
Here $abs(F)$ counts waves. Each member of a pair has weight $1\/10$ and each member of a quartet has weight $1\/20$. A missing cost leaves a score over the affected set undefined. Within a family only the methods compete that could lead on all the waves. The section on the worst wave, @worst, says which these are. One of them replaces the overall choice when its geometric mean in calls at $10^(-6)$ is at least ten per cent lower on that family. Otherwise the overall choice stays. The following rows give no guarantee for a particular member.

#align(center)[#numbers-table("groups",compact:true)]

#proposition[For two methods with complete prices the quotient of their geometric scores is the weighted geometric mean of their direct price ratios.]
#proof[
Subtract the logarithms in @means. On each wave the same log minimum cancels. The coefficient of each remaining log price ratio is $1/(5 abs(F))$. Exponentiation gives the result.
]

Adding a competitor without changing the waves can therefore change both means while preserving their quotient. Worst ratios have no such protection. Lowering the minimum on a single wave can move the maximum to that wave. Even an excellent average can hide a weakness that matters in a new calculation.

== Which risk matters to the reader? <worst>

Suppose any one of the waves might arrive tomorrow. If the loss is the factor paid over a solver chosen with hindsight, then the largest possible loss of using one method is exactly $W_m$. Minimising it answers this particular question. If instead the family is drawn uniformly and then a member uniformly within that family, the expected log loss is $ln G_m$ by @means. Neither assumption describes every laboratory. A user repeating a single experiment should price that experiment directly.

The table lists the general candidates in registry order at $10^(-6)$. Mean and worst refer to calls. The wave supplies the maximum or identifies the first missing price. Omit gives the worst ratio after removing that wave from this row alone. Time is a separate geometric score formed from seconds, each divided by the quickest measured time on that wave. Compare omit with worst in the same row. Different rows can omit different experiments.

#align(center)[#numbers-table("scores",compact:true)]

Every Lawson candidate (@Lawson1967) in this table has its worst ratio on the steady train, and the ratio can reach thousands. In that wave the linear and the nonlinear term cancel in each harmonic, and nothing moves. A Lawson method turns the two apart, by the angle $k^3 h$ in a step $h$, and has to resolve this turn. An exponential method (@Cox2002; @Krogstad2005; @Hochbruck2010) integrates a constant force exactly and keeps the balance.

The full ordering uses the worst ratio in calls, then the mean and finally a short method code to resolve exact ties. The general list requires automatic error control and support across the problem classes. The rules of @protocol exclude fixed steps, methods restricted to diagonal linear parts, methods needing an invariant, schemes excluded on damped waves and `DingKang43()` (@Ding2017a) whose estimator can miss an error. Eligibility is a policy applied separately from measuring work.

== Why do calls and seconds differ? <clock>

For timing, the first invocation warms the method. By default the shortest of two further runs counts, with an early stop if the first timed run takes at least half a second. The solver call is timed. Computing the reference, copying the visitor's wave and measuring its final error are outside the clock. Repeats must return exactly the same error and count. This does not prove equality of the states. Use `repeats=0` to measure work without timing. Time reflects the machine, allocations, transforms and any internal solves. Treat small gaps with caution. The ten per cent convention in the guide is a judgement, without a statistical confidence level.

== What can change the decision? <long>

*Resolution.* The first three columns below are the travelling train against its sampled formula. The last three are the disturbed train against a numerical target on each grid. Entries are estimated calls at $10^(-6)$ for methods in both studies. Compare across a row within one triple. In particular compare the growth of work when the cutoff doubles with the eightfold growth in the largest linear frequency.

#align(center)[#numbers-table("grids",compact:true)]

The ranking uses the ordinary 65-point numerical target even for the travelling train. The extra travelling sweeps ask for one error against the formula. Merging them with the ordinary rows would change the question. The disturbed train is one and the same wave on the three grids, as @trains explains. The exponential pairs here need nearly the same calls on each, while plain Dormand and Prince pays for each doubling of the cutoff.

*Duration.* The guide has one further decision rule. If either `ETDRK43()` or `Krogstad43()` leads the general ordering and both worst ratios lie strictly below $1.1$ times the minimum, consult the long train. A change requires fewer total calls at all three common local tolerances. Otherwise keep the short-run order. The other long runs provide context. This deliberately measures endurance at given settings. The final errors can differ.

#align(center)[#numbers-table("long",compact:true)]

These are total calls over four successive intervals of 512 on 65 points. Error compares with the exact profile at 2048. Shape minimises that error over translations. For example a perfect profile shifted by one mesh cell can have zero shape error and a nonzero error at a gauge.

== Has the profile changed or just moved? <alignment>

*What do the slices measure?* For the three exponential pairs take relative tolerances $10^(-4),10^(-5),10^(-6)$. Also follow Dormand and Prince at the tightest one. Continue from the saved step and state at each endpoint, taking the change of the cumulative count. Record the range of accepted step lengths. Require four ordered endpoints after sorting, finite nonnegative measurements, positive integral counts and positive step lengths in order. The three pairs must be complete. The Dormand and Prince comparison can be absent.

At each endpoint compare with the exact train, then align the exact train with the measured one. Among positive modes six to 32 record the largest measured modulus and the largest modulus of the difference after alignment. The largest of the four latter values measures the greatest observed disturbance at those endpoints. The shape and unshifted errors in @long use the last endpoint alone.

*How to remove phase.* For measured coefficients $u_j$ and exact ones $x_j$, minimising $sum_j abs(u_j-x_j e^(i j φ))^2$ maximises the real part of the cross term. Set $c_j=overline(u_j)x_j$, $a_j=c_j+overline(c_(-j))$, $A=abs(a_1)$ and $φ_0=-arg(a_1)$. On an odd grid combine opposite modes to obtain $A cos(φ-φ_0)+"Re" sum_(j⩾2) a_j e^(i j φ)$ up to a constant. Write $B=sum_(j⩾2) abs(a_j)$. Comparison with the value at $φ_0$ confines a maximum to $A cos(φ-φ_0) ⩾ A-2B$. The condition $A>2B+sum_(j⩾2) j^2 abs(a_j)$ is checked for each profile. Since $A>2B$, that arc lies inside the half circle $abs(φ-φ_0)<π\/2$, and the second derivative is strictly negative on it. The maximum is unique modulo a period. On the enclosing half circle outside that arc the derivative of the first harmonic has modulus at least $2 sqrt(B(A-B))$. The remaining derivative has modulus at most $sqrt(B sum_(j⩾2) j^2 abs(a_j))$ by Cauchy–Schwarz. The condition bounds the last sum by $A-2B<4(A-B)$, so for $B>0$ this modulus is strictly smaller. Thus bisection of the derivative on the half circle finds the maximum. For a pure first harmonic the remaining derivative is zero.

The search requires the strict test above. Failure stops the comparison without claiming that two maxima exist. Otherwise bisect $[φ_0-π/2,φ_0+π/2]$ sixty times, keeping the right half when $-sum_(j⩾1) j "Im"(a_j e^(i j φ))>0$ at the midpoint and the left half otherwise. Shift the exact coefficients by the midpoint of the final interval. Rounding may leave the endpoints unchanged before the end.

== How is the recommendation made? <decision>

*How much does the sample matter?* Compute the three prices in calls and the middle one in seconds separately. A wave without any middle call price is unavailable for all four comparisons. For a restricted method take only eligible waves, skip empty families and divide the sum of log family means by the number of families left. A missing price within this set still prevents a score. The first wave attaining the largest ratio identifies the worst case.

To measure sensitivity, omit one wave at a time from every row and repeat the ordering for each of the four measures. Keep the original minima on the remaining waves and redistribute the weight within each family. List only complete candidates. This differs from omitting each method’s own worst wave in @worst.

*How do ties end?* The codes in the order of the candidate table are `BS` (@Bogacki1989), `RK`, `DP` (@Dormand1980), `Ts` (@Tsitouras2011), `V6` (@Verner1978), `Heun`, `K` (@Krogstad2005), `ETD` (@Cox2002; @Kassam2005), `M0`, `M1`, `M2`, `G1` and `G2` (@Eichwald2013). For the general order minimise the worst ratio, then the mean, then the code in alphabetical order. Missing scores come last. Without a complete candidate there is no general choice. Apply the duration test in @long to this order before looking at families. Within a family minimise the mean first, then the worst ratio and code. The best method of a family replaces the general choice there if its mean is at most nine tenths of the mean of the general choice *on the same family*. The replacement saves $100(1-G_"best"/G_"chosen")$ per cent there.

*Which refinements enter?* For the travelling train on each of 65, 129 and 257 points take `ETDRK43()`, `Krogstad43()`, `LawsonDP54()`, `LawsonRK43()` and `DingKang43()`. The grid comparison matches methods by name. Only a full rectangle of prices gives the plot with both axes logarithmic. Its key divides the finest price by the coarsest. On the two finer disturbed grids add the generalized Dormand and Prince method of degree one and ask for all three targets. For the carried front compare 577 with 1153 points. Take the three exponential pairs, Dormand and Prince and its generalized form of degree two. The fine price divided by the coarse one measures the extra calls at the middle target. No refinement receives a second vote.

*What does the short guide keep?* Start with the overall choice, the three exponential pairs, Dormand and Prince and the family winners, without repetitions. Fill any space up to six columns in order with generalized Dormand and Prince of degree two, plain Dormand and Prince with equal steps and Tsitouras, keeping only available distinct methods. Round prices only after the decisions. A reader who needs a different target should go back to the trials.

