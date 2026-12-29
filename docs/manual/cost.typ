// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
= What does the requested error cost? <estimate>

The table from #name("compare") has one row for each trial, with the fields `wave`, `method`, `setting`, `error`, `evaluations`, `seconds`, `failure`, `points`, `reference`, `precision`, `parameters` and `automatic`. An empty `failure` means that the run finished. Such a table is the input to #name("cost_at"), a sequence of trials ordered from coarse to fine *within each solver*. The routine groups by wave, solver label, point count, reference label, precision, parameters and whether the sweep was automatic. It preserves the order of the rows inside each group. Sorting by achieved error first would erase the very reversals we need to see.

== The last miss matters <last>

Call a finite error no larger than the target $ε$ a hit. Skip budget stops, whose `failure` reads `evaluation budget exhausted`, and treat other failures as misses. Read from the fine end until the last miss. Only the uninterrupted series of hits after it can establish a price. An automatic sweep needs at least two such hits. An explicit list needs one. With no qualifying hit the price is missing, even if there was an isolated success earlier.

Here is part of a saved sweep for #number("case"). The final column marks the two rows used at $10^(-6)$. Look at the errors in setting order before looking at the calls.

#align(center)[#numbers-table("turn",compact:true)]

A finer setting can expose an error that happened to cancel at a coarser one. It can also take fewer calls if the controller encounters fewer rejected steps. A hit therefore says something about this setting and this wave. No finite scan tests every intermediate setting.

== What a missing value means <missing>

For calls the routine continues past hits with no counted work to the first counted hit in that final series. A zero count can still test accuracy. For seconds the first hit of that series is selected, whatever its number of calls, and it needs a positive finite time. An empty time cell in a raw CSV often means that the comparison did not time that setting. Only the neighbours needed for $10^(-6)$ were scheduled for isolated timing in the main sweep.

An exhausted budget censors the measurement. Its last partial state cannot tell us the error at the end. A blow-up, by contrast, is evidence against using that setting. Keep the `failure` column and the budget with the table. Reporting the cap as the cost of success would turn unfinished integrations into apparently competitive results.

The default `max_evaluations` is 200,000 per invocation. The disturbed train and extra travelling train sweeps allow 5,000,000. Reference work is separate. Calls to `w.problem.nonlinear!` count automatically, including rejected steps. For a separate implementation add one to `w.evaluations[]` per evaluation. The limit cannot stop work between calls. Catching the exception leaves the exhaustion flag set.

== Interpolation inside a measured interval <price>

Let the last miss have error $a$ and cost $A$, and the selected hit error $b$ and cost $B$. For $a>ε>b>0$ and $0<A<B$ with finite data, draw the straight line in the work-precision plane of log error and log cost (#cite(<Hairer1993a>,supplement:[§II.10, pp. 249--253, Figs. 10.5--10.6])). Its value at $ε$ gives
$ θ=(ln(ε\/b))/(ln(a\/b)), quad C(ε)=B^(1-θ) A^θ. $ <interpolation>
In computation subtract logarithms to avoid forming a large ratio. The following brackets are for @fig-switch. The last column uses the full data before rounding.

#align(center)[#numbers-table("bracket", compact:true)]

If the hit alone is usable, take its observed cost. Examples include an exact hit, zero error, an absent miss, a breakdown just before the hit, a missing time at the miss or a nonincreasing cost. If the two logarithms no longer separate the target strictly, the code also uses the hit. If the fine end never reaches the target, no line extends the experiment. A fractional count is a price estimate. To schedule a run, keep the actual setting and recheck the achieved error.

#proposition[The estimate lies between the observed costs and is exact for $E(C)=α C^(-p)$ with $α,p>0$. If instead $f(x)=ln C(exp x)$ is twice differentiable for $ln b⩽x⩽ln a$ with $abs(f'') ⩽ M$, the absolute error in log cost is at most $M (ln a-ln b)^2/8$.]
#proof[
The weight lies between zero and one. In the power law $f(x)=(ln α-x)/p$, hence interpolation is exact. Otherwise let $l$ be the line and put $u=ln b$, $v=ln a$, $z=ln ε$. Choose $q$ so that
$ f(x)-l(x)-q(x-u)(x-v) $
vanishes at $z$ as well as at $u,v$. Two applications of Rolle's theorem give $2q=f''(ξ)$ for an interior point. Use $(z-u)(v-z) ⩽ (v-u)^2/4$.
]

*Why stop at the last observation?* Suppose no run goes below log error $u$. Even if the measured curve extends smoothly to smaller errors, add $c(u-x)^3$ to its log cost for $x<u$, with $c>0$, and nothing elsewhere. This preserves two continuous derivatives, every observation and a decreasing trend. At any $x<u$ the new cost can exceed any proposed price. Extrapolation needs an assumption about that unseen interval.

== How the settings are found <sweep>

The default requests are $10^(-3),10^(-6),10^(-9)$. The call #name("compare") descends by decades through tolerances $10^(-j)$ for $j=2,…,ceil(-log_10 ε_"mach")$ or doubles from eight steps through $2^60$ for fixed methods. Here $ε_"mach"$ is again the distance from one to the next larger number. The scan ends below the smallest request, at a budget stop that follows a trial within the budget, or after three budget stops in a row. It adds the two logarithmic trisection points in each crossing interval and each interval touching a budget stop, rounding step counts. For a lone last hit halve the tolerance or multiply the steps by $2^(1/3)$ and round up. If bounded by a budget stop use the geometric midpoint instead, rounding steps down and skipping duplicates. Explicit `settings` suppress all additions.

A threshold crossing in either direction counts, including a breakdown on the missing side. The coarse pass tests strictly below the smallest request. A hit in the later scans includes equality. In seeking one confirmation, skip budget stops and compare the last two remaining errors, using infinity for an absent predecessor. Add a trial if any target lies at or above the last error and strictly below the preceding one. Reorder by setting after each refinement pass.

== Which trials enter the ranking? <protocol>

A missing trial and a costly one answer different questions. Here is how to reconstruct the experiment behind @scores.

Supply positive finite targets and distinct method labels. All built-in solvers in one explicit sweep receive the same settings. These must be positive whole counts in increasing order or tolerances strictly between zero and one in decreasing order, allowing equal neighbours. A solver of your own, which @visitor calls a visitor, needs explicit settings. The final prices sort by wave, then point count, then price at the first target with missing prices last within the group.

*Choose the field of competitors.* Start with the thirteen adaptive candidates in @worst, built on the integrating factor of @Lawson1967, the Runge–Kutta pairs of @Bogacki1989, @Dormand1980, @Tsitouras2011 and @Verner1978, the exponential pairs of @Cox2002, @Kassam2005 and @Krogstad2005, and the polynomial force subtraction of @Eichwald2013. Add `DingKang43()` (@Ding2017a), the optimised Dormand and Prince frame (@Lovisetto2022), equal steps of Dormand and Prince, the classical fourth order formula (@Hairer1993a) with and without an integrating factor, the two Adams formulas of orders three and four with that factor, and the fixed exponential formulas of @Cox2002, @Krogstad2005 and @Hochbruck2005.

For an undamped wave also try the pair of @Cash1990, the high-order pairs of @Verner1978 of orders seven to nine, the modified and generalized forms of Verner of order eight with linear force prediction, its optimised frame (@Lovisetto2022) and its equal steps, and relaxed Dormand and Prince (@Ketcheson2019; @Ranocha2020). Backwards stages can amplify a damped mode. In both lists restrict optimised frames to diagonal linear parts and relaxation to a supplied invariant. In particular the Serre energy of @water is unavailable for relaxation.

*Measure work first.* Give each eligible method the target of @recipe. The travelling train, the disturbed train and the carried front have the further grids of @long. Independent sweeps may run concurrently. The slow second order Heun trials for the solitary Serre wave can run separately. Reunite the remaining methods and then Heun before pricing. The order of completion gives no advantage.

*Measure time separately.* After all sweeps, regenerate the target and require the same reference label, precision, parameters and automatic selection. At $10^(-6)$ repeat the counted hit and then the preceding miss of @last, when present and successful. Require identical error and count before attaching a time. Use @clock for the repetitions. The other targets have call prices alone. On the extra grids time only the three exponential pairs. A partial sweep of selected waves omits the timing pass.

*Does a repetition agree?* A saved file has fourteen columns. The first twelve are those of the table from #name("compare"), in the order of @estimate. The last two give the discrepancies in @recipe. The reader checks the wave and grid size and requires each of the last six columns to be constant within a sweep. An absent or empty sweep gives no evidence. A mixed one must be repeated.

To compare two collections, match corresponding sweeps and use the method and setting as the key. Count absent and additional keys, changes in calls, error and failure text. Report the largest absolute change of count. For finite errors use $abs(e_"new"-e_"old")/max(abs(e_"old"),10^(-300))$. The comparison skips whole sweeps without a counterpart, ignores seconds and assumes unique keys. Equal counts alone cannot establish equal answers.
