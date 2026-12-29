<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Read the scores

Identify the wave that costs a method most and see how much it changes the ranking. Normalising each method's work-precision price (in the sense of [Hairer1993a](@cite), §II.10, pp. 249 to 253) by the least available price for the same wave, error and unit puts all sixteen waves on a dimensionless scale. Include specialist methods and equal steps in that minimum. Compare unrounded ratios.

## Five families

The families in order are Schrödinger packets ([Zakharov1968](@cite)), random seas ([Majda1997](@cite); [Zakharov2001](@cite)), Korteweg–de Vries waves ([Boussinesq1877](@cite); [Korteweg1895](@cite)), Serre waves ([Serre1953a](@cite)), and viscous fronts with the falling film ([Hopf1950](@cite); [Cole1951](@cite); [Oron1997](@cite)). Within a family only the general candidates of the next section compete. One of them replaces the overall choice when its geometric mean in calls at 10⁻⁶ is at least ten per cent lower on that family.

[groups](@table)

Take the geometric mean within each family and then over families. The worst ratio takes the largest individual ratio. A missing price leaves the score for that collection undefined. See [families](@manual).

## General candidates

The table uses the same target. The columns give the geometric mean in calls, the largest ratio, its wave or the first missing price, the worst after omitting that wave, and the geometric mean formed independently from timings. The omission differs from row to row.

[scores](@table)

General eligibility also requires adaptive control and support across problem types. The ordering uses worst calls ratio, mean and short code in that order. Choosing the worst protects against an unknown single wave among those tested. Other uses assign different weights. See [worst](@manual).

A family winner may lose on an individual wave. The fronts and film form one family. The three trains and the overtaking waves form another. The two single-frequency controls stay outside the ranking.

The method `DingKang43()` ([Ding2017a](@cite)) reuses the last force at the next step, saving one call per adaptive step after the first. Its error estimate can miss a large error even for autonomous forcing. It competes on individual waves but cannot set the default.

For exact ties compare codes alphabetically. In table order these are `BS RK DP Ts V6 Heun K ETD M0 M1 M2 G1 G2`, spanning the integrating-factor Runge–Kutta pairs of [Lawson1967](@cite), [Bogacki1989](@cite), [Dormand1980](@cite), [Tsitouras2011](@cite) and [Verner1978](@cite), the exponential pairs of [Krogstad2005](@cite), [Cox2002](@cite) and [Kassam2005](@cite), and the modified and generalized Lawson schemes of [Eichwald2013](@cite). Within a family minimise mean first, then worst ratio and code. Compare with the general choice on that same family. For a restricted method skip ineligible waves and empty families, with equal weight on the families left. For a sensitivity check remove the same wave from every row, keep the other minima and recompute the means. See [decision rule](@manual:decision).

## Refine one wave

The first three grid columns use the travelling train against the formula. The next three use the disturbed train against numerical targets. Each cell estimates calls at 10⁻⁶. Extra grids have no separate votes. The disturbed train is the same wave on the three grids, see [trains](@manual).

[grids](@table)

On the carried front the costs at 10⁻⁶ on both 577 and 1153 points round to 896 for `ETDRK43()` and 889 for `Krogstad43()`. A finer grid makes each call more expensive.

The disturbed train needs at least eleven points for its five pairs. On 65 points at 10⁻⁶, `ETDRK43()` needs about 76,519 calls on this wave, `DingKang43()` needs 61,213 and `LawsonDP54()` needs 40,316. Disturbing the train releases free modes that no longer move with its crest.

On the exact travelling train doubling the largest wavenumber multiplies the fastest linear frequency by eight. The three estimates at 10⁻⁶ on 65, 129 and 257 points round to 4361 calls for `ETDRK43()`, 4173 for `Krogstad43()` and 3489 for `DingKang43()`. From 65 to 257 points the count grows by a factor of 16.56 for `LawsonDP54()` and 71.95 for `LawsonRK43()`. See [how to repeat these trials](repeat.md).

## Check a long run

The comparison guide can consult the long train when either of the designated pairs leads and both worst ratios are strictly below 1.1 times the least. Only a consistent advantage in total calls at every common local tolerance can override the short order. The exact rule is in [long](@manual).

[long](@table)

Error compares with the exact wave after 2048 time units. Shape removes a translation first. The tolerances here are local. This experiment asks a different question from pricing a common final error.

Continue through four intervals of 512 and difference the cumulative counts. At each end align the exact coefficients x with the computed ones u by maximising `Re Σ aⱼ exp(ijφ)` over positive indices, where `cⱼ = conj(uⱼ)xⱼ` and `aⱼ = cⱼ + conj(c₋ⱼ)`. Require `|a₁| > Σ (2+j²)|aⱼ|` over `j ⩾ 2`. Bisect the derivative sixty times on the half circle centred at `−arg(a₁)`. A failed test stops the search. Record the largest aligned discrepancy in modes six to 32 over the four endpoints separately from the final shape error. See [uniqueness proof](@manual:alignment) for the proof that the maximum is unique.
