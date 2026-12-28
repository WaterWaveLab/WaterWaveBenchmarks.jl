<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Choosing a time stepper

Compare calls to the nonlinear term at a final relative error of **10⁻⁶**.
A ratio of two means twice the work of the cheapest method for that wave.
See [every method’s mean, worst ratio and worst wave](ranking.md).

**Across all waves.** Start with `ETDRK43()`. Its mean ratio is 2.244 and its worst is 4.752 on `disturbed_train`.
The worst ratios for `ETDRK43()` and `Krogstad43()` are 4.752 and 4.656.
The gap of 2.1% is below ten per cent, so the short tests leave the two pairs tied.
On the [long train](ranking.md#which-pair-costs-less-on-the-long-train), `ETDRK43()` used fewer calls at all three local tolerances.
After the start the method `DingKang43()` saves one evaluation in each step that it chooses itself. Its estimate can be blind, even for a force without explicit time dependence, so it is an option and cannot lead.
With no method specified, `evolve!` uses `ETDRK43()` with a linear part and `LawsonDP54()` without one.

**Within each family.** Only general adaptive candidates compete. Another method replaces `ETDRK43()` only when it saves at least ten per cent in mean calls over that family. Each worst ratio uses the cheapest solver
on that particular wave. A family winner need not win on every wave. Treat differences smaller than ten per cent as inconclusive.

**Schrödinger packets.** The family winner is `ModifiedLawson(LawsonDP54(), 2)`. The mean is 1.004 (53.3% saved). The worst ratio is 1.013 on `bound_state`.

**Random seas.** The family winner is `GeneralizedLawson(LawsonDP54(), 2)`. The mean is 1.021 (65.6% saved). The worst ratio is 1.056 on `damped_turbulence`.

**Korteweg–de Vries.** Keep `ETDRK43()` (no other general adaptive candidate saves at least ten per cent). The mean is 1.858 and the worst ratio is 4.752 on `disturbed_train`.

**Serre.** The family winner is `LawsonDP54()`. The mean is 1.1 (40.8% saved). The worst ratio is 1.124 on `serre_cnoidal`.

**Viscous fronts and falling film.** The family winner is `GeneralizedLawson(LawsonDP54(), 1)`. The mean is 1.175 (54.5% saved). The worst ratio is 1.41 on `carried_bore`.

Read each cell as estimated calls at **10⁻³ / 10⁻⁶ / 10⁻⁹**, rounded to whole calls.
The final two rows compare all waves at 10⁻⁶.
Select a wave for the measured settings.

| Wave | ETDRK43() | Krogstad43() | DingKang43() | LawsonDP54() | ModifiedLawson(LawsonDP54(), 2) | GeneralizedLawson(LawsonDP54(), 2) | GeneralizedLawson(LawsonDP54(), 1) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| [soliton](time_steppers_soliton.csv) | 238 / 1211 / 6612 | 241 / 1252 / 6904 | 196 / 971 / 5291 | 226 / 751 / 1788 | 190 / 611 / 1524 | 190 / 612 / 1415 | 189 / 616 / 1422 |
| [bound_state](time_steppers_bound_state.csv) | 270 / 1079 / 5443 | 258 / 1065 / 5570 | 201 / 963 / 5148 | 355 / 926 / 2832 | 291 / 752 / 1844 | 290 / 754 / 1846 | 291 / 751 / 1787 |
| [breather](time_steppers_breather.csv) | 385 / 2126 / 11807 | 398 / 2188 / 12165 | 321 / 1723 / 9628 | 276 / 851 / 2292 | 290 / 616 / 1696 | 284 / 637 / 1480 | 300 / 621 / 1610 |
| [turbulence](time_steppers_turbulence.csv) | 168 / 945 / 5287 | 168 / 948 / 5306 | 138 / 762 / 4270 | 89 / 250 / 775 | 89 / 250 / 775 | 89 / 250 / 776 | 89 / 250 / 775 |
| [damped_turbulence](time_steppers_damped_turbulence.csv) | 151 / 844 / 4721 | 151 / 847 / 4741 | 124 / 678 / 3780 | 85 / 230 / 692 | 85 / 230 / 692 | 85 / 230 / 692 | 85 / 230 / 692 |
| [focusing_sea](time_steppers_focusing_sea.csv) | 363 / 1791 / 10249 | 372 / 1770 / 10088 | 291 / 1440 / 8243 | 598 / 1721 / 5275 | 407 / 1313 / 4244 | 375 / 903 / 3751 | 382 / 946 / 3841 |
| [defocusing_sea](time_steppers_defocusing_sea.csv) | 486 / 1943 / 11176 | 486 / 1930 / 10992 | 265 / 1560 / 9091 | 362 / 1642 / 6100 | 317 / 1349 / 3600 | 314 / 747 / 3077 | 306 / 777 / 3116 |
| [cnoidal](time_steppers_cnoidal.csv) | 881 / 4361 / 23791 | 881 / 4173 / 22667 | 653 / 3489 / 19038 | 41648 / 41720 / 42153 | 42350 / 41770 / 42120 | 41780 / 41546 / 41775 | 41958 / 41258 / 41977 |
| [disturbed_train](time_steppers_disturbed_train.csv) | 13146 / 76519 / 431135 | 12896 / 74969 / 422473 | 10518 / 61213 / 344877 | 42115 / 40316 / 44424 | 41759 / 40214 / 94484 | 41482 / 40280 / 69803 | 41894 / 41846 / 76470 |
| [steady_train](time_steppers_steady_train.csv) | 26 / 26 / 26 | 26 / 26 / 26 | 23 / 23 / 23 | 41876 / 41924 / 42144 | 41378 / 42229 / 42434 | 41600 / 41360 / 42272 | 41774 / 41638 / 42194 |
| [overtaking](time_steppers_overtaking.csv) | 1492 / 6898 / 35652 | 1454 / 6871 / 35045 | 1192 / 5504 / 28335 | 2105 / 6323 / 20285 | 2072 / 5953 / 15678 | 2063 / 5887 / 17208 | 2058 / 6046 / 17265 |
| [serre_solitary](time_steppers_serre_solitary.csv) | 96 / 256 / 1394 | 96 / 224 / 1069 | 71 / 210 / 1117 | 74 / 170 / 526 | 74 / 170 / 526 | 74 / 170 / 526 | 74 / 170 / 526 |
| [serre_cnoidal](time_steppers_serre_cnoidal.csv) | 86 / 267 / 1446 | 86 / 276 / 1496 | 59 / 214 / 1160 | 56 / 141 / 421 | 56 / 141 / 421 | 56 / 141 / 421 | 56 / 141 / 421 |
| [viscous_bore](time_steppers_viscous_bore.csv) | 106 / 259 / 1678 | 111 / 222 / 1451 | 75 / 202 / 1342 | 68 / 107 / 570 | 80 / 138 / 644 | 68 / 134 / 400 | 68 / 108 / 474 |
| [carried_bore](time_steppers_carried_bore.csv) | 271 / 896 / 4871 | 271 / 889 / 4835 | 183 / 727 / 4061 | 152 / 434 / 1688 | 152 / 375 / 1269 | 152 / 408 / 1276 | 152 / 369 / 1255 |
| [falling_film](time_steppers_falling_film.csv) | 319 / 1714 / 14220 | 336 / 1622 / 13152 | 259 / 1276 / 8599 | 667 / 3605 / 31177 | 391 / 7825 / 46328 | 509 / 1809 / 2976 | 428 / 939 / 4392 |
| Mean ratio | 2.244 | 2.188 | 1.816 | 2.332 | 2.295 | 1.992 | 1.878 |
| Worst ratio and wave | 4.752 on `disturbed_train` | 4.656 on `disturbed_train` | 3.802 on `disturbed_train` | 2466.0 on `steady_train` | 2484.0 on `steady_train` | 2433.0 on `steady_train` | 2449.0 on `steady_train` |

On a wave of your own, compute `phase_ratio(u, w.problem, t)` on a typical state to see whether the force turns with the free waves, and follow the rule in the [README](../../README.md#which-method-should-i-try).
On the Serre waves the modes travel almost freely. The modified and the generalized methods then use no polynomial and make the calls of `LawsonDP54()`.
The first two seas start with random phases, and the other two start after 1000 units of forcing and damping.
Check the finer grids before committing to a Lawson method on a stiff dispersive problem: compare the [travelling train on three grids](ranking.md#what-happens-when-we-refine-the-travelling-train),
the [disturbed train](ranking.md#what-changes-when-the-train-is-disturbed)
and the [carried bore on two grids](ranking.md#does-refining-the-carried-bore-cost-extra-evaluations), alongside the elapsed timings in the [full ranking](ranking.md).
From 65 to 257 points on the travelling train, calls at 10⁻⁶ grow by a factor of 1.0 for `ETDRK43()` and 16.56 for `LawsonDP54()`.
A small final error on one grid cannot certify the trajectory or spatial resolution.
