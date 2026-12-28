<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# What does a given final relative error cost?

Each entry gives the **geometric mean / worst ratio and wave**. A ratio of two
means twice the cost of the cheapest solver on that wave, including specialists
and fixed steps. Each family has equal weight in the mean. Its waves share that
weight equally. A dash names the first wave lacking a confirmed price.
Treat differences below ten per cent as inconclusive.

The table orders general adaptive methods by their worst ratio in calls at 10⁻⁶.
An exact tie favours the smaller mean, then the code. The [guide](README.md)
starts with the leader unless the long train breaks a tie. When `ETDRK43()` and `Krogstad43()` both lie less than ten per cent above
the best ratio and one leads, the [long train](#which-pair-costs-less-on-the-long-train)
decides if one uses fewer calls at every tolerance. This adds no wave to
the ranking. Within a family the guide compares only general adaptive candidates
and leaves the overall choice only when another candidate saves at least ten per cent in mean calls.

The error is relative to the final reference on the same grid. An estimate
requires two hits after the last miss and success on every finer finished trial.
A breakdown counts as a miss. Budget stops are excluded. The limit is
five million calls for the disturbed train and 200,000 for each other ranked wave.
Interpolation uses logarithms between the last miss and next hit for finite
positive errors and increasing costs. Otherwise the observed hit supplies the cost.
Only the neighbours needed for 10⁻⁶ were timed, in isolation after the sweep.
Seconds give the shorter of two runs after warm-up, with one run enough if it
took at least half a second.

| Code | Candidate | Calls 10⁻³ | Calls 10⁻⁶ | Calls 10⁻⁹ | Seconds 10⁻⁶ |
| --- | --- | --- | --- | --- | --- |
| K | `Krogstad43()` | 1.953 / 3.469 on `viscous_bore` | 2.188 / 4.656 on `disturbed_train` | 3.843 / 9.51 on `disturbed_train` | 2.329 / 5.605 on `disturbed_train` |
| ETD | `ETDRK43()` | 1.942 / 3.312 on `viscous_bore` | 2.244 / 4.752 on `disturbed_train` | 3.991 / 9.705 on `disturbed_train` | 2.318 / 5.685 on `disturbed_train` |
| RK | `LawsonRK43()` | 3.707 / 242.9 on `steady_train` | 3.751 / 689.2 on `steady_train` | 6.83 / 1832.0 on `steady_train` | 3.373 / 239.0 on `steady_train` |
| BS | `LawsonBS32()` | 3.933 / 450.3 on `steady_train` | 7.859 / 1238.0 on `steady_train` | – on `cnoidal` | 7.754 / 501.2 on `steady_train` |
| G2 | `GeneralizedLawson(LawsonDP54(), 2)` | 2.952 / 2447.0 on `steady_train` | 1.992 / 2433.0 on `steady_train` | 1.69 / 2487.0 on `steady_train` | 2.474 / 1120.0 on `steady_train` |
| G1 | `GeneralizedLawson(LawsonDP54(), 1)` | 2.93 / 2457.0 on `steady_train` | 1.878 / 2449.0 on `steady_train` | 1.77 / 2482.0 on `steady_train` | 2.214 / 1085.0 on `steady_train` |
| DP | `LawsonDP54()` | 3.178 / 2463.0 on `steady_train` | 2.332 / 2466.0 on `steady_train` | 2.302 / 2479.0 on `steady_train` | 2.219 / 865.9 on `steady_train` |
| M2 | `ModifiedLawson(LawsonDP54(), 2)` | 2.953 / 2434.0 on `steady_train` | 2.295 / 2484.0 on `steady_train` | 2.177 / 2496.0 on `steady_train` | 2.799 / 1186.0 on `steady_train` |
| M1 | `ModifiedLawson(LawsonDP54(), 1)` | 2.908 / 2450.0 on `steady_train` | 2.316 / 2484.0 on `steady_train` | 2.113 / 2496.0 on `steady_train` | 2.707 / 1118.0 on `steady_train` |
| M0 | `ModifiedLawson(LawsonDP54(), 0)` | 2.897 / 2443.0 on `steady_train` | 2.041 / 2489.0 on `steady_train` | 2.096 / 2480.0 on `steady_train` | 2.249 / 1030.0 on `steady_train` |
| Ts | `LawsonTsit54()` | 3.619 / 2715.0 on `steady_train` | 2.614 / 2724.0 on `steady_train` | 2.435 / 2721.0 on `steady_train` | 2.455 / 997.3 on `steady_train` |
| V6 | `LawsonVerner(6)` | 4.841 / 3190.0 on `steady_train` | 3.189 / 3203.0 on `steady_train` | 2.981 / 3192.0 on `steady_train` | 2.867 / 1088.0 on `steady_train` |
| Heun | `ETDHeun21()` | 5.489 / 11.56 on `breather` | – on `overtaking` | – on `soliton` | – on `overtaking` |

## Fixed steps and specialist methods

Each row covers only the waves this method can serve. Compare rows with the same coverage.

| Method | Waves | Calls 10⁻³ | Calls 10⁻⁶ | Calls 10⁻⁹ | Seconds 10⁻⁶ | Restriction |
| --- | --- | --- | --- | --- | --- | --- |
| `DingKang43()` | 16 | 1.468 / 2.344 on `viscous_bore` | 1.816 / 3.802 on `disturbed_train` | 3.203 / 7.764 on `disturbed_train` | 1.856 / 4.626 on `disturbed_train` | An estimate that can be blind |
| `OptimizedLawson(LawsonDP54())` | 14 | 3.541 / 2442.0 on `steady_train` | 2.711 / 2465.0 on `steady_train` | 2.61 / 2494.0 on `steady_train` | 2.586 / 921.0 on `steady_train` | Needs a diagonal linear part |
| `LawsonRK4()` | 16 | 2.093 / 410.4 on `steady_train` | 3.141 / 531.0 on `steady_train` | 5.794 / 1465.0 on `steady_train` | 2.439 / 152.3 on `steady_train` | No error estimate |
| `LawsonAdamsBashforth(3)` | 16 | 3.036 / 607.5 on `steady_train` | 7.586 / 1284.0 on `steady_train` | – on `breather` | 6.495 / 429.3 on `steady_train` | No error estimate |
| `LawsonAdamsBashforth(4)` | 16 | 2.831 / 1530.0 on `steady_train` | 3.762 / 1654.0 on `steady_train` | 6.098 / 2140.0 on `steady_train` | 3.314 / 578.6 on `steady_train` | No error estimate |
| `ETDRK4()` | 16 | 1.35 / 2.616 on `breather` | 1.936 / 5.915 on `breather` | 3.433 / 14.45 on `breather` | 1.577 / 3.683 on `disturbed_train` | No error estimate |
| `Krogstad4()` | 16 | 1.357 / 2.737 on `breather` | 1.932 / 6.26 on `breather` | 3.339 / 15.32 on `breather` | 1.591 / 3.833 on `breather` | No error estimate |
| `HochbruckOstermann4()` | 16 | 1.736 / 3.135 on `breather` | 2.503 / 6.338 on `breather` | 4.329 / 14.72 on `breather` | 2.063 / 4.482 on `disturbed_train` | No error estimate |
| `ClassicalRK4()` | 16 | – on `cnoidal` | – on `cnoidal` | – on `cnoidal` | – on `cnoidal` | No error estimate |
| `LawsonDP54() with equal steps` | 16 | 3.244 / 2891.0 on `steady_train` | 2.804 / 2891.0 on `steady_train` | 2.562 / 2891.0 on `steady_train` | 2.242 / 849.4 on `steady_train` | Equal steps |
| `LawsonCashKarp54()` | 10 | 2.929 / 2070.0 on `steady_train` | 2.051 / 1825.0 on `steady_train` | 2.368 / 2152.0 on `steady_train` | 2.032 / 630.7 on `steady_train` | Backward stages on damped waves |
| `LawsonVerner(7)` | 10 | 6.658 / 4932.0 on `steady_train` | 3.456 / 4063.0 on `steady_train` | 2.703 / 3507.0 on `steady_train` | 3.306 / 1340.0 on `steady_train` | Backward stages on damped waves |
| `LawsonVerner(8)` | 10 | 5.766 / 5521.0 on `steady_train` | 3.464 / 5143.0 on `steady_train` | 2.411 / 5193.0 on `steady_train` | 3.287 / 1666.0 on `steady_train` | Backward stages on damped waves |
| `LawsonVerner(9)` | 10 | 7.296 / 4595.0 on `steady_train` | 3.615 / 4433.0 on `steady_train` | 2.525 / 4538.0 on `steady_train` | 3.427 / 1416.0 on `steady_train` | Backward stages on damped waves |
| `ModifiedLawson(LawsonVerner(8), 1)` | 10 | 5.744 / 5569.0 on `steady_train` | 3.478 / 5344.0 on `steady_train` | 2.412 / 5260.0 on `steady_train` | 3.827 / 2042.0 on `steady_train` | Backward stages on damped waves |
| `GeneralizedLawson(LawsonVerner(8), 1)` | 10 | 5.742 / 5390.0 on `steady_train` | 3.48 / 5334.0 on `steady_train` | 2.413 / 5249.0 on `steady_train` | 3.828 / 2053.0 on `steady_train` | Backward stages on damped waves |
| `OptimizedLawson(LawsonVerner(8))` | 8 | 7.179 / 5311.0 on `steady_train` | 4.89 / 5285.0 on `steady_train` | 3.115 / 5241.0 on `steady_train` | 4.755 / 1808.0 on `steady_train` | Needs a diagonal linear part |
| `Relaxation(LawsonDP54())` | 8 | 5.653 / 11750.0 on `steady_train` | 3.546 / 11750.0 on `steady_train` | 2.836 / 4155.0 on `steady_train` | 3.642 / 6892.0 on `steady_train` | Needs a conserved quadratic quantity |
| `LawsonVerner(8) with equal steps` | 10 | 5.562 / 4789.0 on `steady_train` | 3.488 / 5068.0 on `steady_train` | 2.602 / 5364.0 on `steady_train` | 3.066 / 1531.0 on `steady_train` | Equal steps |

## Does refining the carried bore cost extra evaluations?

The initial front is already resolved on 577 points. The second grid doubles the
largest wavenumber. Both columns estimate calls at 10⁻⁶. The fine grid is a
[separate check](time_steppers_carried_bore_1153.csv) outside the ranking.

| Method | 577 points | 1153 points | Fine / coarse |
| --- | --- | --- | --- |
| `GeneralizedLawson(LawsonDP54(), 2)` | 407.7 | 407.7 | 1.0 |
| `LawsonDP54()` | 434.3 | 434.3 | 1.0 |
| `DingKang43()` | 727.3 | 727.3 | 1.0 |
| `Krogstad43()` | 889.2 | 889.2 | 1.0 |
| `ETDRK43()` | 895.7 | 895.7 | 1.0 |

## What happens when we refine the travelling train?

The train travels at unit speed. Doubling the largest wavenumber makes
the fastest linear oscillation eight times as fast. We count nonlinear
calls at relative error 10⁻⁶ against the exact profile at `t = 5`.
This separate check allows five million calls per trial because the
finer grids can exceed the ranking budget. Select a grid for its settings.

![Calls against grid points on logarithmic axes](cnoidal.svg)

| Method | [65 points](time_steppers_cnoidal_65.csv) | [129 points](time_steppers_cnoidal_129.csv) | [257 points](time_steppers_cnoidal_257.csv) |
| --- | --- | --- | --- |
| `ETDRK43()` | 4361 | 4361 | 4361 |
| `Krogstad43()` | 4173 | 4173 | 4173 |
| `LawsonDP54()` | 41720 | 171558 | 690766 |
| `LawsonRK43()` | 11362 | 97756 | 817505 |
| `DingKang43()` | 3489 | 3489 | 3489 |

The key compares the finest grid with the coarsest. Each call itself costs more on a finer grid.

## What changes when the train is disturbed?

The first five harmonics of the travelling train receive a disturbance.
The first receives one tenth of its magnitude. Each successive disturbance
is half as large, with phase j² radians for harmonic j at the first of the
65 points. The negative modes receive the conjugates. The finer grids carry
the same wave, so the methods alone make the rows differ. Only the 65-point
grid enters the ranking.

Each cell gives calls at **10⁻³ / 10⁻⁶ / 10⁻⁹** at time five against the
numerical reference on that grid. The difference compares two reference
integrations. A dash means that a target was unconfirmed.

| Points | Difference | `ETDRK43()` | `Krogstad43()` | `LawsonDP54()` | `LawsonRK43()` | `DingKang43()` | `GeneralizedLawson(LawsonDP54(), 1)` |
| --- | --- | --- | --- | --- | --- | --- | --- |
| [65](time_steppers_disturbed_train.csv) | 3.097e-13 | 13146 / 76519 / 431135 | 12896 / 74969 / 422473 | 42115 / 40316 / 44424 | 8345 / 20401 / 114656 | 10518 / 61213 / 344877 | 41894 / 41846 / 76470 |
| [129](time_steppers_disturbed_train_129.csv) | 1.037e-11 | 13146 / 76519 / 431135 | 12896 / 74969 / 422472 | 168870 / 166794 / 162512 | 75465 / 39775 / 114656 | 10518 / 61213 / 344876 | 167270 / 166075 / 163366 |
| [257](time_steppers_disturbed_train_257.csv) | 2.137e-11 | 13146 / 76519 / 431136 | 12896 / 74969 / 422472 | 681266 / 680996 / 666106 | 915830 / 578994 / 208295 | 10518 / 61213 / 344876 | 679346 / 686894 / 669544 |

## Which pair costs less on the long train?

We follow the exact travelling train on 65 points to time 2048, about 552 periods.
Calls are in millions per 512 time units. The errors compare the final state with
the exact wave before and after the best translation. The last column gives the
largest absolute difference in modes 6 to 32 after alignment at any of the four
endpoints. The [slice data](long_train.csv) also give the range of accepted steps.

| Method | Local tolerance | Calls in successive slices | Total | Final error | After translation | Modes 6 to 32 |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| `ETDRK43()` | 0.0001 | 0.315 / 0.315 / 0.315 / 0.315 | 1.26 | 0.1285 | 0.0002833 | 5.71e-9 |
| `ETDRK43()` | 1.0e-5 | 0.575 / 0.632 / 0.63 / 0.63 | 2.47 | 0.005124 | 1.025e-5 | 6.807e-7 |
| `ETDRK43()` | 1.0e-6 | 1.01 / 1.01 / 1.01 / 1.01 | 4.04 | 0.0003744 | 8.023e-7 | 3.107e-10 |
| `Krogstad43()` | 0.0001 | 0.344 / 0.443 / 1.69 / 3.45 | 5.93 | 0.05411 | 7.825e-5 | 1.292e-5 |
| `Krogstad43()` | 1.0e-5 | 0.63 / 0.677 / 0.678 / 0.687 | 2.67 | 0.005105 | 1.057e-5 | 6.987e-7 |
| `Krogstad43()` | 1.0e-6 | 1.54 / 3.3 / 3.92 / 5.77 | 14.5 | 7.898e-5 | 3.191e-7 | 1.542e-7 |
| `DingKang43()` | 0.0001 | 0.225 / 0.238 / 0.238 / 0.238 | 0.94 | 0.2241 | 0.000445 | 2.88e-8 |
| `DingKang43()` | 1.0e-5 | 0.372 / 0.372 / 0.372 / 0.372 | 1.49 | 0.01812 | 3.962e-5 | 6.818e-9 |
| `DingKang43()` | 1.0e-6 | 0.662 / 0.721 / 0.727 / 0.727 | 2.84 | 0.0008464 | 6.683e-5 | 3.368e-5 |
| `LawsonDP54()` | 1.0e-6 | 6.09 / 11.8 / 18.8 / 21.9 | 58.6 | 0.004503 | 0.004503 | 0.001926 |

At the same local tolerance, `Krogstad43()` takes 1.08 to 4.7 times as many calls as `ETDRK43()`.
Translation removes the contribution of a uniform phase shift to the final error.

## How the order changes when one wave is left out

Read from smallest to largest worst ratio. Only candidates reaching every retained wave appear.

| Omitted wave | Calls 10⁻³ | Calls 10⁻⁶ | Calls 10⁻⁹ | Seconds 10⁻⁶ |
| --- | --- | --- | --- | --- |
| None | ETD K Heun RK BS M2 M0 G2 M1 G1 DP Ts V6 | K ETD RK BS G2 G1 DP M2 M1 M0 Ts V6 | K ETD RK DP M0 G1 G2 M1 M2 Ts V6 | K ETD RK BS DP Ts M0 G1 V6 M1 G2 M2 |
| soliton | ETD K Heun RK BS M2 M0 G2 M1 G1 DP Ts V6 | K ETD RK BS G2 G1 DP M2 M1 M0 Ts V6 | K ETD RK DP M0 G1 G2 M1 M2 Ts V6 | K ETD RK BS DP Ts M0 G1 V6 M1 G2 M2 |
| bound_state | ETD K Heun RK BS M2 M0 G2 M1 G1 DP Ts V6 | K ETD RK BS G2 G1 DP M2 M1 M0 Ts V6 | K ETD RK DP M0 G1 G2 M1 M2 Ts V6 | K ETD RK BS DP Ts M0 G1 V6 M1 G2 M2 |
| breather | ETD K Heun RK BS M2 M0 G2 M1 G1 DP Ts V6 | K ETD RK BS G2 G1 DP M2 M1 M0 Ts V6 | K ETD RK DP M0 G1 G2 M1 M2 Ts V6 | K ETD RK BS DP Ts M0 G1 V6 M1 G2 M2 |
| turbulence | ETD K Heun RK BS M2 M0 G2 M1 G1 DP Ts V6 | K ETD RK BS G2 G1 DP M2 M1 M0 Ts V6 | K ETD RK DP M0 G1 G2 M1 M2 Ts V6 | K ETD RK BS DP Ts M0 G1 V6 M1 G2 M2 |
| damped_turbulence | ETD K Heun RK BS M2 M0 G2 M1 G1 DP Ts V6 | K ETD RK BS G2 G1 DP M2 M1 M0 Ts V6 | K ETD RK DP M0 G1 G2 M1 M2 Ts V6 | K ETD RK BS DP Ts M0 G1 V6 M1 G2 M2 |
| focusing_sea | ETD K Heun RK BS M2 M0 G2 M1 G1 DP Ts V6 | K ETD RK BS G2 G1 DP M2 M1 M0 Ts V6 | K ETD RK DP M0 G1 G2 M1 M2 Ts V6 | K ETD RK BS DP Ts M0 G1 V6 M1 G2 M2 |
| defocusing_sea | ETD K Heun RK BS M2 M0 G2 M1 G1 DP Ts V6 | K ETD RK BS G2 G1 DP M2 M1 M0 Ts V6 | K ETD RK DP M0 G1 G2 M1 M2 Ts V6 | K ETD RK BS DP Ts M0 G1 V6 M1 G2 M2 |
| cnoidal | ETD K Heun RK BS M2 M0 G2 M1 G1 DP Ts V6 | K ETD RK BS G2 G1 DP M2 M1 M0 Ts V6 | K ETD RK DP M0 G1 G2 M1 M2 Ts V6 | K ETD RK BS DP Ts M0 G1 V6 M1 G2 M2 |
| disturbed_train | ETD K Heun RK BS M2 M0 G2 M1 G1 DP Ts V6 | ETD K RK BS G2 G1 DP M2 M1 M0 Ts V6 | ETD K RK DP M0 G1 G2 M1 M2 Ts V6 | ETD K RK BS DP Ts M0 G1 V6 M1 G2 M2 |
| steady_train | ETD K BS Heun RK DP M0 G2 M1 G1 M2 Ts V6 | K ETD G1 M1 G2 DP M2 M0 Ts RK V6 BS | G2 G1 M0 Ts K ETD DP V6 M1 M2 RK | K ETD RK DP Ts M0 G1 V6 M1 G2 M2 BS |
| overtaking | ETD K Heun RK BS M2 M0 G2 M1 G1 DP Ts V6 | K ETD Heun RK BS G2 G1 DP M2 M1 M0 Ts V6 | K ETD RK DP M0 G1 G2 M1 M2 Ts V6 | K ETD Heun RK BS DP Ts M0 G1 V6 M1 G2 M2 |
| serre_solitary | ETD K Heun RK BS M2 M0 G2 M1 G1 DP Ts V6 | K ETD RK BS G2 G1 DP M2 M1 M0 Ts V6 | K ETD RK DP M0 G1 G2 M1 M2 Ts V6 | K ETD RK BS DP Ts M0 G1 V6 M1 G2 M2 |
| serre_cnoidal | ETD K Heun RK BS M2 M0 G2 M1 G1 DP Ts V6 | K ETD RK BS G2 G1 DP M2 M1 M0 Ts V6 | K ETD RK DP M0 G1 G2 M1 M2 Ts V6 | K ETD RK BS DP Ts M0 G1 V6 M1 G2 M2 |
| viscous_bore | ETD K Heun RK BS M2 M0 G2 M1 G1 DP Ts V6 | K ETD RK BS G2 G1 DP M2 M1 M0 Ts V6 | K ETD RK DP M0 G1 G2 M1 M2 Ts V6 | K ETD RK BS DP Ts M0 G1 V6 M1 G2 M2 |
| carried_bore | ETD K Heun RK BS M2 M0 G2 M1 G1 DP Ts V6 | K ETD RK BS G2 G1 DP M2 M1 M0 Ts V6 | K ETD RK DP M0 G1 G2 M1 M2 Ts V6 | K ETD RK BS DP Ts M0 G1 V6 M1 G2 M2 |
| falling_film | ETD K Heun RK BS M2 M0 G2 M1 G1 DP Ts V6 | K ETD RK BS G2 G1 DP M2 M1 M0 Ts V6 | K ETD RK DP M0 G1 G2 M1 M2 Ts V6 | K ETD RK BS DP Ts M0 G1 V6 M1 G2 M2 |

## Cost in evaluations at 10⁻⁶

| Wave | Lowest | K | ETD | RK | BS | G2 | G1 | DP | M2 | M1 | M0 | Ts | V6 | Heun |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| soliton | 610.7 | 1252.0 | 1211.0 | 1760.0 | 5747.0 | 612.5 | 615.7 | 751.3 | 610.7 | 612.0 | 636.7 | 793.1 | 924.9 | 28930.0 |
| bound_state | 742.7 | 1065.0 | 1079.0 | 1558.0 | 7975.0 | 753.9 | 751.3 | 925.8 | 752.5 | 755.5 | 779.4 | 926.0 | 1052.0 | 39790.0 |
| breather | 615.8 | 2188.0 | 2126.0 | 2886.0 | 8311.0 | 637.3 | 620.9 | 851.1 | 615.8 | 626.2 | 645.8 | 1023.0 | 1049.0 | 93870.0 |
| turbulence | 243.0 | 948.1 | 944.5 | 380.7 | 698.4 | 250.4 | 250.4 | 250.4 | 250.4 | 250.4 | 250.4 | 296.8 | 357.5 | 11310.0 |
| damped_turbulence | 217.7 | 847.4 | 843.9 | 357.2 | 588.0 | 229.9 | 229.9 | 229.9 | 229.9 | 229.9 | 229.9 | 266.7 | 319.1 | 10110.0 |
| focusing_sea | 902.6 | 1770.0 | 1791.0 | 4263.0 | 12410.0 | 902.6 | 945.5 | 1721.0 | 1313.0 | 1314.0 | 1154.0 | 2028.0 | 2476.0 | 45290.0 |
| defocusing_sea | 746.7 | 1930.0 | 1943.0 | 4398.0 | 6698.0 | 746.7 | 777.2 | 1642.0 | 1349.0 | 1349.0 | 1023.0 | 2110.0 | 2652.0 | 52010.0 |
| cnoidal | 3335.0 | 4173.0 | 4361.0 | 11360.0 | 22450.0 | 41550.0 | 41260.0 | 41720.0 | 41770.0 | 41450.0 | 41960.0 | 46010.0 | 53890.0 | 85400.0 |
| disturbed_train | 16100.0 | 74970.0 | 76520.0 | 20400.0 | 34930.0 | 40280.0 | 41850.0 | 40320.0 | 40210.0 | 39940.0 | 40260.0 | 45200.0 | 53370.0 | 1.314e6 |
| steady_train | 17.0 | 26.0 | 26.0 | 11720.0 | 21040.0 | 41360.0 | 41640.0 | 41920.0 | 42230.0 | 42230.0 | 42320.0 | 46320.0 | 54450.0 | 17.0 |
| overtaking | 5504.0 | 6871.0 | 6898.0 | 9835.0 | 37180.0 | 5887.0 | 6046.0 | 6323.0 | 5953.0 | 5862.0 | 6196.0 | 6904.0 | 7840.0 | – |
| serre_solitary | 157.9 | 223.7 | 256.2 | 253.5 | 443.9 | 170.0 | 170.0 | 170.0 | 170.0 | 170.0 | 170.0 | 187.8 | 222.4 | 3654.0 |
| serre_cnoidal | 125.2 | 275.8 | 266.5 | 246.2 | 373.3 | 140.8 | 140.8 | 140.8 | 140.8 | 140.8 | 140.8 | 161.0 | 194.8 | 4471.0 |
| viscous_bore | 93.78 | 222.1 | 259.0 | 319.6 | 377.5 | 134.2 | 107.9 | 106.5 | 138.3 | 151.7 | 147.8 | 93.78 | 159.5 | 1923.0 |
| carried_bore | 261.9 | 889.2 | 895.7 | 892.7 | 1479.0 | 407.7 | 369.3 | 434.3 | 374.6 | 388.1 | 414.4 | 395.5 | 428.8 | 7505.0 |
| falling_film | 939.0 | 1622.0 | 1714.0 | 13610.0 | 29950.0 | 1809.0 | 939.0 | 3605.0 | 7825.0 | 7922.0 | 1322.0 | 5924.0 | 9461.0 | 42840.0 |

## Cost in seconds at 10⁻⁶

| Wave | Lowest | K | ETD | RK | BS | G2 | G1 | DP | M2 | M1 | M0 | Ts | V6 | Heun |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| soliton | 0.003485 | 0.007591 | 0.007033 | 0.009911 | 0.03624 | 0.004472 | 0.004223 | 0.004269 | 0.004593 | 0.004407 | 0.004237 | 0.004401 | 0.005182 | 0.201 |
| bound_state | 0.009854 | 0.01583 | 0.01587 | 0.01895 | 0.1035 | 0.01416 | 0.01316 | 0.01209 | 0.01432 | 0.01381 | 0.01281 | 0.01225 | 0.01349 | 0.5559 |
| breather | 0.0006536 | 0.001817 | 0.001755 | 0.002223 | 0.007134 | 0.0007686 | 0.0007098 | 0.0006982 | 0.0007643 | 0.0007313 | 0.0006568 | 0.0008629 | 0.0008433 | 0.08619 |
| turbulence | 0.002405 | 0.01193 | 0.01164 | 0.004713 | 0.009578 | 0.004208 | 0.003928 | 0.003193 | 0.004347 | 0.004175 | 0.003893 | 0.003742 | 0.004273 | 0.1594 |
| damped_turbulence | 0.002271 | 0.01074 | 0.01049 | 0.004325 | 0.008081 | 0.004117 | 0.003767 | 0.00297 | 0.004112 | 0.003941 | 0.003697 | 0.003399 | 0.003864 | 0.1426 |
| focusing_sea | 0.006263 | 0.01151 | 0.0111 | 0.02469 | 0.07541 | 0.008508 | 0.007934 | 0.01023 | 0.01065 | 0.01001 | 0.008473 | 0.01225 | 0.01431 | 0.3152 |
| defocusing_sea | 0.006314 | 0.01171 | 0.01179 | 0.02393 | 0.04065 | 0.006417 | 0.006314 | 0.009092 | 0.01045 | 0.01024 | 0.007326 | 0.01181 | 0.01406 | 0.3526 |
| cnoidal | 0.002177 | 0.003406 | 0.003541 | 0.008785 | 0.02005 | 0.04356 | 0.04035 | 0.03282 | 0.04419 | 0.04136 | 0.03814 | 0.03603 | 0.04058 | 0.08461 |
| disturbed_train | 0.01057 | 0.05927 | 0.06012 | 0.01565 | 0.03203 | 0.04177 | 0.04201 | 0.03158 | 0.04306 | 0.0401 | 0.03761 | 0.03516 | 0.03965 | 1.262 |
| steady_train | 3.762e-5 | 9.818e-5 | 9.57e-5 | 0.008991 | 0.01886 | 0.04213 | 0.04082 | 0.03257 | 0.04463 | 0.04206 | 0.03876 | 0.03752 | 0.04093 | 3.762e-5 |
| overtaking | 0.0285 | 0.04152 | 0.04129 | 0.05437 | 0.2298 | 0.04139 | 0.03988 | 0.03567 | 0.04255 | 0.03967 | 0.03974 | 0.03842 | 0.04316 | – |
| serre_solitary | 0.02744 | 0.04025 | 0.0454 | 0.04461 | 0.07877 | 0.0314 | 0.03166 | 0.03023 | 0.03182 | 0.03098 | 0.03052 | 0.03293 | 0.03725 | 0.6114 |
| serre_cnoidal | 0.004003 | 0.01009 | 0.008581 | 0.007823 | 0.01197 | 0.004722 | 0.004664 | 0.005296 | 0.004612 | 0.004625 | 0.004548 | 0.005225 | 0.006285 | 0.1451 |
| viscous_bore | 0.0006883 | 0.001546 | 0.001723 | 0.001875 | 0.002515 | 0.001358 | 0.001114 | 0.0007723 | 0.001331 | 0.001384 | 0.001245 | 0.0006883 | 0.001027 | 0.01427 |
| carried_bore | 0.001391 | 0.005468 | 0.005474 | 0.004937 | 0.009379 | 0.003507 | 0.003059 | 0.002503 | 0.003331 | 0.003278 | 0.003259 | 0.002299 | 0.002359 | 0.05352 |
| falling_film | 0.002866 | 0.00407 | 0.004207 | 0.03053 | 0.07286 | 0.006574 | 0.002866 | 0.008282 | 0.02291 | 0.02204 | 0.003814 | 0.01359 | 0.02078 | 0.1129 |

## Other methods at 10⁻⁶, in evaluations

| Method | soliton | bound_state | breather | turbulence | damped_turbulence | focusing_sea | defocusing_sea | cnoidal | disturbed_train | steady_train | overtaking | serre_solitary | serre_cnoidal | viscous_bore | carried_bore | falling_film |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `DingKang43()` | 970.9 | 962.6 | 1723.0 | 762.0 | 678.0 | 1440.0 | 1560.0 | 3489.0 | 61210.0 | 23.0 | 5504.0 | 210.0 | 213.8 | 201.8 | 727.3 | 1276.0 |
| `OptimizedLawson(LawsonDP54())` | 659.7 | 772.2 | 742.8 | 256.9 | 231.4 | 1656.0 | 1656.0 | 41920.0 | 40190.0 | 41900.0 | 6323.0 |  |  | 106.5 | 434.3 | 3605.0 |
| `LawsonRK4()` | 1402.0 | 2431.0 | 5592.0 | 307.6 | 281.6 | 3473.0 | 3755.0 | 9020.0 | 16100.0 | 9027.0 | 8649.0 | 195.3 | 199.1 | 261.7 | 402.9 | 7606.0 |
| `LawsonAdamsBashforth(3)` | 3598.0 | 8137.0 | 16720.0 | 651.1 | 609.0 | 6189.0 | 7217.0 | 22440.0 | 37310.0 | 21820.0 | 31450.0 | 622.0 | 570.0 | 489.8 | 577.9 | 14850.0 |
| `LawsonAdamsBashforth(4)` | 1149.0 | 2318.0 | 4462.0 | 403.2 | 370.5 | 2985.0 | 3340.0 | 28310.0 | 28440.0 | 28120.0 | 7973.0 | 293.6 | 276.8 | 268.0 | 261.9 | 9249.0 |
| `ETDRK4()` | 963.5 | 1705.0 | 3643.0 | 750.4 | 670.4 | 1736.0 | 1540.0 | 3485.0 | 61200.0 | 32.0 | 5825.0 | 199.0 | 205.3 | 176.6 | 404.8 | 1420.0 |
| `Krogstad4()` | 997.0 | 1764.0 | 3855.0 | 753.2 | 673.2 | 1842.0 | 1536.0 | 3335.0 | 59960.0 | 32.0 | 5795.0 | 170.0 | 211.7 | 179.0 | 401.9 | 1471.0 |
| `HochbruckOstermann4()` | 1118.0 | 2313.0 | 3903.0 | 944.0 | 844.1 | 2628.0 | 1947.0 | 4341.0 | 72660.0 | 40.0 | 7496.0 | 274.2 | 278.2 | 246.3 | 497.6 | 2056.0 |
| `ClassicalRK4()` | 3252.0 | 3252.0 | 7771.0 | 5314.0 | 4625.0 | 1369.0 | 2643.0 | – | 1.321e6 | – | 52020.0 | 542.4 | 551.7 | 32770.0 | 32770.0 | 65540.0 |
| `LawsonDP54() with equal steps` | 742.9 | 1693.0 | 2589.0 | 243.0 | 217.7 | 1734.0 | 1765.0 | 49150.0 | 49150.0 | 49150.0 | 6526.0 | 157.9 | 125.2 | 216.7 | 413.9 | 4757.0 |
| `LawsonCashKarp54()` | 617.3 | 742.7 | 868.4 | 260.1 |  |  |  | 31680.0 | 26020.0 | 31030.0 | 6801.0 | 169.6 | 135.4 |  |  |  |
| `LawsonVerner(7)` | 1073.0 | 1364.0 | 1179.0 | 414.0 |  |  |  | 84050.0 | 65290.0 | 69080.0 | 9573.0 | 231.7 | 209.1 |  |  |  |
| `LawsonVerner(8)` | 1090.0 | 1361.0 | 1531.0 | 392.6 |  |  |  | 88720.0 | 86190.0 | 87440.0 | 9113.0 | 188.6 | 187.0 |  |  |  |
| `LawsonVerner(9)` | 1029.0 | 1357.0 | 1824.0 | 445.2 |  |  |  | 74960.0 | 64430.0 | 75360.0 | 12030.0 | 213.1 | 198.0 |  |  |  |
| `ModifiedLawson(LawsonVerner(8), 1)` | 1094.0 | 1361.0 | 1540.0 | 392.6 |  |  |  | 90700.0 | 85380.0 | 90860.0 | 9139.0 | 188.6 | 187.0 |  |  |  |
| `GeneralizedLawson(LawsonVerner(8), 1)` | 1094.0 | 1361.0 | 1540.0 | 392.6 |  |  |  | 91220.0 | 85890.0 | 90680.0 | 9139.0 | 188.6 | 187.0 |  |  |  |
| `OptimizedLawson(LawsonVerner(8))` | 1063.0 | 1354.0 | 1838.0 | 396.5 |  |  |  | 91780.0 | 88020.0 | 89850.0 | 9113.0 |  |  |  |  |  |
| `Relaxation(LawsonDP54())` | 772.9 | 914.0 | 853.4 | 305.6 |  |  |  | 44110.0 | 43690.0 | 199700.0 | 7389.0 |  |  |  |  |  |
| `LawsonVerner(8) with equal steps` | 941.5 | 2406.0 | 2748.0 | 358.9 |  |  |  | 86390.0 | 86260.0 | 86160.0 | 8760.0 | 158.7 | 149.4 |  |  |  |

## Reference solutions

The two integrations differ by the relative distances below. Agreement gives no error bound.

On the film a 385-point calculation at time 30 agrees with the retained
coefficients on 193 points to 8.14·10⁻¹². The extra modes have relative
norm 2.19·10⁻⁹. The 10⁻⁹ ranking concerns the time error on each fixed grid.

| Wave | Points | Difference | Distance to exact solution |
| --- | --- | --- | --- |
| [soliton](time_steppers_soliton.csv) | 511 | 1.032e-12 | 1.595e-14 |
| [bound_state](time_steppers_bound_state.csv) | 1023 | 3.133e-12 | 5.282e-13 |
| [breather](time_steppers_breather.csv) | 63 | 3.756e-12 | 1.275e-12 |
| [turbulence](time_steppers_turbulence.csv) | 1023 | 5.201e-12 | – |
| [damped_turbulence](time_steppers_damped_turbulence.csv) | 1023 | 3.284e-13 | – |
| [focusing_sea](time_steppers_focusing_sea.csv) | 511 | 1.239e-12 | – |
| [defocusing_sea](time_steppers_defocusing_sea.csv) | 511 | 5.182e-12 | – |
| [cnoidal](time_steppers_cnoidal.csv) | 65 | 5.673e-10 | 1.213e-13 |
| [disturbed_train](time_steppers_disturbed_train.csv) | 65 | 3.097e-13 | – |
| [steady_train](time_steppers_steady_train.csv) | 65 | 5.039e-10 | 1.635e-14 |
| [overtaking](time_steppers_overtaking.csv) | 513 | 3.433e-12 | 9.422e-13 |
| [serre_solitary](time_steppers_serre_solitary.csv) | 341 | 2.741e-12 | 6.212e-15 |
| [serre_cnoidal](time_steppers_serre_cnoidal.csv) | 65 | 2.22e-12 | 2.407e-14 |
| [viscous_bore](time_steppers_viscous_bore.csv) | 577 | 4.681e-14 | 3.267e-14 |
| [carried_bore](time_steppers_carried_bore.csv) | 577 | 3.327e-13 | 5.554e-15 |
| [falling_film](time_steppers_falling_film.csv) | 193 | 2.507e-12 | – |
