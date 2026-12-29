<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Choose a reference

Separate time error on a fixed grid from the error of the full numerical wave, as emphasized in the verification methodology of [Roache1997](@cite), p. 123. Call `r = reference(w)` once per wave and give the same `target=r.state` to every comparison. To include spatial error, pass `target=exact_solution(w, w.duration)` where a formula exists.

## Read both checks

[trust](@example)

The second run is compared with the first. The first is compared with the sampled formula in the last column. Both are relative errors. A dash marks a wave without a formula. The table covers the ranked grids.

[checks](@table)

The two paths share a spatial equation. Close agreement alone cannot bound their common bias. See [integration recipes](@manual:trust) for the two integrations and [error bounds](@manual:evidence) for what their agreement can prove.

For undamped waves use `LawsonVerner(9)` and `LawsonVerner(7)`, combining the integrating factor of [Lawson1967](@cite) with the embedded high-order pairs of [Verner1978](@cite). With damping use `LawsonVerner(6)` and `LawsonTsit54()` ([Tsitouras2011](@cite)) except for the film below. Use relative tolerances `50eps` and `5000eps`. For each field multiply by its largest initial coefficient modulus for the absolute tolerance. For the disturbed train use `50eps` twice. On 257 points tightening just the second run reduces the discrepancy from [loose](@number) to [tight](@number).

The independent tests of [probes](@manual) differentiate the profiles with centred differences of order j, using `(p+20)(j+1)` bits for a step `2^(−p−10)` at p bits. The third integrations still share the spatial equation. For the film the largest decay rate is 1260, so `h|λ| = 3.78` at the edge. Exact linear decay does not establish accuracy of the flux.

## Recheck the evidence

The twelve formulas were checked at ten space and time pairs apiece with 60 decimal digits. Each of the six numerical targets was also checked by a third integration. See [probes](@manual) for the methods and discrepancies. Run `python3 docs/checks/profiles.py` with mpmath and `julia --project=comparisons docs/checks/targets.jl` from the library folder to repeat these checks. Neither command changes the saved comparisons.

## Interpret the norm

The function [`relative_error`](@ref) divides the norm of the difference by the norm of the second argument. The larger error counts for two fields. A zero reference gives zero for a zero answer and infinity otherwise.

Compare the complex state at the specified time. A small last error says little about earlier compression or drift. Test [the motion between samples](https://waterwavelab.org/docs/WaterWaveTestSuite/motion.html) and [`conserved_quantities`](@ref) separately. For the water waves use `energy` for a period per unit width and `mean_energy` for the spatial mean.

## Check the grid

Follow the [refinement tests](https://waterwavelab.org/docs/WaterWaveTestSuite/refine.html) with a common physical origin and period. Compare common modes and report the omitted tail independently. For isolated waves also enlarge the box. A small difference on the retained band can coexist with large unresolved harmonics.

## How accurate is the film reference?

On 193 points for the initial condition of [Kassam2005](@cite), p. 1222, Eq. (3.3), taking 10,000 equal steps of `Krogstad4()` ([Krogstad2005](@cite)) and `HochbruckOstermann4()` ([Hochbruck2005](@cite); [Hochbruck2010](@cite)) gave a relative difference of 2.51 × 10⁻¹². Doubling the step count for `Krogstad4()` changed the result by 5.72 × 10⁻¹². On 385 points the common coefficients differed by 8.14 × 10⁻¹² and the extra modes had relative norm 2.19 × 10⁻⁹. The target 10⁻⁹ measures time integration on the original grid.
