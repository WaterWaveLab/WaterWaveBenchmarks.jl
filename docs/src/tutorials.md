<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorials

Four hands-on tutorials walk from hand-checkable predictions through controlled breakdowns to verified solver benchmarks in closed basins, shallow-water bores, multi-precision run-up, geometric time reversal and fifty-digit reference atlases.

Every tutorial runs in a single Julia session when its code blocks are pasted in order, or standalone with `make tutorials` (`docs/examples/tut_*.jl`), and mirrors [the tutorials chapter of the manual](@manual:tutorials) line for line. Start Julia with `julia --project=@WaterWaveLab` (after the [installation setup](index.md)) or `julia --project=.` inside the WaterWaveBenchmarks folder.

- [Tutorial 1: Verify a closed-basin potential-flow solver](tutorial-basin.md) checks the exact 45° V-shaped basin modes of [Lamb1916](@cite), §258, pp. 435 to 436, and compares a wall-enforced Trefftz Dirichlet–Neumann solver ([Kita1995](@cite), §1, p. 3) against a leaking shortcut with [`compare_solvers`](@ref) and [`cost_at`](@ref).
- [Tutorial 2: Compare finite-volume schemes on bores and moving shorelines](tutorial-shallow.md) contrasts first-order Rusanov and second-order hydrostatic MUSCL–Hancock ([Toro2009](@cite), §14.4; [Audusse2004](@cite), §2) across the wet-bed dam-break of [Stoker1957](@cite), §10.8, and the parabolic canal of [Thacker1981](@cite), pp. 503 to 504, using [`compare_solvers`](@ref), [`score_methods`](@ref) and [`leave_one_out`](@ref).
- [Tutorial 3: Probe multi-precision run-up, dispersive ceilings and steep beds](tutorial-runup-isgn.md) tests power-law bay run-up ([Carrier1958](@cite); [Rybkin2014](@cite)) across three precisions, the smooth-crest ceiling of `:isgn_solitary` ([Clamond2015c](@cite)) and steep-bed `:msv_steady_flow` conservation ([Dutykh2013](@cite); [Clamond2024](@cite)).
- [Tutorial 4: Check time-reversal symmetry and fifty-digit reference atlases](tutorial-atlas-reversal.md) runs [`time_reversal_benchmark`](@ref) on `R`-reversible implicit midpoint ([Hairer2002](@cite), §V.1) versus classical `RK4` ([Hairer1993a](@cite), §II.1) and validates fifty-digit CSV and Markdown exports from [`reference_atlas`](@ref).
