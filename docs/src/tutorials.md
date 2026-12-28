<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorials

Four hands-on tutorials walk from hand-checkable predictions through controlled breakdowns to verified solver benchmarks in closed basins, shallow-water bores, multi-precision run-up, geometric time reversal and fifty-digit reference atlases.

Every tutorial runs in a single Julia session when its code blocks are pasted in order, or standalone with `make tutorials` (`docs/examples/tut_*.jl`), and mirrors [the tutorials chapter of the manual](@manual:tutorials) line for line. Start Julia with `julia --project=@WaterWaveLab` (after the [installation setup](index.md)) or `julia --project=.` inside the WaterWaveBenchmarks folder.

- [Tutorial 1: Verify a closed-basin potential-flow solver](tutorial-basin.md) checks Lamb's 45° V-shaped basin modes and compares a wall-enforced Trefftz Dirichlet–Neumann solver against a leaking shortcut with [`compare_solvers`](@ref) and [`cost_at`](@ref).
- [Tutorial 2: Compare finite-volume schemes on bores and moving shorelines](tutorial-shallow.md) contrasts first-order Rusanov and second-order hydrostatic MUSCL–Hancock across Stoker's wet-bed dam-break and Thacker's parabolic canal using [`compare_solvers`](@ref), [`score_methods`](@ref) and [`leave_one_out`](@ref).
- [Tutorial 3: Probe multi-precision run-up, dispersive ceilings and steep beds](tutorial-runup-isgn.md) tests Carrier–Greenspan bay run-up across three precisions, the smooth-crest ceiling of `:isgn_solitary` and steep-bed `:msv_steady_flow` conservation.
- [Tutorial 4: Check time-reversal symmetry and fifty-digit reference atlases](tutorial-atlas-reversal.md) runs [`time_reversal_benchmark`](@ref) on implicit midpoint versus `RK4` and validates fifty-digit CSV and Markdown exports from [`reference_atlas`](@ref).
