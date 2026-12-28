# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Run with julia --project=comparisons docs/checks/targets.jl.
using WaterWaveBenchmarks, WaveTimeSteppers

function check_target(name)
    w = wave(name)
    r = reference(w)
    v = wave(name)
    method = name in (:turbulence, :damped_turbulence, :disturbed_train) ?
             LawsonDP54() : GeneralizedLawson(LawsonDP54(), 1)
    u = copy(v.initial)
    evolve!(u, v.problem, v.duration; method, rtol = 1e-10)
    println((; name, method, reference_calls = w.evaluations[], extra_calls = v.evaluations[],
             difference = r.difference, third_difference = relative_error(u, r.state)))
end

for name in wave_names()
    isnothing(wave(name).profile) && check_target(name)
end

