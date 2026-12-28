# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBenchmarks, WaveTimeSteppers
include(joinpath(pkgdir(WaterWaveBenchmarks),
                 "comparisons", "methods.jl"))
runs = read_runs(:soliton)
prices = cost_at(runs, 1e-6)
@assert all(r -> r.reference == first(runs).reference, runs)
println("Trials: ", length(runs))
println("Methods with a price: ", count(r -> !ismissing(r[3]), prices))
