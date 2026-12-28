# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBenchmarks, WaterWaveBase
struct ReversibleOscillator
    ω::Float64
    dt::Float64
end
function WaterWaveBase.evolve!(s::Vector{Float64},
                               m::ReversibleOscillator, T::Real)
    n = max(1, round(Int, T / m.dt))
    h = T / n
    a = (m.ω * h / 2)^2
    c1, c2 = (1 - a) / (1 + a), (m.ω * h) / (1 + a)
    for _ in 1:n
        q, p = s[1], s[2]
        s[1], s[2] = c1 * q + c2 * p, -c2 * q + c1 * p
    end
    return s
end
WaterWaveBase.reverse_flow!(s::Vector{Float64}, ::ReversibleOscillator) =
    (s[2] = -s[2]; s)
WaterWaveBase.energy(::ReversibleOscillator, s::Vector{Float64}) =
    (s[1]^2 + s[2]^2) / 2
tr_tbl = time_reversal_benchmark(ReversibleOscillator(2.0, 0.05), [1.0, 0.0];
                                 durations = [1.0, 5.0, 10.0], repeats = 0)
@assert all(r -> r.return_error < 1e-13 && r.energy_drift < 1e-13, tr_tbl)
println("Max return error: ", round(maximum(r.return_error for r in tr_tbl);
        sigdigits = 2))
