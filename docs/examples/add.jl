# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBenchmarks, WaveTimeSteppers, FFTW
n, L, a, k0 = 33, 2π, 0.5, 2.0
x, k = (0:n-1) .* (L/n), fftfreq(n, n) .* (2π/L)
profile(x, t) = a * cis(k0*x - (k0^2/2 - a^2)*t)
problem = SemilinearProblem(DiagonalLinear(-0.5im .* k.^2)) do rate, u, t
    ψ = bfft(u)
    rate .= fft(@. im * abs2(ψ) * ψ) ./ n
end
conserved(u) = (action = sum(abs2, u), momentum = sum(k .* abs2.(u)))
w = BenchmarkWave(; name = :carrier, problem, duration = 2.0, x, k,
                  initial = fft(profile.(x, 0.0)) ./ n, profile, conserved)
q = conserved_quantities(w, w.initial)
@assert q.action ≈ a^2 && q.momentum ≈ k0*a^2
r = reference(w)
@assert r.distance_to_exact < 1e-10
t = compare(w, LawsonDP54(); target = r.state, settings = [1e-6], repeats = 0)
@assert isempty(only(t).failure)
println("The carrier passes the initial, integral and phase checks.")
