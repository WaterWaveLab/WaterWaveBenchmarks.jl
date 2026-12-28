# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBenchmarks, WaveTimeSteppers, FFTW

n, L, A, k0 = 65, 2π, 0.5, 2.0
x, k = (0:n-1) .* (L / n), fftfreq(n, n) .* (2π / L)
profile(x, t) = A * cis(k0 * x - (k0^2 / 2 - A^2) * t)
problem = SemilinearProblem(DiagonalLinear(-0.5im .* k .^ 2)) do rate, u, t
    ψ = bfft(u)
    rate .= fft(@. im * abs2(ψ) * ψ) ./ n
end
custom = BenchmarkWave(; name = :nls_plane, problem,
    initial = fft(profile.(x, 0.0)) ./ n, duration = 5.0, x, k, profile)
table = compare(custom, ETDRK43(), LawsonDP54(); repeats = 0)
costs = cost_at(table, 1e-6)
@assert all(row -> !ismissing(row[3]) && row.smallest_error < 1e-6, costs)
println("Both methods reached the target.")
