# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBenchmarks, FFTW
bbm_case = benchmark(:bbm_solitary; L = 50.0)
function bbm_solver(case, N; fd2 = false)
    p = case.parameters
    L, dx = 2 * p.L, 2 * p.L / N
    xs = [-p.L + j * dx for j in 0:N-1]
    η = [evaluate(case, xi, 0.0).η for xi in xs]
    k = fftfreq(N, N) .* (2π / L)
    θ = 2π .* (0:N-1) ./ N
    d1 = fd2 ? im .* sin.(θ) ./ dx : im .* k
    d2 = fd2 ? (2 .* cos.(θ) .- 2) ./ dx^2 : -(k .^ 2)
    fac = @. -d1 / (1 - (p.d^2 / 6) * d2)
    rhs(u) = begin
        u_hat = fft(u)
        real.(ifft(fac .* (p.c0 .* u_hat .+ (3p.c0 / 4p.d) .* fft(u .^ 2))))
    end
    nsteps = max(40, N)
    dt = 2.0 / nsteps
    for _ in 1:nsteps
        k1 = rhs(η)
        k2 = rhs(η .+ (dt / 2) .* k1)
        k3 = rhs(η .+ (dt / 2) .* k2)
        k4 = rhs(η .+ dt .* k3)
        η .+= (dt / 6) .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
    end
    ref = [evaluate(case, xi, 2.0).η for xi in xs]
    return (; error = relative_error(η, ref), cost = Float64(4 * nsteps * N))
end
solver_tbl = compare_solvers(bbm_case,
    "spectral" => (c, N) -> bbm_solver(c, N; fd2 = false),
    "fd2" => (c, N) -> bbm_solver(c, N; fd2 = true);
    settings = [32, 64, 128, 256, 512, 1024], repeats = 0)
for row in cost_at(solver_tbl, 1e-3; cost = :cost)
    println(rpad(row.method, 10), "work at 1e-3: ", round(Int, row[3]))
end
