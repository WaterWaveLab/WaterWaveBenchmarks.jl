# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Tests for solver-agnostic work-precision benchmarking (compare_solvers),
# geometric time-reversal benchmarking (time_reversal_benchmark), multi-family
# scoring (score_methods, leave_one_out) and the 50-digit reference atlas.

module SolverTests

using Test, FFTW, LinearAlgebra, WaterWaveBase, WaterWaveBenchmarks, WaveTimeSteppers

# Two genuine independent spatial discretizations of the BBM equation on [-L, L]
# with periodic boundary conditions (valid because the solitary tail < 1e-15 at ±L):
# 1) Fourier pseudospectral + RK4, 2) 2nd-order finite-difference + RK4.
function bbm_spectral(b::AnalyticalBenchmark, N::Int; T_end::Float64 = 2.0)
    p = b.parameters
    L = 2 * p.L
    x = [-p.L + j * L / N for j in 0:N-1]
    k = fftfreq(N, N) .* (2π / L)
    η = [evaluate(b, xi, 0.0).η for xi in x]
    # BBM: (1 + (d²/6) k²) η̂_t = -i k (c0 η̂ + (3 c0 / (4 d)) F(η²))
    inv_helm = @. inv(1 + (p.d^2 / 6) * k^2)
    factor = @. -im * k * inv_helm
    rhs(u) = begin
        u_hat = fft(u)
        u2_hat = fft(u .^ 2)
        real.(ifft(factor .* (p.c0 .* u_hat .+ (3 * p.c0 / (4 * p.d)) .* u2_hat)))
    end
    nsteps = max(40, N)
    dt = T_end / nsteps
    for _ in 1:nsteps
        k1 = rhs(η)
        k2 = rhs(η .+ (dt / 2) .* k1)
        k3 = rhs(η .+ (dt / 2) .* k2)
        k4 = rhs(η .+ dt .* k3)
        η .+= (dt / 6) .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
    end
    exact = [evaluate(b, xi, T_end).η for xi in x]
    err = relative_error(η, exact)
    linf = maximum(abs, η .- exact) / maximum(abs, exact)
    vol0 = (L / N) * sum(evaluate(b, xi, 0.0).η for xi in x)
    vol1 = (L / N) * sum(η)
    return (; error = err, linf_error = linf, cost = Float64(4 * nsteps * N),
              invariant_drift = abs(vol1 - vol0) / abs(vol0), points = N)
end

function bbm_fd2(b::AnalyticalBenchmark, N::Int; T_end::Float64 = 2.0)
    p = b.parameters
    L = 2 * p.L
    dx = L / N
    x = [-p.L + j * dx for j in 0:N-1]
    η = [evaluate(b, xi, 0.0).η for xi in x]
    # Periodic 2nd-order tridiagonal Helmholtz matrix via FFT eigenvalues of 2nd difference
    θ = 2π .* (0:N-1) ./ N
    lam_d2 = @. (2 * cos(θ) - 2) / dx^2
    lam_d1 = @. im * sin(θ) / dx
    inv_helm = @. inv(1 - (p.d^2 / 6) * lam_d2)
    factor = @. -lam_d1 * inv_helm
    rhs(u) = begin
        u_hat = fft(u)
        u2_hat = fft(u .^ 2)
        real.(ifft(factor .* (p.c0 .* u_hat .+ (3 * p.c0 / (4 * p.d)) .* u2_hat)))
    end
    nsteps = max(40, N)
    dt = T_end / nsteps
    for _ in 1:nsteps
        k1 = rhs(η)
        k2 = rhs(η .+ (dt / 2) .* k1)
        k3 = rhs(η .+ (dt / 2) .* k2)
        k4 = rhs(η .+ dt .* k3)
        η .+= (dt / 6) .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
    end
    exact = [evaluate(b, xi, T_end).η for xi in x]
    err = relative_error(η, exact)
    linf = maximum(abs, η .- exact) / maximum(abs, exact)
    vol0 = dx * sum(evaluate(b, xi, 0.0).η for xi in x)
    vol1 = dx * sum(η)
    return (; error = err, linf_error = linf, cost = Float64(4 * nsteps * N),
              invariant_drift = abs(vol1 - vol0) / abs(vol0), points = N)
end

@testset "compare_solvers across two genuine BBM discretizations" begin
    b = benchmark(:bbm_solitary; L = 50.0)
    t = compare_solvers(b, "Fourier spectral" => bbm_spectral, "2nd-order FD" => bbm_fd2;
                        settings = [64, 128, 256, 512, 1024], repeats = 1)
    @test length(t) == 10
    @test all(r -> r.case === :bbm_solitary && isempty(r.failure), t)
    @test all(r -> r.seconds > 0 && r.bytes >= 0 && r.invariant_drift < 1e-12, t)
    # Spectral reaches < 1e-6 by N = 128; 2nd-order FD converges at O(1/N²) and crosses 1e-3 at N = 1024.
    @test t[2].error < 1e-6 && t[9].error > 1e-3 && t[10].error < 1e-3
    @test t[9].error / t[10].error ≈ 4 rtol = 0.1
    c_cost = cost_at(t, 1e-3; cost = :cost)
    @test c_cost[1].case === :bbm_solitary && c_cost[1].method == "Fourier spectral"
    @test !ismissing(c_cost[1][3]) && !ismissing(c_cost[2][3]) && c_cost[1][3] < c_cost[2][3]
    c_sec = cost_at(t, 1e-3; cost = :seconds)
    @test length(c_sec) == 2 && all(r -> !ismissing(r[3]) && r[3] > 0, c_sec)
    @test Set(r.method for r in c_sec) == Set(["Fourier spectral", "2nd-order FD"])
    c_bytes = cost_at(t, 1e-3; cost = :bytes)
    @test c_bytes[1][3] > 0
end

@testset "compare_solvers callbacks, failure isolation and repeat checks" begin
    b = benchmark(:rectangular_sloshing)
    # Callback mode: solver returns raw state, error_of/cost_of/invariant_drift run outside clock.
    exact_val = evaluate(b, 0.5, 1.0).η
    t = compare_solvers(b, "approx" => ((case, n) -> exact_val * (1 + 1 / n^2));
                        settings = [10, 100],
                        error_of = (case, val) -> (error = abs(val - exact_val) / abs(exact_val),
                                                   linf_error = abs(val - exact_val)),
                        cost_of = (case, n, val) -> Float64(n),
                        invariant_drift = (case, val) -> 0.0,
                        repeats = 1)
    @test [r.error for r in t] ≈ [1e-2, 1e-4]
    @test [r.cost for r in t] == [10.0, 100.0]
    @test all(r -> r.invariant_drift == 0.0 && isfinite(r.seconds) && r.seconds >= 0, t)

    # Failure isolation and non-deterministic repeat detection
    broken = @test_logs (:warn, r"fails.*boom") compare_solvers(:custom_case,
        "fails" => ((c, n) -> error("boom")),
        "works" => ((c, n) -> (error = 1.0 / n, cost = Float64(n)));
        settings = [10, 100], repeats = 0)
    @test all(r -> r.failure == "boom" && isinf(r.error) && isnan(r.seconds), broken[1:2])
    @test all(r -> isempty(r.failure) && ismissing(r.seconds), broken[3:4])

    calls = Ref(0)
    flaky = @test_logs (:warn, r"repeats disagree") compare_solvers(:custom_case,
        "flaky" => ((c, n) -> (calls[] += 1; (error = calls[] == 1 ? 0.1 : 0.2, cost = 1.0)));
        settings = [1], repeats = 1)
    @test occursin("repeats disagree", only(flaky).failure)
    @test_throws ArgumentError compare_solvers(b; settings = [1])
    @test_throws ArgumentError compare_solvers(b, "a" => ((c, n) -> (error = 0.0,)), "a" => ((c, n) -> (error = 0.0,)); settings = [1])
    @test_throws ArgumentError compare_solvers(b, "a" => ((c, n) -> (error = 0.0,)); settings = [])
    @test_throws InterruptException compare_solvers(b, "int" => ((c, n) -> throw(InterruptException())); settings = [1], repeats = 0)
end

# Minimal WaterWaveBase reversible and non-reversible solvers for time_reversal_benchmark.
struct MidpointOscillator
    ω::Float64
    dt::Float64
end
function WaterWaveBase.evolve!(s::Vector{Float64}, m::MidpointOscillator, T::Real)
    n = max(1, round(Int, T / m.dt))
    h = T / n
    a = (m.ω * h / 2)^2
    c1 = (1 - a) / (1 + a)
    c2 = (m.ω * h) / (1 + a)
    for _ in 1:n
        q, p = s[1], s[2]
        s[1] = c1 * q + c2 * p
        s[2] = -c2 * q + c1 * p
    end
    return s
end
WaterWaveBase.reverse_flow!(s::Vector{Float64}, ::MidpointOscillator) = (s[2] = -s[2]; s)
WaterWaveBase.energy(::MidpointOscillator, s::Vector{Float64}) = (s[1]^2 + s[2]^2) / 2

struct ExplicitEulerOscillator
    ω::Float64
    dt::Float64
end
function WaterWaveBase.evolve!(s::Vector{Float64}, m::ExplicitEulerOscillator, T::Real)
    n = max(1, round(Int, T / m.dt))
    h = T / n
    for _ in 1:n
        q, p = s[1], s[2]
        s[1] = q + h * m.ω * p
        s[2] = p - h * m.ω * q
    end
    return s
end
WaterWaveBase.reverse_flow!(s::Vector{Float64}, ::ExplicitEulerOscillator) = (s[2] = -s[2]; s)
WaterWaveBase.energy(::ExplicitEulerOscillator, s::Vector{Float64}) = (s[1]^2 + s[2]^2) / 2

struct NoEnergyOscillator end
WaterWaveBase.evolve!(s::Vector{Float64}, ::NoEnergyOscillator, T::Real) = (s .= [cos(T) sin(T); -sin(T) cos(T)] * s; s)
WaterWaveBase.reverse_flow!(s::Vector{Float64}, ::NoEnergyOscillator) = (s[2] = -s[2]; s)

@testset "time_reversal_benchmark for reversible and non-reversible solvers" begin
    sym = time_reversal_benchmark(MidpointOscillator(2.0, 0.05), [1.0, 0.0]; durations = [1.0, 5.0, 10.0], repeats = 1)
    @test length(sym) == 3
    @test all(r -> isempty(r.failure) && r.involution_error == 0.0, sym)
    @test all(r -> r.return_error < 1e-13 && r.energy_drift < 1e-13, sym)
    @test all(r -> isfinite(r.seconds) && r.seconds >= 0 && r.bytes >= 0, sym)

    nonsym = time_reversal_benchmark(ExplicitEulerOscillator(2.0, 0.05), [1.0, 0.0]; durations = [1.0, 2.0], repeats = 0)
    @test nonsym[1].return_error > 0.1 && nonsym[2].return_error > nonsym[1].return_error
    @test nonsym[1].energy_drift > 0.1 && ismissing(nonsym[1].seconds)

    no_e = time_reversal_benchmark(NoEnergyOscillator(), [1.0, 0.0]; durations = [1.0], repeats = 0)
    @test ismissing(no_e[1].energy_drift) && no_e[1].return_error < 1e-14

    # Time-reversal on a BenchmarkWave using WaveTimeSteppers via custom advance & reverse!
    w = wave(:linear)
    tr_wave = time_reversal_benchmark(w.problem, w.initial;
        durations = [1.0, 2.0],
        advance = (u, prob, dur) -> WaterWaveBase.evolve!(u, prob, dur; method = LawsonDP54(), rtol = 1e-9),
        reverse! = (u, prob) -> (u[2] .*= -1; u),
        energy_fn = (prob, u) -> prob.energy(u),
        repeats = 0)
    @test all(r -> r.return_error < 1e-8 && r.energy_drift < 1e-8 && r.involution_error == 0.0, tr_wave)

    @test_throws ArgumentError time_reversal_benchmark(NoEnergyOscillator(), [1.0, 0.0]; durations = [-1.0])
    @test_throws ArgumentError time_reversal_benchmark(NoEnergyOscillator(), [1.0, 0.0]; durations = Float64[])
end

@testset "score_methods and leave_one_out: synthetic and saved 16-wave archive" begin
    # Synthetic two-family test verifying equal family weight, specialist denominator,
    # 10% family switch threshold, disqualification and leave-one-out stability.
    rows = [
        # Family 1 (two cases: a1, a2): Spec beats everyone on a1 (cost 5), setting best = 5.
        (case = :a1, method = "Spec", error = 1e-6, cost = 5.0),
        (case = :a1, method = "M1", error = 1e-6, cost = 10.0),
        (case = :a1, method = "M2", error = 1e-6, cost = 20.0),
        (case = :a2, method = "M1", error = 1e-6, cost = 10.0),
        (case = :a2, method = "M2", error = 1e-6, cost = 10.0),
        # Family 2 (one case: b1): M2 is much cheaper here (cost 10 vs 30).
        (case = :b1, method = "M1", error = 1e-6, cost = 30.0),
        (case = :b1, method = "M2", error = 1e-6, cost = 10.0),
        # Disqualified candidate M3 misses b1.
        (case = :a1, method = "M3", error = 1e-6, cost = 10.0),
        (case = :a2, method = "M3", error = 1e-6, cost = 10.0),
        (case = :b1, method = "M3", error = 1e-2, cost = 10.0),
    ]
    tbl = Table(rows)
    fams = ["Shallow" => [:a1, :a2], "Deep" => [:b1]]
    res = score_methods(tbl, 1e-6; families = fams, cost = :cost, candidates = ["M1", "M2", "M3"])
    # Ratios against best (a1: 5, a2: 10, b1: 10):
    # M1: (2, 1) -> fam1 mean √2; (3) -> fam2 mean 3; overall mean (√2 * 3)^(1/2) = 18^(1/4), worst 3 on :b1.
    # M2: (4, 1) -> fam1 mean 2; (1) -> fam2 mean 1; overall mean √2, worst 4 on :a1.
    @test res.leader == "M1"
    @test res.ranking[1].method == "M1" && res.ranking[1].worst_ratio ≈ 3.0 && res.ranking[1].worst_case === :b1
    @test res.ranking[1].mean_ratio ≈ 18.0^(1 / 4)
    @test res.ranking[2].method == "M2" && res.ranking[2].worst_ratio ≈ 4.0 && res.ranking[2].worst_case === :a1
    @test res.ranking[2].mean_ratio ≈ sqrt(2.0)
    @test ismissing(res.ranking[3].rank) && res.ranking[3].worst_case === :b1
    # In Family 2 ("Deep"), M2 saves 67% (>= 10%), so M2 is recommended with gain 3.0.
    @test res.families[1].recommended == "M1" && res.families[1].gain == 1.0
    @test res.families[2].recommended == "M2" && res.families[2].gain ≈ 3.0

    # Leave-one-out keeps denominators fixed: omitting :a1 makes M2 win (worst 1 vs 3)!
    loo = leave_one_out(tbl, 1e-6; families = fams, cost = :cost, candidates = ["M1", "M2"])
    @test loo[1].omitted === :none && loo[1].leader == "M1"
    @test loo[2].omitted === :a1 && loo[2].leader == "M2" && loo[2].worst_ratio ≈ 1.0
    @test loo[4].omitted === :b1 && loo[4].leader == "M1" && loo[4].worst_ratio ≈ 2.0

    # Cross-check against a multi-wave table built from live compare runs
    w1, w2 = wave(:linear), wave(:plane_wave)
    live = [compare(w1, LawsonDP54(), LawsonRK43(); errors = (1e-4,), repeats = 0);
            compare(w2, LawsonDP54(), LawsonRK43(); errors = (1e-4,), repeats = 0)]
    live_score = score_methods(live, 1e-4; families = ["Linear" => [:linear], "Nonlinear" => [:plane_wave]])
    @test live_score.leader in ("LawsonDP54()", "LawsonRK43()")
    @test length(live_score.ranking) == 2 && length(live_score.families) == 2
    @test length(leave_one_out(live, 1e-4)) == 3

    # Exact cross-check against comparisons/summary.jl on the real saved 16-wave archive.
    archive_mod = Module()
    Base.include(archive_mod, joinpath(@__DIR__, "..", "comparisons", "summary.jl"))
    S = archive_mod.Summary
    all_runs = vcat((S.read_runs(w) for w in S.ALL_WAVES)...)
    fams16 = collect(zip(S.FAMILY_NAMES, S.FAMILIES))
    arch = score_methods(all_runs, 1e-6; families = fams16, cost = :evaluations, candidates = S.candidates)
    data16 = Dict(w => S.read_wave(w) for w in S.ALL_WAVES)
    @test arch.leader == first(S.order(data16, 2)) == string(Krogstad43())
    for row in arch.ranking
        s_ref = S.score(data16, row.method, 2)
        if ismissing(s_ref.mean)
            @test ismissing(row.mean_ratio) && ismissing(row.worst_ratio)
        else
            @test row.mean_ratio ≈ s_ref.mean rtol = 1e-12
            @test row.worst_ratio ≈ s_ref.worst rtol = 1e-12
            @test row.worst_case === s_ref.wave
        end
    end
    arch_loo = leave_one_out(all_runs, 1e-6; families = fams16, cost = :evaluations, candidates = S.candidates)
    @test length(arch_loo) == 17
    @test arch_loo[1].leader == string(Krogstad43())
    for (row, omit) in zip(arch_loo[2:end], S.ALL_WAVES)
        @test row.omitted === omit
        @test row.leader == first(S.order(data16, 2, omit))
    end

    @test_throws ArgumentError score_methods(tbl, 1e-6; families = ["Bad" => [:missing_case]], cost = :cost)
    @test_throws ArgumentError score_methods(tbl, 1e-6; threshold = 1.0, cost = :cost)

    # Cost-unit invariance across extreme BigFloat scales.
    for scale in (big"1.0", big"1.0e400", big"1.0e-400")
        utab = Table([(case = :a, method = "A", error = 1e-6, cost = 2 * scale),
                      (case = :a, method = "B", error = 1e-6, cost = scale)])
        sc = score_methods(utab, 1e-6; cost = :cost)
        @test sc.leader == "B" && sc.ranking[1].worst_ratio == 1 && sc.ranking[2].worst_ratio == 2
        @test leave_one_out(utab, 1e-6; cost = :cost)[1].leader == "B"
    end
end

@testset "50-digit High-Precision Reference Atlas" begin
    # Exact Ritter depth at dam H(0, 1) = 4/9 * 2 = 8/9 = 0.88888...89
    a_rit = reference_atlas(:ritter_dambreak; points = [0], times = [1], digits = 50, fields = (:H, :u, :region))
    @test a_rit[1].H == "8." * repeat("8", 48) * "9e-01"
    @test a_rit[1].region === :rarefaction
    csv = sprint(show, MIME("text/csv"), a_rit)
    @test occursin("case,x,t,H,u,region", csv) && occursin(a_rit[1].H, csv)
    md = sprint(show, MIME("text/markdown"), a_rit)
    @test occursin("| case | x | t | H | u | region |", md)

    # Near-limit iSGN solitary wave atlas exports 50 validated digits.
    a_isgn = reference_atlas(:isgn_solitary; points = [1], times = [0], a = 7247 // 5000, digits = 50)
    @test startswith(a_isgn[1].η, "5.212325156422781682855922383059169520884")

    # Check 50-digit atlas across 1D, 2D, interior, hodograph and physical Carrier-Greenspan
    a_cg = reference_atlas(:carrier_greenspan_periodic; points = [1 // 2], times = [1 // 4],
                           digits = 50, chart = :hodograph, fields = (:x, :t, :H, :u))
    @test a_cg[1].H == "1.5625" * repeat("0", 45) * "e-02"  # σ²/16 = (1/4)/16 = 1/64 = 0.015625
    a_2d = reference_atlas(:thacker_bowl; points = [(0, 0), (1, 0)], times = [0], digits = 50, fields = (:H, :wet))
    @test length(a_2d) == 2 && a_2d[1].wet === true
    a_int = reference_atlas(:v_basin_rocking; points = [(1 // 4, -1 // 4)], times = [0], digits = 50, fields = (:φ, :u, :w))
    @test length(a_int) == 1 && haskey(a_int[1], :z)

    # Precision guard: Float64 and 32-bit BigFloat benchmarks cannot claim 50 digits.
    b64 = benchmark(:ritter_dambreak)
    @test_throws ArgumentError reference_atlas(b64; points = [0], times = [1], digits = 50)
    b32 = setprecision(32) do
        benchmark(:ritter_dambreak; T = BigFloat)
    end
    @test_throws ArgumentError reference_atlas(b32; points = [0], times = [1], digits = 50)
    @test_throws DomainError reference_atlas(:ritter_dambreak; points = [NaN], times = [1], digits = 6)
    a12 = reference_atlas(b64; points = [0], times = [1], digits = 12, fields = (:H,))
    @test a12[1].H == "8.88888888889e-01"

    # Thread-safety check: named reference_atlas must not alter ambient BigFloat precision of other threads.
    setprecision(BigFloat, 64) do
        running = Threads.Atomic{Bool}(true)
        seen_bad = Threads.Atomic{Int}(0)
        ready = Threads.Atomic{Int}(0)
        nobs = max(1, Threads.nthreads() - 1)
        tasks = [Threads.@spawn begin
            Threads.atomic_add!(ready, 1)
            while running[]
                precision(BigFloat(1)) != 64 && Threads.atomic_add!(seen_bad, 1)
                yield()
            end
        end for _ in 1:nobs]
        while ready[] < nobs
            yield()
        end
        for _ in 1:40
            ar = reference_atlas(:ritter_dambreak; points = [0], times = [1], digits = 50, fields = (:H,))
            @test ar[1].H == "8." * repeat("8", 48) * "9e-01"
        end
        running[] = false
        foreach(wait, tasks)
        @test seen_bad[] == 0
        @test precision(BigFloat(1)) == 64
    end
end

end
