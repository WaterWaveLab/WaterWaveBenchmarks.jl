# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# The comparison itself, with solvers whose errors and costs are known.

module TableTests

using Test, FFTW, WaterWaveBenchmarks, WaveTimeSteppers

const WAVE = wave(:plane_wave)
const TARGET = reference(WAVE).state

# A solver whose relative error is `size / steps^order` exactly, for `steps` evaluations of the equation.
function known(order; size = 1)
    return function (w, steps)
        rate = similar(w.initial)
        foreach(_ -> w.problem.nonlinear!(rate, w.initial, 0), 1:Int(steps))
        return TARGET .* (1 + size / steps^order)
    end
end

@testset "errors and costs are those of the solver" begin
    table = compare(WAVE, "first" => known(1), "second" => known(2; size = 4); settings = [10, 100, 1000], target = TARGET)
    @test length(table) == 6
    @test [row.error for row in table] ≈ [1e-1, 1e-2, 1e-3, 4e-2, 4e-4, 4e-6]
    @test [row.evaluations for row in table] == [10, 100, 1000, 10, 100, 1000]
    @test all(row -> row.wave === :plane_wave && row.seconds > 0, table)
    costs = cost_at(table, 10^-2.5, 1e-2, 1e-5)
    @test [row.method for row in costs] == ["second", "first"]
    # The error of the second solver is 4/N², that of the first 1/N, and a power is interpolated exactly.
    @test collect(costs[1])[3:4] ≈ [2 / 10^-1.25, 20]
    @test collect(costs[2])[3:4] ≈ [10^2.5, 100]
    @test costs[1][5] ≈ 2 / 10^-2.5
    @test costs[2][5] === missing                         # nothing is extrapolated
    @test cost_at(table, 1e-2; cost = :seconds)[1][3] > 0
end

@testset "relative_error resists overflow, underflow and integer rounding" begin
    for T in (Float32, Float64, BigFloat)
        x = floatmax(T)
        expected = ((x - prevfloat(x)) / x) / sqrt(T(2))
        @test relative_error([prevfloat(x), x], [x, x]) ≈ expected rtol = 4 * eps(T)
        @test relative_error([-x], [x]) ≈ T(2) rtol = 4 * eps(T)
        s = nextfloat(zero(T))
        @test relative_error([2s], [s]) ≈ one(T) rtol = 4 * eps(T)
    end
    @test relative_error([Int64(2)^53 + 1], [Int64(2)^53]) ≈ 2.0^(-53) rtol = 1e-14
    @test relative_error([Complex(Int64(2)^53 + 1, 0)], [Complex(Int64(2)^53, 0)]) ≈ 2.0^(-53) rtol = 1e-14
    @test relative_error(([0.0], [1.0]), ([0.0], [1.0])) == 0.0
    @test relative_error(([1.0], [1.0]), ([0.0], [1.0])) == Inf
end

@testset "the cost of an error" begin
    cost(e, points...) = cost_at(Table([(wave = :a, method = "m", error = p[1], evaluations = p[2], seconds = 1.0) for p in points]), e)[1][3]
    @test cost(1e-3, (1e-2, 10), (1e-4, 1000)) ≈ 100       # halfway in both logarithms
    @test ismissing(cost(1e-3, (1e-4, 1000), (1e-2, 10)))  # the finer trial misses
    @test cost(1e-3, (1e-4, 50), (1e-6, 500)) == 50        # the coarsest run is accurate enough
    @test cost(1e-3, (Inf, 10), (1e-5, 40)) == 40          # the coarser run broke down
    @test cost(1e-3, (1e-2, 10), (0.0, 20)) == 20          # an exact answer
    @test cost(1e-3, (1e-3, 10), (1e-5, 20)) == 10
    # A one-ulp miss is still a miss, even when its logarithm rounds to the target.
    @test ismissing(cost(1e-2, (nextfloat(1e-2), 100)))
    @test cost(1e-2, (nextfloat(1e-2), 100), (1e-3, 1000)) ≈ 100
    @test cost(1e-3, (1e-2, 10), (Inf, 20)) === missing
    @test cost(1e-3, (1e-2, 10), (1e-4, 1000), (1e-2, 1100), (1e-5, 1200)) ≈ 1100 * (1200/1100)^(1/3)
    # A table joined from elsewhere may keep the error of a run that broke down. It gives no point of the line.
    broken(failure) = cost_at(Table([(; wave = :a, method = "m", error, evaluations, failure = why)
        for (error, evaluations, why) in ((1e-2, 100, failure), (1e-5, 200, ""))]), 1e-4)[1][3]
    @test broken("") ≈ 100 * 2^(2/3)
    @test broken("the depth became negative") == 200
end

@testset "all finer finished trials must qualify" begin
    price(e, points...) = cost_at(Table([(; wave = :a, method = "m", evaluations = c, error = d) for (c,d) in points]), e)[1][3]
    lucky = [(10,1e-4), (20,1e-4), (50,Inf), (99,1e-4), (100,1e-12), (101,1e-4), (1000,1e-4)]
    @test ismissing(price(1e-6, lucky...))
    @test price(1e-6, lucky..., (10000,1e-8)) ≈ sqrt(1e7)
    @test price(1e-3, (10,1e-2), (10,1e-4)) == 10
    @test ismissing(price(1e-3, (10,1e-4), (10,1e-2)))
    @test price(1e-3, (50,1e-2), (40,1e-4)) == 40
    @test price(1e-3, (10,1e-4), (50,Inf), (100,1e-5)) == 100
    @test ismissing(price(1e-3, (10,1e-4), (50,Inf)))
    @test price(1e-6, (10,nextfloat(1e-6)), (1000,prevfloat(1e-6))) == 1000
    @test_logs (:warn, r"Skipping runs with no counted evaluations") @test price(1e-2, (0,0.1), (100,0.001)) == 100
    @test_logs (:warn, r"Skipping runs with no counted evaluations") @test ismissing(price(1e-2, (0,0.001)))
end

@testset "the same visitor on two grids" begin
    table(n) = compare(wave(:soliton; n), "same" => ((w,s) -> begin
        w.evaluations[] += s
        n == 31 ? deepcopy(w.initial) : 2 .* w.initial
    end); target = wave(:soliton; n).initial, settings = [n == 31 ? 1000 : 10])
    both = @test_logs (:warn, r"same.*relative error") [table(31); table(511)]
    @test [r.points for r in both] == [31,511]
    costs = cost_at(both, 2e-6)
    @test length(costs) == 2 && costs[1].points == 31 && costs[1][3] == 1000
    @test costs[2].points == 511 && ismissing(costs[2][3])
end

@testset "measure every answer on an isolated wave" begin
    for change in (:error,:count), bad in (2,3)
        calls = Ref(0)
        function inconsistent(w,s)
            altered = (calls[] += 1) == bad
            w.evaluations[] += altered && change == :count ? 99 : 1
            return altered && change == :error ? deepcopy(w.initial) : TARGET
        end
        t = compare(WAVE, inconsistent; settings = [1], target = TARGET)
        @test occursin("repeats disagree", only(t).failure)
        @test all(c -> ismissing(only(cost_at(t, 1e-6; cost = c))[3]), (:evaluations,:seconds))
    end
    for field in (:x,:k,:initial)
        w = wave(:cnoidal)
        saved = deepcopy((w.x,w.k,w.initial))
        erase(w,s) = (empty!(getproperty(w,field)); deepcopy(saved[3]))
        intact(w,s) = ((w.x,w.k,w.initial) == saved || error("corrupt wave"); deepcopy(w.initial))
        t = compare(w,"erase"=>erase,"next"=>intact; settings = [1], target = saved[3])
        @test occursin("changed w.$field", t[1].failure)
        @test t[2].error == 0 && isempty(t[2].failure)
    end
end

@testset "private linear rates, history and work arrays" begin
    rates = copy(only(WAVE.problem.linear.rates))
    erase(w,n) = (fill!(only(w.problem.linear.rates),0); copy(w.initial))
    settings = [128]
    alone = only(compare(WAVE,LawsonRK4(); settings, target = TARGET))
    pair = compare(WAVE,erase,LawsonRK4(); settings, target = TARGET)
    @test occursin("changed w.problem.linear", pair[1].failure)
    @test pair[2].error == alone.error && pair[2].evaluations == alone.evaluations
    @test only(WAVE.problem.linear.rates) == rates
    @test GeneralizedLawson() == GeneralizedLawson(LawsonDP54(),2)
end

@testset "references and parameter choices stay separate" begin
    hit(w,n) = (w.evaluations[] += n; copy(w.initial))
    run(w,goal,n) = compare(w,hit; target = goal, settings = [n], repeats = 0)
    w = wave(:soliton)
    a = run(w, w.initial .* 1.01, 10)
    b = run(w, w.initial .* (1 + 1e-10), 1000)
    @test a[1].reference != b[1].reference
    t = cost_at([a;b],1e-6)
    @test length(t) == 2 && t[1][3] == 1000 && ismissing(t[2][3])
    copygoal = copy(w.initial)
    copygoal[241] += 0.01
    @test run(w,copygoal,10)[1].reference != run(w,w.initial,10)[1].reference
    zero_sea(T,k) = @test_logs (:warn, r"hit.*relative error") run(wave(:turbulence; n = 15, T, largest = k), ones(T,15), 3)
    seas = [zero_sea(Float64,3);zero_sea(Float64,4);zero_sea(Float32,4)]
    @test seas[1].parameters != seas[2].parameters
    @test seas[2].precision != seas[3].precision
    @test length(cost_at(seas,2.0)) == 3
end

@testset "seek a counted hit and check every finer error" begin
    function visitor(w, n)
        t0 = time_ns()
        while time_ns() == t0
        end
        n == 2 && (w.evaluations[] += 2)
        return n == 3 ? w.initial : TARGET
    end
    t = compare(WAVE, visitor; settings = [1,2], target = TARGET)
    @test_logs (:warn, r"Skipping runs with no counted evaluations") @test cost_at(t,1e-6)[1][3] == 2
    @test cost_at(t,1e-6; cost = :seconds)[1][3] == first(t).seconds
    bad = compare(WAVE, visitor; settings = [1,2,3], target = TARGET)
    @test_logs (:warn, r"Skipping runs with no counted evaluations") @test ismissing(cost_at(bad,1e-6)[1][3])
end

@testset "a terminal success needs a second hit in an automatic sweep" begin
    lone = compare(WAVE, LawsonRK4(); errors = (5e-4,), target = TARGET, repeats = 0)
    @test [r.setting for r in lone] == [8,10,13,16,21]
    @test lone[end-2].error > 5e-4 && maximum(r.error for r in lone[end-1:end]) <= 5e-4
    @test ismissing(cost_at(Table(lone.rows[1:end-1]),5e-4)[1][3])
    @test !ismissing(cost_at(lone,5e-4)[1][3])
    @test ismissing(cost_at(Table([lone.rows[1:end-1]; (; last(lone)..., error = 1.)]),5e-4)[1][3])
end

@testset "a loose tolerance can cost more" begin
    w = wave(:cnoidal)
    t = compare(w, LawsonBS32(); errors = (1e-3,), max_evaluations = 15000, repeats = 0)
    @test occursin("budget", t[1].failure) && t[end].error < 1e-3
    @test cost_at(t,1e-3)[1][3] <= 15000
    stopped = compare(WAVE, LawsonDP54(); max_evaluations = 1, target = TARGET)
    @test length(stopped) == 7 && all(r -> occursin("budget",r.failure),stopped)
    @test ismissing(cost_at(stopped,1e-3)[1][3])
    # The two intermediate settings take 5744 and 6356 calls. The next coarse one takes 7649.
    gap = compare(w, LawsonBS32(); errors = (1e-3,), max_evaluations = 7000, repeats = 0)
    @test all(i -> occursin("budget",gap[i].failure), (1,4,7))
    @test count(r -> r.error <= 1e-3, gap) >= 2
    @test 0 < cost_at(gap,1e-3)[1][3] < 7000
end

@testset "a coarse sweep followed by two settings per crossing" begin
    fixed = compare(WAVE, LawsonRK4(); errors = (1e-3,), target = TARGET)
    @test [r.setting for r in fixed] == [8, 10, 13, 16]
    adaptive = compare(WAVE, LawsonDP54(); errors = (1e-3,), target = TARGET)
    @test [r.setting for r in adaptive] ≈ [1e-2, 1e-3, 10.0^(-10/3), 10.0^(-11/3), 1e-4]
    prescribed = compare(WAVE, known(1); settings = [100,10,100], errors = (1.,), target = TARGET)
    @test [r.setting for r in prescribed] == [100,10,100]
    fifth = compare(WAVE, equal_steps(LawsonDP54()); settings = [32,64], target = TARGET)
    @test log2(fifth[1].error / fifth[2].error) ≈ 5 atol = 0.3
    energetic = compare(wave(:breather), Relaxation(LawsonDP54()), Relaxation(LawsonRK4()); errors = (1e-3,))
    @test energetic[1].setting == 1e-2 && any(r -> r.setting == 8, energetic)
    @test all(m -> any(r -> r.method == m && r.error < 1e-3, energetic), unique(r.method for r in energetic))
end

@testset "a common budget including a visitor and every repeat" begin
    t = compare(WAVE, LawsonRK4(); max_evaluations = 32, target = TARGET)
    @test t[1].evaluations == 32 && isempty(t[1].failure)
    @test t[2].evaluations == 32 && occursin("budget", t[2].failure)
    @test maximum(r.evaluations for r in t) == 32
    # Eight steps miss this target and sixteen are over budget. Thirteen fit.
    probe = compare(WAVE, LawsonRK4(); max_evaluations = 52, target = TARGET, repeats = 0, errors = (1e-3,))
    @test [r.setting for r in probe] == [8, 10, 13, 14, 16]
    @test probe[1].error > 1e-3 && probe[3].error < 1e-3
    @test all(r -> ismissing(r.seconds), probe)
    @test ismissing(cost_at(probe, 1e-3; cost = :seconds)[1][3])
    @test ismissing(cost_at(probe, 1e-3)[1][3])  # 14 steps cannot confirm at this budget
    more = compare(WAVE, LawsonRK4(); max_evaluations = 56, target = TARGET, repeats = 0, errors = (1e-3,))
    @test more[4].evaluations == 56 && more[4].error < 1e-3
    @test !ismissing(cost_at(more,1e-3)[1][3])
    for m in (LawsonDP54(), known(1))
        r = only(compare(WAVE, m; settings = [m isa LawsonDP54 ? 1e-6 : 20], max_evaluations = 7, target = TARGET))
        @test occursin("budget", r.failure) && r.evaluations == 7
    end
    function manual(w,n)
        for _ in 1:n
            w.evaluations[] += 1
        end
        return TARGET
    end
    function partial(w,n)
        try
            manual(w,n)
        catch
            return TARGET
        end
    end
    t = compare(WAVE, partial; settings = [8,7], max_evaluations = 7, target = TARGET)
    @test occursin("budget", t[1].failure) && isinf(t[1].error) && isempty(t[2].failure)
    t = compare(WAVE, manual; settings = [200001, 2], target = TARGET)
    @test t[1].evaluations == 200000 && occursin("budget", t[1].failure)
    @test t[2].evaluations == 2 && isempty(t[2].failure)
    t = compare(WAVE, (w,s) -> deepcopy(w.initial); target = WAVE.initial, settings = [1])
    @test_logs (:warn, r"Skipping runs with no counted evaluations") @test ismissing(cost_at(t, 1e-3)[1][3])
    @test cost_at(t, 1e-3; cost = :seconds)[1][3] > 0
end

@testset "a state has the same fields and axes at both ends" begin
    pair = wave(:linear)
    saved = deepcopy(pair.initial)
    row(f) = only(compare(pair, f; settings = [1], target = saved))
    @test occursin("field", row((w,s) -> (w.initial[1],)).failure)
    @test occursin("17 coefficients", row((w,s) -> (zeros(17,1),w.initial[2])).failure)
    @test occursin("finite", row((w,s) -> (w.initial[1],fill(Inf,17))).failure)
    @test !isempty(row((w,s) -> nothing).failure)
    mixed = row((w,s) -> (w.initial[1], ComplexF32.(w.initial[2])))
    @test occursin("ComplexF64", mixed.failure) && isinf(mixed.error)
    single = only(compare(WAVE, (w,s) -> ComplexF32.(w.initial); settings = [1], target = TARGET))
    @test occursin("ComplexF64", single.failure) && isinf(single.error)
    @test_logs (:warn, r"unbound parameter") @test row((w,s) -> error("unbound parameter\nmore")).failure == "unbound parameter"
    for call in 1:3
        count = Ref(0)
        bad = row() do w,s
            (count[] += 1) == call && pop!(w.initial[2])
            return saved
        end
        @test occursin("changed w.initial", bad.failure) && pair.initial == saved
    end
    @test_throws InterruptException row((w,s) -> throw(InterruptException()))
    @test_throws DimensionMismatch relative_error((ones(3),), (ones(3), ones(3)))
    @test relative_error((ones(2),zeros(2)), (ones(2),ones(2))) == 1
    @test relative_error(zeros(Float32,2), zeros(Float32,2)) === 0f0
    @test relative_error(ones(2), zeros(2)) == Inf
    @test relative_error(UInt8[0], UInt8[1]) == 1
    @test relative_error(BigFloat[1,big"1e-900"], BigFloat[1,0]) == big"1e-900"
    for f in (on_grid, conserved_quantities)
        @test_throws ArgumentError f(pair, pair.initial[1])
        @test_throws ArgumentError f(WAVE, ones(1))
    end
end

@testset "invalid requests do no work" begin
    w = wave(:plane_wave)
    @test_throws ArgumentError compare(w)
    @test_throws ArgumentError compare(w, LawsonDP54(); settings = [])
    @test_throws "in a call of their own" compare(w, "mine" => (w, n) -> deepcopy(w.initial), LawsonDP54(); settings = [64, 128])
    @test_throws ArgumentError compare(w, LawsonDP54(); errors = ())
    @test_throws ArgumentError compare(w, LawsonDP54(); max_evaluations = 0)
    @test w.evaluations[] == 0
    for n in (0,-2,1.2,Inf)
        @test_throws "whole number" compare(w, LawsonRK4(); settings = [n], target = TARGET)
    end
    @test_throws "coarse to fine" compare(w, LawsonRK4(); settings = [32, 16], target = TARGET)
    @test_throws "coarse to fine" compare(w, LawsonDP54(); settings = [1e-6, 1e-3], target = TARGET)
    # A solver may overwrite the array that was given as the target.
    goal = copy(w.initial)
    @test only(compare(w, (w, s) -> goal .*= 1.1; settings = [1], target = goal, repeats = 0)).error ≈ 0.1
end

@testset "runs that break down, and mistakes in a solver" begin
    broken = @test_logs (:warn, r"stops.*blow-up") compare(WAVE,
        "stops" => (w, s) -> error("blow-up"),
        "infinite" => (w, s) -> TARGET .* Inf,
        "undefined" => (w, s) -> TARGET .* NaN; settings = [1, 2], target = TARGET)
    @test all(row -> row.error == Inf && isnan(row.seconds), broken)
    costs = cost_at(broken, 1e-3)
    @test all(row -> row[3] === missing && row.smallest_error == Inf, costs)
    # A visiting solver throwing MethodError warns once, records failure and lets the sweep continue.
    mixed = @test_logs (:warn, r"mistaken.*MethodError") compare(WAVE,
        "mistaken" => (w, s) -> TARGET + "a",
        "good" => (w, s) -> (w.evaluations[] += s; TARGET); settings = [1, 2], target = TARGET)
    @test all(r -> occursin("MethodError", r.failure) && r.error == Inf, mixed[1:2])
    @test all(r -> isempty(r.failure) && r.error == 0, mixed[3:4])
    # A non-breakdown exception inside a library method still stops the run.
    buggy_prob = SemilinearProblem((r, u, t) -> throw(BoundsError(u, 999)))
    buggy_wave = BenchmarkWave(; problem = buggy_prob, initial = copy(WAVE.initial),
                               duration = WAVE.duration, x = WAVE.x, k = WAVE.k)
    @test_throws BoundsError compare(buggy_wave, LawsonRK4(); settings = [4], target = TARGET, repeats = 0)
    # A deliberately wrong solver warns about fft(u) ./ length(u) and shows its smallest_error beside dashes.
    wrong = @test_logs (:warn, r"fft\(u\) \./ length\(u\)") compare(WAVE,
        "wrong" => (w, s) -> (w.evaluations[] += s; bfft(TARGET)); settings = [10, 20], target = TARGET, repeats = 0)
    wcost = only(cost_at(wrong, 1e-3, 1e-6))
    @test wcost[3] === missing && wcost[4] === missing && wcost.smallest_error > 0.5
    @test_throws "settings of your solver" compare(WAVE, "mine" => known(1); target = TARGET)
    @test_throws "cost is" cost_at(broken, 1e-3; cost = :steps)
    @test_throws "at least one relative error" cost_at(broken)
end

@testset "a wave of one's own" begin
    n, L, A, k0 = 33, 2π, 0.5, 2.0
    x = (0:n-1) .* (L / n)
    k = fftfreq(n, n) .* (2π / L)
    profile(ξ, t) = A * cis(k0 * ξ - (k0^2 / 2 - A^2) * t)
    prob = SemilinearProblem(DiagonalLinear(-0.5im .* k .^ 2)) do rate, u, t
        ψ = bfft(u)
        rate .= fft(@. im * abs2(ψ) * ψ) ./ n
    end
    w = BenchmarkWave(; name = :nls_plane, problem = prob,
                      initial = fft(profile.(x, 0.0)) ./ n, duration = 2.0, x, k, profile)
    @test w.x isa Vector{Float64} && w.parameters.envelope === true
    @test on_grid(w, w.initial) ≈ profile.(w.x, 0.0)
    @test exact_solution(w, 0.0) == w.initial
    @test conserved_quantities(w, w.initial) === (;)
    tbl = compare(w, ETDRK43(), LawsonDP54(); target = exact_solution(w, w.duration), repeats = 0)
    @test w.evaluations[] == 0
    @test all(r -> r.evaluations > 0, tbl)
    @test all(r -> !ismissing(r[3]) && r.smallest_error < 1e-6, cost_at(tbl, 1e-6))
    @test reference(w).distance_to_exact < 1e-12
    # Envelope inference: real profile -> false; complex initial without profile -> true; real initial without profile -> asks.
    real_wave = BenchmarkWave(; problem = prob, initial = fft(cos.(x)) ./ n, duration = 1.0,
                              x, k, profile = (ξ, t) -> cos(ξ - t))
    @test real_wave.parameters.envelope === false && eltype(on_grid(real_wave, real_wave.initial)) == Float64
    complex_no_profile = BenchmarkWave(; problem = prob, initial = fft(profile.(x, 0.0)) ./ n, duration = 1.0, x, k)
    @test complex_no_profile.parameters.envelope === true
    ambiguous = BenchmarkWave(; problem = prob, initial = fft(cos.(x)) ./ n, duration = 1.0, x, k)
    @test !haskey(ambiguous.parameters, :envelope)
    @test_throws "envelope" on_grid(ambiguous, ambiguous.initial)
    @test on_grid(ambiguous, fft(profile.(x, 0.0)) ./ n) ≈ profile.(ambiguous.x, 0.0)
    # A complex profile may vanish at the first point, and give a real number there.
    knot = BenchmarkWave(; problem = prob, initial = im .* fft(sin.(x)) ./ n, duration = 1.0, x, k, profile = (ξ, t) -> iszero(ξ) ? 0.0 : im * sin(ξ))
    @test knot.parameters.envelope && on_grid(knot, knot.initial) ≈ im .* sin.(x)
    @test exact_solution(knot, 0) ≈ knot.initial
    three = BenchmarkWave(; problem = prob, initial = fft(cos.(x)) ./ n, duration = 1.0, x, k, profile = (ξ, t) -> (ξ, ξ, ξ))
    @test_throws "return one array" exact_solution(three, 0)
    a = wave(:linear)
    extra = BenchmarkWave(; a.problem, a.initial, a.duration, a.x, a.k, profile = (x, t) -> (a.profile(x, t)..., cos(x)))
    @test_throws "return 2 fields" exact_solution(extra, 0)
    # The number type is that of the state, whatever that of the duration.
    single = BenchmarkWave(; problem = prob, initial = ComplexF32.(w.initial), duration = 2.0, x, k)
    @test eltype(single.x) == typeof(single.duration) == Float32
    @test only(compare(single, LawsonDP54(); settings = [1e-3], target = single.initial)).precision == "Float32/24"
    # The half spectrum of a real transform is refused by its name, in the state and in the wavenumbers.
    refused(why, initial, k) = @test_throws why BenchmarkWave(; problem = prob, initial, duration = 1.0, x, k)
    u = cos.(x)
    refused("half spectrum of rfft", rfft(u) ./ n, rfftfreq(n, n))
    refused("half spectrum of rfft", rfft(u) ./ n, k)
    refused("same length", fft(u) ./ n, k[1:5])
    refused("a tuple of such arrays", (ψ = fft(u) ./ n, ), k)
end

@testset "a wave over a rectangle" begin
    n, L, g = (5, 7), (2π, 3π), 9.81
    x, k = map((n, L) -> (0:n-1) .* (L / n), n, L), map((n, L) -> fftfreq(n, n) .* (2π / L), n, L)
    κ = hypot.(k[1], k[2]')
    G = κ .* tanh.(κ)
    ω = sqrt(g * G[2, 3])
    function profile(x, y, t)
        θ = k[1][2] * x + k[2][3] * y - ω * t
        return 0.1cos(θ), 0.1g / ω * sin(θ)
    end
    problem = SemilinearProblem((r, u, t) -> foreach(a -> fill!(a, 0), r), PairLinear(0.0, G, -g, 0.0))
    field(i) = [profile(x, y, 0)[i] for x in x[1], y in x[2]]
    initial = fft(field(1)) ./ 35, fft(field(2)) ./ 35
    rectangle(; o...) = BenchmarkWave(; problem, initial, duration = 1, x, k, profile, o...)
    w = rectangle()
    @test string(w) == "BenchmarkWave :custom with 5 × 7 points of Float64"
    @test occursin("on a rectangle of 6.28 × 9.42, with 5 × 7 points", repr("text/plain", w))
    @test exact_solution(w, 0) == w.initial && w.parameters.envelope === false
    @test on_grid(w, w.initial)[2] ≈ field(2)
    @test reference(w).distance_to_exact < 1e-12
    table = compare(w, ETDRK43(), LawsonDP54(), "exact" => (w, ε) -> exact_solution(w, w.duration);
                    settings = [1e-6], errors = (1e-6,), repeats = 0)
    @test all(r -> r.points == 35 && isempty(r.failure) && r.error < 1e-12, table)
    turned = compare(w, "turned" => (w, ε) -> map(permutedims, w.initial); settings = [1], repeats = 0)
    @test all(r -> occursin("5 × 7 coefficients", r.failure), turned)
    half = rfft(field(1)) ./ 35, rfft(field(2)) ./ 35
    @test occursin("fft(u) ./ length(u)", only(compare(w, "half" => (w, ε) -> half; settings = [1], repeats = 0)).failure)
    @test_throws "half spectrum of rfft" rectangle(initial = half)
    @test_throws "half spectrum of rfft" rectangle(k = (rfftfreq(5, 5), k[2]))
    @test_throws "same length" rectangle(k = reverse(k))
    @test_throws "same length" rectangle(k = k[1])
    @test_throws "5 × 7 coefficients" rectangle(initial = map(permutedims, initial))
    # Three fields: long waves on water one metre deep, with two components of the velocity.
    kx, ky = k[1][2], k[2][3]
    Ω = sqrt(g) * hypot(kx, ky)
    long(x, y, t) = 0.1cos(kx * x + ky * y - Ω * t) .* (1, g / Ω * kx, g / Ω * ky)
    equations = SemilinearProblem() do (a, b, c), (η, u, v), t
        @. a = -im * (k[1] * u + k[2]' * v)
        @. b = -im * g * k[1] * η
        @. c = -im * g * k[2]' * η
    end
    start = ntuple(i -> fft([long(x, y, 0)[i] for x in x[1], y in x[2]]) ./ 35, 3)
    shallow = BenchmarkWave(; problem = equations, initial = start, duration = 1, x, k, profile = long)
    @test length(on_grid(shallow, start)) == 3 && reference(shallow).distance_to_exact < 1e-12
end

@testset "a table is a vector of named tuples, and prints for its reader" begin
    table = Table([(wave = :a, method = "one, two", error = 1.25e-7, cost = 12), (wave = :b, method = "x|y", error = 0.5, cost = 1)])
    text(mime) = sprint(show, MIME(mime), table)
    @test sprint(println, table) == text("text/plain") * "\n"            # a program sees the columns too
    @test text("text/plain") == "wave  method       error  cost\na     one, two  1.25e-07    12\nb     x|y            0.5     1"
    @test text("text/csv") == "wave,method,error,cost\na,\"one, two\",1.25e-7,12\nb,x|y,0.5,1\n"
    @test text("text/markdown") == "| wave | method | error | cost |\n| --- | --- | --- | --- |\n| a | one, two | 1.25e-07 | 12 |\n| b | x\\|y | 0.5 | 1 |\n"
    @test filter(row -> row.cost > 5, table) isa Table && length(filter(row -> row.cost > 5, table)) == 1
    @test [table; table] isa Table && length([table; table]) == 4
    @test table[2].method == "x|y"
    for mime in ("text/plain", "text/csv", "text/markdown")
        @test sprint(show, MIME(mime), Table(NamedTuple[table...])) == text(mime)
    end
    @test isempty(sprint(show, Table(NamedTuple[])))
    @test_throws "same columns" sprint(show, Table(NamedTuple[(a=1,), (b=2,)]))
    @test_throws "columns" cost_at(table, 1e-3)
    @test_throws "same columns" [table; Table([(wave = :a, cost = 1)])]
end

end
