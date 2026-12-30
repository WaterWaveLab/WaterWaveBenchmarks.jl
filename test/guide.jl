# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module GuideTests
using Test, WaveTimeSteppers, WaterWaveBenchmarks
include("../comparisons/summary.jl")
const S = Summary
module LongTrain
include("../comparisons/long_train.jl")
end

@testset "the numbers in the help match the lists" begin
    @test allunique(S.ALL_WAVES) && allunique(S.names)
    @test length(S.ALL_WAVES) == 16
    @test length(S.METHODS) == 32
    for file in ("README.md", "AGENTS.md", "llms.txt", "CHANGELOG.md")
        text = read(joinpath(@__DIR__, "..", file), String)
        @test occursin(r"thirty-two methods on sixteen waves", text)
        if file == "README.md"
            @test occursin(r"sixteen\s+ranked\s+waves", text)
            @test occursin(r"all sixteen\s+waves", text)
        elseif file == "AGENTS.md"
            @test occursin("sixteen-wave comparison", text)
        end
    end
end

@testset "translation removes the phase of a travelling train" begin
    x = wave(:cnoidal).initial
    modes = [0:32; -32:-1]
    shifted = x .* cis.(modes .* 2.98)
    @test relative_error(LongTrain.best_shift(shifted, x), shifted) < 1e-14
    @test_throws "first harmonic" LongTrain.best_shift(zero(x), x)
    # The second harmonic changes the optimum even with the first fixed.
    u = copy(x)
    u[3] *= cis(0.25)
    u[end-1] = conj(u[3])
    y = LongTrain.best_shift(u, x)
    @test relative_error(u, y) < relative_error(u, x)
    @test abs(sum(modes .* imag.(conj.(u) .* y))) < 1e-14
end

@testset "the long comparison uses every slice exactly once" begin
    runs = S.read_long_train()
    @test length(runs) == 10
    @test S.long_winner(runs) == string(ETDRK43())
    @test all(r -> length(r.calls) == 4 && r.shape <= r.error, runs)
    # A local tolerance does not bound the shape error after 552 periods.
    # Compare the measured errors after translation at the three tolerances.
    for (m, shape) in ((ETDRK43(), (2.833e-4, 1.025e-5, 8.023e-7)),
                       (Krogstad43(), (7.825e-5, 1.057e-5, 3.191e-7)),
                       (DingKang43(), (4.450e-4, 3.962e-5, 6.683e-5)))
        for (t, expected) in zip(S.TRAIN_TOLERANCES, shape)
            r = only(x for x in runs if x.method == string(m) && x.rtol == t)
            @test round(r.shape; sigdigits = 4) == expected
        end
    end
    mktemp() do file, io
        lines = readlines(S.LONG_FILE)
        println(io, first(lines))
        foreach(line -> println(io, line), reverse(lines[2:end]))
        flush(io)
        @test S.read_long_train(file) == runs
        println(io, last(lines))
        flush(io)
        @test_throws ErrorException S.read_long_train(file)
    end
    data = Dict(w => S.read_wave(w) for w in S.ALL_WAVES)
    a = S.advice(data, runs)
    @test string(DingKang43()) ∉ S.candidates
    @test all(w -> !ismissing(S.price(data, string(DingKang43()), w, 2)), S.ALL_WAVES)
    @test first(S.order(data, 2)) == string(Krogstad43())
    @test a.winner == string(ETDRK43())
    @test a.overall == S.score(data, a.winner, 2)
    for (f, group) in zip(a.families, S.FAMILIES)
        @test f.gain ≈ S.score(data, a.winner, 2, (group,)).mean / f.mean
    end
    @test sprint(S.guide, data, runs) == read(joinpath(S.RESULTS,"README.md"), String)
    @test occursin(sprint(S.long_comparison, runs), read(joinpath(S.RESULTS,"ranking.md"), String))
end

@testset "the numbers in the README and pages follow from the results" begin
    page(name) = read(joinpath(@__DIR__, "..", "docs", "src", name), String)
    scores = replace(page("scores.md"), r"\s+" => " ")
    versions = page("repeat.md")
    text = replace(read(joinpath(@__DIR__, "..", "README.md"), String), r"\s+" => " ")
    data = Dict(w => S.read_wave(w) for w in S.ALL_WAVES)
    commas(n) = n < 10^4 ? string(n) : replace(string(n), r"(?<=\d)(?=(\d{3})+$)" => ",")
    calls(m, w) = commas(round(Int, S.price(data, m, w, 2)))
    four(x) = (y = round(x; sigdigits = 4); y < 1000 ? string(y) : commas(Int(y)))
    etd, k, dk, dp, rk = string.((ETDRK43(), Krogstad43(), DingKang43(), LawsonDP54(), LawsonRK43()))
    a, b = S.score(data, etd, 2), S.score(data, k, 2)
    @test a.wave == b.wave == :disturbed_train
    train = Dict(string(m) => p for (m, p) in zip(S.TRAIN_METHODS, eachrow(S.train_prices())))
    @test all(m -> allequal(round.(Int, train[m])), (etd, k, dk))
    travelling(m) = commas(round(Int, first(train[m])))
    growth(m) = round(last(train[m]) / first(train[m]); digits = 2)
    fronts = S.read_runs(:carried_bore, S.result_file(:carried_bore_1153); n = 1153)
    fine = Dict(r.method => r[3] for r in cost_at(fronts, 1e-6))
    @test all(m -> round(Int, fine[m]) == round(Int, S.price(data, m, :carried_bore, 2)), (etd, k))
    for phrase in ("the worst cost of `$etd` is $(S.number(a.worst)) times",
                   "is $(S.number(b.worst)) for `$k`",
                   "a gap of $(round(100(a.worst / b.worst - 1); sigdigits = 2))% leaves")
        @test occursin(phrase, text)
    end
    for phrase in ("round to $(calls(etd, :carried_bore)) for `$etd` and $(calls(k, :carried_bore)) for `$k`",
                   "`$etd` needs about $(calls(etd, :disturbed_train)) calls on this wave, `$dk` needs $(calls(dk, :disturbed_train)) and `$dp` needs $(calls(dp, :disturbed_train))",
                   "round to $(travelling(etd)) calls for `$etd`, $(travelling(k)) for `$k` and $(travelling(dk)) for `$dk`",
                   "a factor of $(growth(dp)) for `$dp` and $(growth(rk)) for `$rk`")
        @test occursin(phrase, scores)
    end
    for (title, w) in ("Soliton" => :soliton, "Bound state" => :bound_state, "Breather" => :breather, "Undamped sea" => :turbulence,
                       "Travelling train" => :cnoidal, "Disturbed train" => :disturbed_train, "Overtaking waves" => :overtaking)
        @test occursin("| $title | $(four(S.price(data, "Relaxation(LawsonDP54())", w, 2))) |", versions)
    end
    @test S.price(data, string(GeneralizedLawson(LawsonDP54(), 1)), :soliton, 2) ≈ S.price(data, string(GeneralizedLawson()), :soliton, 2) rtol = 0.02
end

@testset "the defaults described in the guide" begin
    w = wave(:cnoidal)
    @test TimeStepper(w.problem, w.initial).method == ETDRK43()
    decay = SemilinearProblem((rate, u, t) -> (rate .= -u .^ 2))
    @test TimeStepper(decay, [1.0]).method == LawsonDP54()
    @test :disturbed_train in S.FAMILIES[3]
    for name in (:focusing_sea, :defocusing_sea)
        @test name in S.FAMILIES[2]
        @test S.methods_for(wave(name)) == S.methods_for(wave(:damped_turbulence))
    end
    for name in S.ALL_WAVES, rtol in (1e-3, 1e-6)
        w = wave(name)
        @test_logs min_level=Base.CoreLogging.Warn evolve!(deepcopy(w.initial), w.problem, w.duration; rtol)
    end
end

@testset "the worst wave can reverse the mean ranking" begin
    dp, g, fixed = string.((LawsonDP54(), GeneralizedLawson(), equal_steps(LawsonDP54())))
    # DP costs twice the local best everywhere. Generalized Lawson is
    # cheaper on average but much more expensive on the carried front.
    cost(x) = (x,x,x,missing)
    function example(w)
        p = Dict(dp => cost(2.), g => cost(w == :carried_bore ? 9. : 1.), fixed => cost(1.))
        return (; prices = p, best = (1.,1.,1.,Inf))
    end
    data = Dict(w => example(w) for w in S.ALL_WAVES)
    a = S.advice(data)
    @test a.winner == dp
    @test a.overall.worst == 2 && a.overall.wave == :soliton
    @test S.score(data,g,2).mean ≈ 9^(1/15)
    @test S.score(data,g,2).wave == :carried_bore
    @test first(S.order(data,2,:carried_bore)) == g
    @test last(a.families).best == dp && last(a.families).gain == 1.0
    @test first(a.families).best == g && first(a.families).gain ≈ 2
    @test occursin("Start with `LawsonDP54()`",sprint(S.guide,data))
    @test occursin("50.0% saved",sprint(S.guide,data))
    # A saving smaller than ten per cent keeps the overall choice in that family.
    small_gain = deepcopy(data)
    for w in S.FAMILIES[1]
        small_gain[w].prices[g] = cost(1.85)
    end
    @test first(S.advice(small_gain).families).best == dp
    nearby = deepcopy(data)
    for r in values(nearby)
        r.prices[string(ETDRK43())] = cost(1.04)
        r.prices[string(Krogstad43())] = cost(1.03)
    end
    page = sprint(S.guide,nearby)
    @test occursin("Start with `ETDRK43()`",page)
    @test occursin("all three local tolerances",page)
    @test occursin("Start with `Krogstad43()`",sprint(S.guide,nearby,nothing))
    reverse_costs = [(; method = string(m), rtol = t, calls = fill(m == ETDRK43() ? 3 : 2, 4))
                     for (m,t) in S.LONG_JOBS]
    @test S.advice(nearby,reverse_costs).decision == string(Krogstad43())
    @test occursin("Krogstad43()` used fewer calls",sprint(S.guide,nearby,reverse_costs))
    first(reverse_costs).calls .= 1
    @test isnothing(S.advice(nearby,reverse_costs).decision)
    @test occursin("are 1.04 and 1.03",page)
    @test occursin("below ten per cent",page)
    nearby[:soliton].prices[string(ETDRK43())] = cost(1.1 * 1.03)
    @test S.advice(nearby).winner == string(Krogstad43())
    nearby[:soliton].prices[string(ETDRK43())] = cost(1.04)
    nearby[:soliton].prices[string(Krogstad43())] = cost(1.3)
    @test occursin("Start with `ETDRK43()`",sprint(S.guide,nearby))
    @test !occursin("below ten per cent",sprint(S.guide,nearby))
    data[:carried_bore].prices[g] = cost(1.)
    @test occursin("Start with `GeneralizedLawson(LawsonDP54(), 2)`",sprint(S.guide,data))
    # A missing target brings back the dash note.
    partial = Dict{Symbol,Any}(deepcopy(data))
    partial[:soliton] = (; prices = Dict{String,Any}(partial[:soliton].prices..., dp => (2., 2., missing, missing)), best = partial[:soliton].best)
    @test occursin("A dash marks an unconfirmed target.", sprint(S.guide, partial))
    delete!(data[:carried_bore].prices,g)
    @test S.advice(data).winner == dp
    @test ismissing(S.score(data,g,2).worst)
    @test ismissing(S.score(data,dp,4).worst)
    delete!(data[:steady_train].prices,dp)
    @test isnothing(S.advice(data))
    @test !occursin("Start with",sprint(S.guide,data))
end

@testset "the guide names only candidates, writes degrees and explains Serre and finer grids" begin
    data = Dict(w => S.read_wave(w) for w in S.ALL_WAVES)
    runs = S.read_long_train()
    a = S.advice(data, runs)
    for (f, group) in zip(a.families, S.FAMILIES)
        @test f.best in S.candidates
        winner_mean = S.score(data, a.winner, 2, (group,)).mean
        @test f.best == a.winner || f.mean <= 0.9 * winner_mean
    end
    @test a.families[3].best == a.winner
    @test a.families[4].best == string(LawsonDP54())
    page = read(joinpath(S.RESULTS, "README.md"), String)
    @test !occursin("GeneralizedLawson()", page)
    @test !occursin("A dash marks an unconfirmed target", page)
    @test occursin("phase_ratio", page)
    @test occursin("Serre waves", page) && occursin("almost freely", page)
    @test occursin("travelling train", page) && occursin("finer grids", page)
end

module RunnerCheck
include("../comparisons/time_steppers.jl")
end

@testset "repeating the comparison writes safely to a separate folder" begin
    o = RunnerCheck.parse_options(String[])
    @test o.processes == 2 && isnothing(o.out) && !o.replace
    sample_out = joinpath(tempdir(), "wwb_out")
    o2 = RunnerCheck.parse_options(["--processes=4", "--out=$sample_out", "cnoidal"])
    @test o2.processes == 4 && o2.out == abspath(sample_out) && o2.waves == [:cnoidal]
    @test_throws ArgumentError RunnerCheck.parse_options(["--processes=0"])
    @test_throws ArgumentError RunnerCheck.parse_options(["--out=$(S.RESULTS)"])
    @test_throws ArgumentError RunnerCheck.parse_options(["--out=$(S.RESULTS)/"])
    @test_throws ArgumentError RunnerCheck.parse_options(["--train", "cnoidal"])
    @test_throws ArgumentError RunnerCheck.parse_options(["--out=$sample_out", "--replace"])
    mktempdir() do dir
        RunnerCheck.refine_train(65; out = dir)
        res = RunnerCheck.compare_with_saved(dir; io = devnull)
        @test res.files == 1 && res.rows > 0 && res.missing_rows == res.extra_rows == 0
        @test res.fail_diffs == 0
        f = RunnerCheck.result_file("cnoidal_65", dir)
        fresh = S.read_runs(:cnoidal, f; n = 65)
        saved = S.read_runs(:cnoidal, S.result_file("cnoidal_65"); n = 65)
        @test length(fresh) == length(saved) == res.rows
        @test all(r -> r.automatic && isempty(r.failure) && r.evaluations > 0 &&
                       isfinite(r.error) && r.error >= 0, fresh)

        # A last-bit change in the input Fourier coefficients can change the
        # adaptive steps of both Lawson pairs and move a trial across the goal.
        # Require two confirmed hits for every method on every processor.
        goal = 1e-6
        for m in S.TRAIN_METHODS
            a = filter(r -> r.method == string(m), fresh)
            b = filter(r -> r.method == string(m), saved)
            @test [r.setting for r in a] == [r.setting for r in b]
            @test a[end-1].error <= goal && a[end].error <= goal
            if Sys.ARCH === :x86_64 || !(m isa Union{LawsonDP54, LawsonRK43})
                @test [r.evaluations for r in a] == [r.evaluations for r in b]
                @test [r.error <= goal for r in a] == [r.error <= goal for r in b]
            end
        end
        # Compare the complete ranking and the guide's ten per cent cost margin.
        actual, expected = cost_at(fresh, goal), cost_at(saved, goal)
        @test [r.method for r in actual] == [r.method for r in expected]
        @test all(0.9 * s[3] <= r[3] <= 1.1 * s[3] for (r,s) in zip(actual, expected))

        # A local rerun must still reproduce every byte.
        baseline = mktempdir(dir)
        RunnerCheck.refine_train(65; out = baseline)
        @test read(f) == read(RunnerCheck.result_file("cnoidal_65", baseline))
        # Perturb one error and one count to verify mismatch reporting.
        lines = readlines(f)
        cols = split(lines[2], ',')
        cols[4] = string(nextfloat(parse(Float64, cols[4])))
        cols[5] = string(parse(Int, cols[5]) + 1)
        lines[2] = join(cols, ',')
        write(f, join(lines, '\n') * "\n")
        res2 = RunnerCheck.compare_with_saved(dir, baseline; io = devnull)
        @test res2.err_diffs == 1
        @test res2.eval_diffs == 1 && res2.max_eval_diff == 1
    end
end
end
