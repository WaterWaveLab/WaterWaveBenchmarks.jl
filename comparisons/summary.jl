# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Rebuild the reports alone with julia --project=comparisons comparisons/summary.jl.
module Summary
include("methods.jl")

# Only adaptive methods available on every wave compete for the general
# recommendation. A method with a restriction still sets the local minimum.
reason(m) = m isa WaterWaveBenchmarks.WithEqualSteps ? "Equal steps" :
            m isa DingKang43 ? "An estimate that can be blind" :
            !has_error_estimate(m) ? "No error estimate" :
            m isa OptimizedLawson ? "Needs a diagonal linear part" :
            m isa Relaxation ? "Needs a conserved quadratic quantity" :
            m in UNDAMPED_WAVE ? "Backward stages on damped waves" : ""

const names = collect(string.(METHODS))
const candidates = [string(m) for m in METHODS if isempty(reason(m))]
const codes = Dict(zip(candidates, ("BS", "RK", "DP", "Ts", "V6", "Heun", "K", "ETD", "M0", "M1", "M2", "G1", "G2")))
const measures = ("Calls 10⁻³", "Calls 10⁻⁶", "Calls 10⁻⁹", "Seconds 10⁻⁶")
number(x) = ismissing(x) ? "–" : string(round(x; sigdigits = 4))
geometric(x) = exp(sum(log, x) / length(x))

# Keep the three call counts and one timing in the order of measures.
# Always determine the best cost before leaving a wave out of the ranking.
function read_wave(name)
    runs = read_runs(name)
    isnothing(runs) && return nothing
    seconds = Dict(r.method => r[3] for r in cost_at(runs, 1e-6; cost = :seconds))
    prices = Dict(r.method => (r[3],r[4],r[5],seconds[r.method]) for r in cost_at(runs, GOALS...))
    best = ntuple(j -> minimum((p[j] for p in values(prices) if !ismissing(p[j])); init = Inf), 4)
    isfinite(best[2]) || return nothing
    return (; prices, best, reference = first(runs))
end

function price(data,m,w,j)
    r = data[w]
    return isnothing(r) || !haskey(r.prices,m) ? missing : r.prices[m][j]
end

# Compare with the cheapest solver on the same wave, at the same accuracy.
# A missing price disqualifies a method over the requested set of waves.
function score(data,m,j,groups = FAMILIES)
    means = Float64[]
    worst, worst_wave = -Inf, :none
    for group in groups
        isempty(group) && continue
        ratios = Float64[]
        for w in group
            p = price(data,m,w,j)
            ismissing(p) && return (; mean = missing, worst = missing, wave = w)
            ratio = p / data[w].best[j]
            push!(ratios, ratio)
            if ratio > worst
                worst, worst_wave = ratio, w
            end
        end
        push!(means, geometric(ratios))
    end
    return (; mean = geometric(means), worst, wave = worst_wave)
end

# Minimise the worst ratio for general use. Break exact ties by the mean,
# then the code. A family can also use fixed steps and specialist solvers.
function order(data,j,omit = nothing)
    groups = [filter(!=(omit), f) for f in FAMILIES]
    key(s,m) = (coalesce(s.worst,Inf), coalesce(s.mean,Inf), codes[m])
    return sort(candidates; by = m -> key(score(data,m,j,groups),m))
end

# Bring each run into time order. Only complete runs can settle a tie.
function read_long_train(file = LONG_FILE)
    isfile(file) && filesize(file) > 0 || return nothing
    data, header = readdlm(file, ','; header = true)
    bad() = error("invalid long train data in $file, rerun comparisons/long_train.jl")
    vec(header) == split("method,rtol,time,calls,error,shape,disturbance,harmonic,smallest,largest", ',') || bad()
    jobs = [LONG_JOBS; (DP54, 1e-6)]
    runs = NamedTuple[]
    for (m, tol) in jobs
        rows = data[(data[:,1] .== string(m)) .& (data[:,2] .== tol), :]
        isempty(rows) && m == DP54 && continue
        size(rows,1) == 4 || bad()
        rows = rows[sortperm(rows[:,3]), :]
        rows[:,3] == 512:512:2048 || bad()
        all(x -> x isa Real && isfinite(x) && x >= 0, rows[:,4:end]) || bad()
        all(x -> isinteger(x) && x > 0, rows[:,4]) || bad()
        all(0 .< rows[:,9] .<= rows[:,10]) || bad()
        push!(runs, (; method = string(m), rtol = tol, calls = Int.(rows[:,4]),
                     error = rows[end,5], shape = rows[end,6], disturbance = maximum(rows[:,7])))
    end
    4length(runs) == size(data,1) || bad()
    return runs
end

# Compare total work at each common local tolerance. A split result
# or absent evidence gives no preference over the short comparison.
function long_ratios(runs)
    a, b = string.(EXPONENTIAL_PAIRS)
    total(m,t) = sum(only(r.calls for r in runs if r.method == m && r.rtol == t))
    return [total(b,t) / total(a,t) for t in TRAIN_TOLERANCES]
end

function long_winner(runs)
    isnothing(runs) && return nothing
    ratios = long_ratios(runs)
    a, b = string.(EXPONENTIAL_PAIRS)
    return all(>(1), ratios) ? a : all(<(1), ratios) ? b : nothing
end

function advice(data, runs = read_long_train())
    ordered = order(data,2)
    leader = first(ordered)
    least = score(data,leader,2).worst
    ismissing(least) && return nothing
    pair = string.(EXPONENTIAL_PAIRS)
    close = leader in pair && all(m -> coalesce(score(data,m,2).worst, Inf) < 1.1least, pair)
    decision = close ? long_winner(runs) : nothing
    winner = something(decision, leader)
    overall = score(data,winner,2)
    families = map(FAMILY_NAMES, FAMILIES) do title, group
        scores = Dict(m => score(data, m, 2, (group,)) for m in candidates)
        key(s, m) = (coalesce(s.mean, Inf), coalesce(s.worst, Inf), codes[m])
        best = argmin(m -> key(scores[m], m), candidates)
        gain = scores[winner].mean / scores[best].mean
        if ismissing(gain) || scores[best].mean > 0.9 * scores[winner].mean
            best, gain = winner, 1.0
        end
        (; title, best, gain, scores[best]...)
    end
    return (; winner, overall, families, close, decision)
end

function refinement(io, data)
    fine = read_runs(:carried_bore, result_file(:carried_bore_1153); n = 1153)
    isnothing(fine) && return
    println(io, """
    ## Does refining the carried bore cost extra evaluations?

    The initial front is already resolved on 577 points. The second grid doubles the
    largest wavenumber. Both columns estimate calls at 10⁻⁶. The fine grid is a
    [separate check](time_steppers_carried_bore_1153.csv) outside the ranking.

    | Method | 577 points | 1153 points | Fine / coarse |
    | --- | --- | --- | --- |\
    """)
    for r in cost_at(fine,1e-6)
        c = price(data,r.method,:carried_bore,2)
        println(io,"| `$(r.method)` | ",number(c)," | ",number(r[3])," | ",number(r[3]/c)," |")
    end
    println(io)
end

# This separate experiment uses the exact wave. The 65-point row of the
# ranking instead uses the common numerical reference and its usual budget.
function train_refinement(io)
    println(io,"## What happens when we refine the travelling train?\n")
    prices = train_prices()
    if isnothing(prices)
        println(io,"The travelling train needs all three grids. Run `comparisons/time_steppers.jl --train`.\n")
        return
    end
    draw_train(prices)
    println(io, """
    The train travels at unit speed. Doubling the largest wavenumber makes
    the fastest linear oscillation eight times as fast. We count nonlinear
    calls at relative error 10⁻⁶ against the exact profile at `t = 5`.
    This separate check allows five million calls per trial because the
    finer grids can exceed the ranking budget. Select a grid for its settings.

    ![Calls against grid points on logarithmic axes](cnoidal.svg)
    """)
    links = ["[$n points]($(basename(result_file("cnoidal_$n"))))" for n in TRAIN_GRIDS]
    println(io,"| Method | ",join(links," | ")," |")
    println(io,"| --- | --- | --- | --- |")
    for (i,m) in pairs(TRAIN_METHODS)
        println(io,"| `$m` | ",join(round.(Int,prices[i,:])," | ")," |")
    end
    println(io,"\nThe key compares the finest grid with the coarsest. Each call itself costs more on a finer grid.\n")
end

function disturbed_refinement(io)
    println(io, """
    ## What changes when the train is disturbed?

    The first five harmonics of the travelling train receive a disturbance.
    The first receives one tenth of its magnitude. Each successive disturbance
    is half as large, with phase j² radians for harmonic j at the first of the
    65 points. The negative modes receive the conjugates. The finer grids carry
    the same wave, so the methods alone make the rows differ. Only the 65-point
    grid enters the ranking.

    Each cell gives calls at **10⁻³ / 10⁻⁶ / 10⁻⁹** at time five against the
    numerical reference on that grid. The difference compares two reference
    integrations. A dash means that a target was unconfirmed.
    """)
    println(io, "| Points | Difference | ", join(("`$m`" for m in DISTURBED_METHODS), " | "), " |")
    println(io, "|", repeat(" --- |", 2 + length(DISTURBED_METHODS)))
    count_at(x) = ismissing(x) ? "–" : string(round(Int, x))
    for n in TRAIN_GRIDS
        file = result_file(n == first(TRAIN_GRIDS) ? :disturbed_train : "disturbed_train_$n")
        rows = read_runs(:disturbed_train, file; n)
        isnothing(rows) && continue
        costs = Dict(r.method => join((count_at(r[i]) for i in 3:5), " / ") for r in cost_at(rows, GOALS...))
        cells = (get(costs, string(m), "–") for m in DISTURBED_METHODS)
        println(io, "| [$n]($(basename(file))) | ", number(first(rows).difference), " | ", join(cells, " | "), " |")
    end
    println(io)
end

function long_comparison(io, runs)
    println(io, "## Which pair costs less on the long train?\n")
    if isnothing(runs)
        println(io, "Run `comparisons/long_train.jl` to compare the three pairs.\n")
        return
    end
    println(io, """
    We follow the exact travelling train on 65 points to time 2048, about 552 periods.
    Calls are in millions per 512 time units. The errors compare the final state with
    the exact wave before and after the best translation. The last column gives the
    largest absolute difference in modes 6 to 32 after alignment at any of the four
    endpoints. The [slice data](long_train.csv) also give the range of accepted steps.

    | Method | Local tolerance | Calls in successive slices | Total | Final error | After translation | Modes 6 to 32 |
    | --- | ---: | --- | ---: | ---: | ---: | ---: |""")
    millions(n) = round(n / 1e6; sigdigits = 3)
    for r in runs
        println(io, "| `$(r.method)` | ", r.rtol, " | ", join(millions.(r.calls), " / "), " | ",
                millions(sum(r.calls)), " | ", number(r.error), " | ", number(r.shape), " | ", number(r.disturbance), " |")
    end
    winner = long_winner(runs)
    println(io)
    if !isnothing(winner)
        other = only(filter(!=(winner), string.(EXPONENTIAL_PAIRS)))
        ratios = long_ratios(runs)
        lo, hi = extrema(max.(ratios, 1 ./ ratios))
        println(io, "At the same local tolerance, `$other` takes ", round(lo; sigdigits = 3),
                " to ", round(hi; sigdigits = 3), " times as many calls as `$winner`.")
    end
    println(io, "Translation removes the contribution of a uniform phase shift to the final error.\n")
end

function summary(io, data, runs = read_long_train())
    absent = filter(w -> isnothing(data[w]), ALL_WAVES)
    ordered = order(data,2)
    row(xs...) = println(io, "| ", join(xs, " | "), " |")
    function header(xs...)
        row(xs...)
        row(fill("---", length(xs))...)
    end
    println(io, """
    <!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

    # What does a given final relative error cost?

    Each entry gives the **geometric mean / worst ratio and wave**. A ratio of two
    means twice the cost of the cheapest solver on that wave, including specialists
    and fixed steps. Each family has equal weight in the mean. Its waves share that
    weight equally. A dash names the first wave lacking a confirmed price.
    Treat differences below ten per cent as inconclusive.

    The table orders general adaptive methods by their worst ratio in calls at 10⁻⁶.
    An exact tie favours the smaller mean, then the code. The [guide](README.md)
    starts with the leader unless the long train breaks a tie. When `$(EXPONENTIAL_PAIRS[1])` and `$(EXPONENTIAL_PAIRS[2])` both lie less than ten per cent above
    the best ratio and one leads, the [long train](#which-pair-costs-less-on-the-long-train)
    decides if one uses fewer calls at every tolerance. This adds no wave to
    the ranking. Within a family the guide compares only general adaptive candidates
    and leaves the overall choice only when another candidate saves at least ten per cent in mean calls.

    The error is relative to the final reference on the same grid. An estimate
    requires two hits after the last miss and success on every finer finished trial.
    A breakdown counts as a miss. Budget stops are excluded. The limit is
    five million calls for the disturbed train and 200,000 for each other ranked wave.
    Interpolation uses logarithms between the last miss and next hit for finite
    positive errors and increasing costs. Otherwise the observed hit supplies the cost.
    Only the neighbours needed for 10⁻⁶ were timed, in isolation after the sweep.
    Seconds give the shorter of two runs after warm-up, with one run enough if it
    took at least half a second.
    """)
    isempty(absent) || println(io, "Results are missing for ", join(absent, ", "), ". No overall score is available.\n")
    function entry(m,j,groups)
        s = score(data,m,j,groups)
        ismissing(s.mean) && return "– on `$(s.wave)`"
        return "$(number(s.mean)) / $(number(s.worst)) on `$(s.wave)`"
    end
    header("Code","Candidate", measures...)
    for m in ordered
        row(codes[m], "`$m`", (entry(m,j,FAMILIES) for j in 1:4)...)
    end
    println(io, "\n## Fixed steps and specialist methods\n")
    println(io, "Each row covers only the waves this method can serve. Compare rows with the same coverage.\n")
    coverage = Dict(w => string.(methods_for(wave(w))) for w in ALL_WAVES)
    header("Method", "Waves", measures..., "Restriction")
    for method in METHODS
        m = string(method)
        m in candidates && continue
        groups = [filter(w -> m in coverage[w], f) for f in FAMILIES]
        row("`$m`",sum(length,groups),(entry(m,j,groups) for j in 1:4)...,reason(method))
    end
    println(io)
    refinement(io,data)
    train_refinement(io)
    disturbed_refinement(io)
    long_comparison(io, runs)
    println(io, "## How the order changes when one wave is left out\n")
    println(io, "Read from smallest to largest worst ratio. Only candidates reaching every retained wave appear.\n")
    header("Omitted wave", measures...)
    for omit in (nothing, ALL_WAVES...)
        groups = [filter(!=(omit), f) for f in FAMILIES]
        ranking(j) = join([codes[m] for m in order(data,j,omit) if !ismissing(score(data,m,j,groups).worst)], " ")
        row(something(omit, "None"), ranking.(1:4)...)
    end
    for (j,unit) in ((2,"evaluations"), (4,"seconds"))
        println(io, "\n## Cost in $unit at 10⁻⁶\n")
        header("Wave","Lowest", (codes[m] for m in ordered)...)
        for w in ALL_WAVES
            r = data[w]
            best = isnothing(r) || !isfinite(r.best[j]) ? missing : r.best[j]
            row(w,number(best), (number(price(data,m,w,j)) for m in ordered)...)
        end
    end
    println(io,"\n## Other methods at 10⁻⁶, in evaluations\n")
    header("Method", ALL_WAVES...)
    for m in names
        m in candidates && continue
        row("`$m`", (m in coverage[w] ? number(price(data,m,w,2)) : "" for w in ALL_WAVES)...)
    end
    println(io, "\n## Reference solutions\n\nThe two integrations differ by the relative distances below. Agreement gives no error bound.\n")
    println(io, """
    On the film a 385-point calculation at time 30 agrees with the retained
    coefficients on 193 points to 8.14·10⁻¹². The extra modes have relative
    norm 2.19·10⁻⁹. The 10⁻⁹ ranking concerns the time error on each fixed grid.
    """)
    header("Wave", "Points", "Difference", "Distance to exact solution")
    for w in ALL_WAVES
        isnothing(data[w]) && continue
        r = data[w].reference
        row("[$w]($(basename(result_file(w))))", r.points, number(r.difference), number(r.distance_to_exact))
    end
end

include("guide.jl")
function generate()
    data = Dict(w => read_wave(w) for w in ALL_WAVES)
    runs = read_long_train()
    mkpath(RESULTS)
    open(io -> summary(io, data, runs), joinpath(RESULTS,"ranking.md"), "w")
    open(io -> guide(io, data, runs), joinpath(RESULTS,"README.md"), "w")
end
end

if abspath(PROGRAM_FILE) in (@__FILE__, joinpath(@__DIR__, "time_steppers.jl"))
    Summary.generate()
end
