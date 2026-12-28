# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# The guide uses the same unrounded scores as ranking.md. To redraw only
# the figure from its three CSV files, run this file with --project=comparisons.
if abspath(PROGRAM_FILE) == @__FILE__
    include("methods.jl")
end

function label(m)
    endswith(m, " with equal steps") && return "equal_steps(" * first(split(m," with")) * ")"
    return m
end

function guide(io, data, runs = read_long_train())
    println(io, """
    <!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

    # Choosing a time stepper

    Compare calls to the nonlinear term at a final relative error of **10⁻⁶**.
    A ratio of two means twice the work of the cheapest method for that wave.
    See [every method’s mean, worst ratio and worst wave](ranking.md).
    """)
    choice = advice(data, runs)
    if isnothing(choice)
        println(io,"The available results do not support a default. Complete the sweep before choosing.")
        return
    end
    (; winner, overall, families, close, decision) = choice
    println(io,"**Across all waves.** Start with `",label(winner),"`. Its mean ratio is ",
        number(overall.mean)," and its worst is ",number(overall.worst)," on `",overall.wave,"`.")
    etd, k = string.(EXPONENTIAL_PAIRS)
    a, b = score(data,etd,2).worst, score(data,k,2).worst
    if !ismissing(a) && !ismissing(b)
        println(io,"The worst ratios for `$etd` and `$k` are ",number(a)," and ",number(b),".")
    end
    if close
        gap = round(100 * (max(a,b)/min(a,b) - 1); sigdigits = 2)
        println(io,"The gap of $gap% is below ten per cent, so the short tests leave the two pairs tied.")
        if isnothing(decision)
            println(io,"The long train supplies no decision, so the first recommendation follows the table order.")
        else
            println(io,"On the [long train](ranking.md#which-pair-costs-less-on-the-long-train), ",
                "`$decision` used fewer calls at all three local tolerances.")
        end
    end
    if all(w -> haskey(data[w].prices, string(DingKang43())), ALL_WAVES)
        println(io, "After the start the method `DingKang43()` saves one evaluation in each step that it chooses itself. Its estimate can be blind, ",
            "even for a force without explicit time dependence, so it is an option and cannot lead.")
    end
    default_linear = TimeStepper(wave(:cnoidal).problem, wave(:cnoidal).initial).method
    default_plain = TimeStepper(SemilinearProblem((r, u, t) -> (r .= zero(u))), [0.0]).method
    println(io, "With no method specified, `evolve!` uses `$default_linear` with a linear part and `$default_plain` without one.\n")
    println(io, "**Within each family.** Only general adaptive candidates compete. Another method replaces `", label(winner),
        "` only when it saves at least ten per cent in mean calls over that family. Each worst ratio uses the cheapest solver")
    println(io, "on that particular wave. A family winner need not win on every wave. Treat differences smaller than ten per cent as inconclusive.\n")
    for f in families
        if f.best == winner
            println(io, "**", f.title, ".** Keep `", label(winner), "` (no other general adaptive candidate saves at least ten per cent). The mean is ",
                number(f.mean), " and the worst ratio is ", number(f.worst), " on `", f.wave, "`.\n")
        else
            saving = round(100 * (1 - 1/f.gain); digits = 1)
            println(io, "**", f.title, ".** The family winner is `", label(f.best), "`. The mean is ", number(f.mean),
                " (", saving, "% saved). The worst ratio is ", number(f.worst), " on `", f.wave, "`.\n")
        end
    end
    # Show the three exponential pairs, plain DP54 and the family winners
    # when available. Leave the complete list to the ranking.
    columns = unique([winner, etd, k, string(DingKang43()), string(DP54), (f.best for f in families)...])
    width = max(6, length(columns))
    append!(columns, string.((GeneralizedLawson(), equal_steps(DP54), LawsonTsit54())))
    filter!(m -> any(w -> haskey(data[w].prices,m), ALL_WAVES), unique!(columns))
    columns = first(columns, width)
    has_dash = any(ismissing(price(data, m, w, j)) for m in columns, w in ALL_WAVES, j in 1:3) ||
               any(ismissing(score(data, m, 2).worst) for m in columns)
    println(io, "Read each cell as estimated calls at **10⁻³ / 10⁻⁶ / 10⁻⁹**, rounded to whole calls.")
    println(io, (has_dash ? "A dash marks an unconfirmed target. " : ""), "The final two rows compare all waves at 10⁻⁶.")
    println(io, "Select a wave for the measured settings.\n")
    count_at(p) = ismissing(p) ? "–" : string(round(Int,p))
    cell(m,w) = join((count_at(price(data,m,w,j)) for j in 1:3), " / ")
    row(xs...) = println(io, "| ", join(xs, " | "), " |")
    row("Wave", label.(columns)...)
    row(fill("---", length(columns)+1)...)
    for w in ALL_WAVES
        row("[$w]($(basename(result_file(w))))", (cell(m,w) for m in columns)...)
    end
    scores = [score(data,m,2) for m in columns]
    row("Mean ratio", (number(s.mean) for s in scores)...)
    row("Worst ratio and wave", (ismissing(s.worst) ? "–" : "$(number(s.worst)) on `$(s.wave)`" for s in scores)...)
    println(io, """

    On a wave of your own, compute `phase_ratio(u, w.problem, t)` on a typical state to see whether the force turns with the free waves, and follow the rule in the [README](../../README.md#which-method-should-i-try).
    On the Serre waves the modes travel almost freely. The modified and the generalized methods then use no polynomial and make the calls of `LawsonDP54()`.
    The first two seas start with random phases, and the other two start after 1000 units of forcing and damping.
    Check the finer grids before committing to a Lawson method on a stiff dispersive problem: compare the [travelling train on three grids](ranking.md#what-happens-when-we-refine-the-travelling-train),
    the [disturbed train](ranking.md#what-changes-when-the-train-is-disturbed)
    and the [carried bore on two grids](ranking.md#does-refining-the-carried-bore-cost-extra-evaluations), alongside the elapsed timings in the [full ranking](ranking.md).""")
    prices = train_prices()
    if !isnothing(prices)
        by_name = Dict(string(m) => prices[i, :] for (i, m) in pairs(TRAIN_METHODS))
        lead = haskey(by_name, winner) && winner != string(DP54) ? winner : etd
        if haskey(by_name, lead) && haskey(by_name, string(DP54))
            g_lead = round(last(by_name[lead]) / first(by_name[lead]); digits = 2)
            g_dp = round(last(by_name[string(DP54)]) / first(by_name[string(DP54)]); digits = 2)
            println(io, "From ", first(TRAIN_GRIDS), " to ", last(TRAIN_GRIDS),
                " points on the travelling train, calls at 10⁻⁶ grow by a factor of ", g_lead,
                " for `", label(lead), "` and ", g_dp, " for `", label(string(DP54)), "`.")
        end
    end
    println(io, "A small final error on one grid cannot certify the trajectory or spatial resolution.")
end

# Read each grid separately. Match by method name, never by CSV row order.
# A partial sweep must not produce a line through a missing measurement.
function train_prices()
    columns = map(TRAIN_GRIDS) do n
        rows = read_runs(:cnoidal, result_file("cnoidal_$n"); n)
        isnothing(rows) && return nothing
        costs = Dict(r.method => r[3] for r in cost_at(rows, 1e-6))
        [get(costs, string(m), missing) for m in TRAIN_METHODS]
    end
    any(isnothing, columns) && return nothing
    prices = hcat(columns...)
    return any(ismissing, prices) ? nothing : prices
end

# Use true logarithmic coordinates, even for the nearly doubled odd grids.
# Opposite triangles separate the two nearly coincident exponential pairs.
function draw_train(prices)
    x(n) = 125 + 435 * log(n/65) / log(257/65)
    y(c) = 417 - 337 * log(c/3000) / log(1e6/3000)
    colours = ("#17365D", "#8E2A3F", "#007F86", "#B66A19", "#6E4B9E")
    dashes = ("none", "8 5", "none", "12 5 2 5", "3 4")
    markers = ("""<path d="M0 0 L-5 -6 H5 Z"/>""", """<path d="M0 0 L-5 6 H5 Z"/>""",
               """<circle r="4.5"/>""", """<path d="M0 -5 L5 0 L0 5 L-5 0 Z"/>""", """<rect x="-3" y="-3" width="6" height="6"/>""")
    open(joinpath(RESULTS, "cnoidal.svg"), "w") do io
        println(io, """
        <!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
        <svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 850 500" width="850" height="500" role="img" aria-labelledby="title desc">
        <title id="title">Travelling Korteweg–de Vries train at time five</title>
        <desc id="desc">Both axes are logarithmic. The key gives the ratio of evaluations on 257 points to those on 65 points.</desc>
        <rect width="850" height="500" fill="white"/>
        <g font-family="STIX Two Text, DejaVu Serif, serif" fill="#1C1C1C" font-size="17">
        <text x="425" y="35" text-anchor="middle" font-size="21">Travelling train at time 5, relative error 10⁻⁶</text>
        <text x="342" y="480" text-anchor="middle">Grid points</text>
        <text transform="translate(24 249) rotate(-90)" text-anchor="middle">Nonlinear evaluations</text>
        <text x="615" y="122" font-size="16" fill="#5C6670">Ratio of calls, 257 to 65</text>""")
        for c in (3000, 10000, 30000, 100000, 300000, 1000000)
            label = c == 1000000 ? "1 000 000" : "$(c ÷ 1000) 000"
            println(io, """<path d="M105 $(y(c)) H580" stroke="#C7CDD4"/>
            <text x="96" y="$(y(c)+6)" text-anchor="end" font-size="15">$label</text>""")
        end
        for n in TRAIN_GRIDS
            println(io, """<path d="M$(x(n)) 80 V417" stroke="#C7CDD4" stroke-dasharray="3 4"/>
            <text x="$(x(n))" y="445" text-anchor="middle">$n</text>""")
        end
        for (i,m) in pairs(TRAIN_METHODS)
            costs = prices[i,:]
            points = join(("$(x(n)),$(y(c))" for (n,c) in zip(TRAIN_GRIDS,costs)), " ")
            ratio = round(last(costs)/first(costs); digits = 2)
            key = 165 + 59*(i-1)
            println(io, """<g fill="$(colours[i])">
            <g fill="none" stroke="$(colours[i])" stroke-width="2.3" stroke-dasharray="$(dashes[i])">
            <polyline points="$points"/><path d="M615 $key h42"/></g>
            <g transform="translate(636 $key)">$(markers[i])</g>
            <text x="670" y="$(key+5)">$m</text>
            <text x="670" y="$(key+25)" font-size="15" fill="#5C6670">$ratio ×</text>""")
            for (n,c) in zip(TRAIN_GRIDS,costs)
                # The two Lawson points are only six pixels apart on the finest grid.
                scale = n == last(TRAIN_GRIDS) && m in (DP54, LawsonRK43()) ? 0.55 : 1.0
                println(io, """<g transform="translate($(x(n)) $(y(c))) scale($scale)"><title>$n points, $(round(Int,c)) calls</title>$(markers[i])</g>""")
            end
            println(io, "</g>")
        end
        println(io, "</g></svg>")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    prices = train_prices()
    isnothing(prices) && error("missing train costs, run comparisons/time_steppers.jl --train first")
    draw_train(prices)
end
