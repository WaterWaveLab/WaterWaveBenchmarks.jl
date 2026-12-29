# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Multi-family minimax and equal-family-weight geometric-mean scoring
# (score_methods) and leave-one-out ranking stability (leave_one_out).

geom_mean(xs) = exp(sum(log, xs) / length(xs))

function prepare_pricing_data(table::Table, target_error::Real;
                              families = nothing, cost::Symbol = :evaluations,
                              candidates = nothing)
    prices = cost_at(table, target_error; cost)
    keycol = haskey(first(prices), :wave) ? :wave : :case
    P = Float64
    for row in prices
        val = row[3]
        if !ismissing(val)
            P = promote_type(P, typeof(float(val)))
        end
    end
    price_map = Dict{Tuple{Symbol,String},Union{P,Missing}}()
    all_cases = Symbol[]
    all_methods = String[]
    for row in prices
        c = getproperty(row, keycol)
        m = row.method
        k = (c, m)
        haskey(price_map, k) && throw(ArgumentError(
            "multiple priced rows exist for ($c, \"$m\"); filter the table to one grid, reference, precision and parameter set per case before scoring"))
        v = row[3]
        price_map[k] = ismissing(v) ? missing : convert(P, v)
        c in all_cases || push!(all_cases, c)
        m in all_methods || push!(all_methods, m)
    end
    fam_list = if families === nothing
        [string(c) => [c] for c in all_cases]
    else
        [(string(first(p)) => Symbol[Symbol(x) for x in last(p)]) for p in families]
    end
    !isempty(fam_list) || throw(ArgumentError("give at least one non-empty family"))
    all(p -> !isempty(last(p)), fam_list) || throw(ArgumentError("every family must contain at least one case"))
    ranked_cases = Symbol[]
    for (_, grp) in fam_list
        for c in grp
            c in all_cases || throw(ArgumentError("case :$c from families is absent from the table"))
            c in ranked_cases || push!(ranked_cases, c)
        end
    end
    best = Dict{Symbol,P}()
    for c in ranked_cases
        vals = [price_map[(c, m)] for m in all_methods if haskey(price_map, (c, m)) && !ismissing(price_map[(c, m)]) && isfinite(price_map[(c, m)]) && price_map[(c, m)] > 0]
        !isempty(vals) || throw(ArgumentError("no solver reached target error $target_error on case :$c"))
        best[c] = minimum(vals)
    end
    cand_list = if candidates === nothing
        sort(all_methods)
    else
        cs = unique(String[string(m) for m in candidates])
        !isempty(cs) || throw(ArgumentError("give at least one candidate method"))
        cs
    end
    return (; price_map, fam_list, ranked_cases, all_methods, best, cand_list, price_type = P)
end

function evaluate_candidate(price_map, best::Dict{Symbol,P}, method::String, groups) where {P<:AbstractFloat}
    means = P[]
    worst = P(-Inf)
    worst_case = :none
    for grp in groups
        isempty(grp) && continue
        ratios = P[]
        for c in grp
            p = get(price_map, (c, method), missing)
            if ismissing(p) || !isfinite(p) || !(p > 0)
                return (; mean_ratio = missing, worst_ratio = missing, worst_case = c)
            end
            r = p / best[c]
            isfinite(r) && r > 0 || throw(DomainError((p, best[c]),
                "cost ratio for ($c, \"$method\") is not finite and positive in $P; rescale costs or use wider precision"))
            push!(ratios, r)
            if r > worst
                worst = r
                worst_case = c
            end
        end
        gm = geom_mean(ratios)
        isfinite(gm) && gm > 0 || throw(DomainError(ratios,
            "geometric mean of cost ratios for \"$method\" is not finite and positive in $P"))
        push!(means, gm)
    end
    isempty(means) && return (; mean_ratio = missing, worst_ratio = missing, worst_case = :none)
    overall = geom_mean(means)
    isfinite(overall) && overall > 0 || throw(DomainError(means,
        "overall geometric mean for \"$method\" is not finite and positive in $P"))
    return (; mean_ratio = overall, worst_ratio = worst, worst_case)
end

"""
    score_methods(table, target_error; families = nothing,
                  cost = :evaluations, candidates = nothing,
                  threshold = 0.1)

Score methods across multiple benchmark cases grouped into `families` at
`target_error`, using the equal-family-weight geometric-mean and minimax
worst-ratio scoring rule built on work-precision pricing
([Hairer et al. (1993)](@cite:Hairer1993a), §II.10, pp. 249 to 253).

For each case `w`, every method's estimated price `C(m, w)` from
[`cost_at`](@ref) is divided by the smallest positive price `min_j C(j, w)`
across **all** methods present in `table` (including specialists or fixed-step
methods outside `candidates`). Each family contributes equally to the overall
geometric mean `mean_ratio`, and `worst_ratio` is the largest ratio across all
ranked cases. Candidates are ordered by smallest `worst_ratio`, breaking ties
by `mean_ratio` and then by method name. Within each family, a specialist
candidate replaces the overall `leader` only when it reduces that family's
geometric mean cost by at least `threshold` (default `0.1`, ten per cent).

Pass `families` as a collection of `"family name" => [:case1, :case2]` pairs;
when omitted, every case forms its own singleton family. Returns a `NamedTuple`
`(; ranking, families, leader, ratios)` where `ranking`, `families` and
`ratios` are [`Table`](@ref) values.

```jldoctest
julia> using WaterWaveBenchmarks

julia> t = Table([
           (case = :a, method = "A", error = 1e-6, cost = 10.0),
           (case = :a, method = "B", error = 1e-6, cost = 20.0),
           (case = :b, method = "A", error = 1e-6, cost = 50.0),
           (case = :b, method = "B", error = 1e-6, cost = 20.0),
       ]);

julia> s = score_methods(t, 1e-6; cost = :cost);

julia> s.leader
"B"
```
"""
function score_methods(table::Table, target_error::Real;
                       families = nothing, cost::Symbol = :evaluations,
                       candidates = nothing, threshold::Real = 0.1)
    0 <= threshold < 1 || throw(ArgumentError("threshold must satisfy 0 ⩽ threshold < 1 (got $threshold)"))
    data = prepare_pricing_data(table, target_error; families, cost, candidates)
    P = data.price_type
    groups = [last(p) for p in data.fam_list]
    scores = Dict(m => evaluate_candidate(data.price_map, data.best, m, groups) for m in data.cand_list)
    ordered = sort(data.cand_list; by = m -> (coalesce(scores[m].worst_ratio, P(Inf)),
                                              coalesce(scores[m].mean_ratio, P(Inf)), m))
    leader = !isempty(ordered) && !ismissing(scores[first(ordered)].worst_ratio) ? first(ordered) : nothing
    ranking_rows = NamedTuple[]
    for (idx, m) in enumerate(ordered)
        sc = scores[m]
        push!(ranking_rows, (; rank = ismissing(sc.worst_ratio) ? missing : idx,
                               method = m, sc.mean_ratio, sc.worst_ratio, sc.worst_case))
    end
    family_rows = NamedTuple[]
    for (fname, grp) in data.fam_list
        fscores = Dict(m => evaluate_candidate(data.price_map, data.best, m, (grp,)) for m in data.cand_list)
        best_m = argmin(m -> (coalesce(fscores[m].mean_ratio, P(Inf)),
                              coalesce(fscores[m].worst_ratio, P(Inf)), m), data.cand_list)
        best_sc = fscores[best_m]
        if ismissing(best_sc.mean_ratio)
            push!(family_rows, (; family = fname, recommended = missing, gain = missing,
                                  mean_ratio = missing, worst_ratio = missing, worst_case = best_sc.worst_case))
        elseif leader === nothing || ismissing(fscores[leader].mean_ratio)
            push!(family_rows, (; family = fname, recommended = best_m, gain = missing,
                                  best_sc.mean_ratio, best_sc.worst_ratio, best_sc.worst_case))
        else
            lead_sc = fscores[leader]
            if best_sc.mean_ratio <= (one(P) - P(threshold)) * lead_sc.mean_ratio
                push!(family_rows, (; family = fname, recommended = best_m,
                                      gain = lead_sc.mean_ratio / best_sc.mean_ratio,
                                      best_sc.mean_ratio, best_sc.worst_ratio, best_sc.worst_case))
            else
                push!(family_rows, (; family = fname, recommended = leader, gain = one(P),
                                      lead_sc.mean_ratio, lead_sc.worst_ratio, lead_sc.worst_case))
            end
        end
    end
    ratio_rows = NamedTuple[]
    for c in data.ranked_cases
        b = data.best[c]
        for m in data.all_methods
            haskey(data.price_map, (c, m)) || continue
            p = data.price_map[(c, m)]
            r = ismissing(p) ? missing : p / b
            push!(ratio_rows, (; case = c, method = m, cost = p, best_cost = b, ratio = r))
        end
    end
    return (; ranking = Table(ranking_rows), families = Table(family_rows),
              leader, ratios = Table(ratio_rows))
end

"""
    leave_one_out(table, target_error; families = nothing,
                  cost = :evaluations, candidates = nothing)

Test the sensitivity of the minimax ranking from [`score_methods`](@ref) by
recomputing the candidate order with each benchmark case omitted in turn while
keeping every retained case's best-cost denominator fixed at its value from the
full table, checking whether a single work-precision benchmark
([Hairer et al. (1993)](@cite:Hairer1993a), §II.10) dictates the overall order.

Returns a [`Table`](@ref) with one baseline row (`omitted = :none`) followed by
one row per benchmark case, listing `omitted`, `leader`, `worst_ratio`,
`mean_ratio` and the ordered qualifying candidates in `order`.

```jldoctest
julia> using WaterWaveBenchmarks

julia> t = Table([
           (case = :a, method = "A", error = 1e-6, cost = 10.0),
           (case = :a, method = "B", error = 1e-6, cost = 20.0),
           (case = :b, method = "A", error = 1e-6, cost = 50.0),
           (case = :b, method = "B", error = 1e-6, cost = 20.0),
       ]);

julia> loo = leave_one_out(t, 1e-6; cost = :cost);

julia> [row.leader for row in loo]
3-element Vector{String}:
 "B"
 "B"
 "A"
```
"""
function leave_one_out(table::Table, target_error::Real;
                       families = nothing, cost::Symbol = :evaluations,
                       candidates = nothing)
    data = prepare_pricing_data(table, target_error; families, cost, candidates)
    rows = NamedTuple[]
    for omit in (nothing, data.ranked_cases...)
        groups = [filter(!=(omit), last(p)) for p in data.fam_list]
        scores = Dict(m => evaluate_candidate(data.price_map, data.best, m, groups) for m in data.cand_list)
        qualifying = filter(m -> !ismissing(scores[m].worst_ratio), data.cand_list)
        sort!(qualifying; by = m -> (scores[m].worst_ratio, scores[m].mean_ratio, m))
        if isempty(qualifying)
            push!(rows, (; omitted = something(omit, :none), leader = missing,
                           worst_ratio = missing, mean_ratio = missing, order = ""))
        else
            top = first(qualifying)
            push!(rows, (; omitted = something(omit, :none), leader = top,
                           worst_ratio = scores[top].worst_ratio,
                           mean_ratio = scores[top].mean_ratio,
                           order = join(qualifying, " < ")))
        end
    end
    return Table(rows)
end
