# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@inline function _scaled_diff(a::Real, b::Real, s::T) where {T<:AbstractFloat}
    if a isa Integer && b isa Integer
        if a isa BigInt || b isa BigInt || a isa Int128 || b isa Int128 || a isa UInt128 || b isa UInt128
            return T(BigInt(a) - BigInt(b)) / s
        elseif a isa Bool || b isa Bool
            return T(Int(a) - Int(b)) / s
        end
        return T(signed(widen(a)) - signed(widen(b))) / s
    end
    fa, fb = T(a), T(b)
    return signbit(fa) == signbit(fb) ? (fa - fb) / s : (fa / s) - (fb / s)
end

@inline function _scaled_diff(a::Number, b::Number, s::T) where {T<:AbstractFloat}
    return complex(_scaled_diff(real(a), real(b), s), _scaled_diff(imag(a), imag(b), s))
end

"""
    relative_error(u, v)

Return ‖u − v‖/‖v‖, or the largest of these errors for several fields.
Against a zero field the answer is zero for zero and infinite otherwise.

```jldoctest
julia> using WaterWaveBenchmarks

julia> relative_error([1.0, 2.0], [1.0, 1.0]) ≈ 1 / sqrt(2)
true
```
"""
function relative_error(u::AbstractArray, v::AbstractArray)
    axes(u) == axes(v) || throw(DimensionMismatch("give fields with the same axes"))
    T = float(real(promote_type(eltype(u), eltype(v))))
    if isempty(u)
        return zero(T)
    end
    su = T(maximum(abs, u))
    sv = T(maximum(abs, v))
    s = max(su, sv)
    if !isfinite(s) || any(x -> !isfinite(x), u) || any(x -> !isfinite(x), v)
        d, scale = norm(float.(u) .- float.(v)), norm(float.(v))
        return iszero(scale) && iszero(d) ? zero(d) : d / scale
    end
    iszero(s) && return zero(T)
    iszero(sv) && return T(Inf)
    d_scaled = norm(_scaled_diff.(u, v, s))
    v_scaled = norm(float.(v) ./ sv)
    ratio = d_scaled / v_scaled
    iszero(ratio) && return zero(T)
    return s == sv ? ratio : ratio * (s / sv)
end
function relative_error(u::Tuple, v::Tuple)
    length(u) == length(v) > 0 || throw(DimensionMismatch("give the same nonzero number of fields"))
    return maximum(map(relative_error, u, v))
end

function advance(w, method; keywords...)
    u = deepcopy(w.initial)
    evolve!(u, w.problem, w.duration; method, keywords...)
    return u
end

"""
    reference(w)

Return the final `state` on this grid, the relative `difference` from a second
integration and the `distance_to_exact` where available (`nothing` otherwise).
Agreement gives evidence of accuracy, never a bound. The last distance also
includes the effects of the grid, finite domain and rounding.

The state comes from `LawsonVerner(9)` at the relative tolerance `50eps(T)` and
is compared with `LawsonVerner(7)`, combining the integrating factor of
[Lawson (1967)](@cite:Lawson1967) with the embedded high-order pairs of
[Verner (1978)](@cite:Verner1978). When `w.parameters.damped` is true these are
`LawsonVerner(6)` and `LawsonTsit54()` ([Tsitouras (2011)](@cite:Tsitouras2011)),
whose stages never go back in time. For the falling film
([Kassam and Trefethen (2005)](@cite:Kassam2005), p. 1222) they are
`Krogstad4()` ([Krogstad (2005)](@cite:Krogstad2005)) and
`HochbruckOstermann4()` ([Hochbruck and Ostermann (2005)](@cite:Hochbruck2005);
[Hochbruck and Ostermann (2010)](@cite:Hochbruck2010)) with 10,000 equal steps
each, separating temporal integration error from grid truncation as in
[Roache (1997)](@cite:Roache1997), p. 123.

```jldoctest
julia> using WaterWaveBenchmarks

julia> reference(wave(:breather)).difference < 1e-10
true
```
"""
function reference(w::BenchmarkWave{T}) where {T}
    if w.equation == FILM
        step = w.duration / 10_000
        state = advance(w, Krogstad4(); step)
        other = advance(w, HochbruckOstermann4(); step)
        return (; state, difference = relative_error(other, state), distance_to_exact = nothing)
    end
    # Avoid stages going backwards in time on a damped sea.
    best, second = get(w.parameters, :damped, false) ? (LawsonVerner(6), LawsonTsit54()) : (LawsonVerner(9), LawsonVerner(7))
    solve(m, ε) = advance(w, m; rtol = ε, atol = map(a -> ε * maximum(abs, a), components(w.initial)))
    # The free waves on the disturbed train need a tighter independent
    # check. At 257 points 5000eps() leaves a discrepancy of 2.6e-9.
    check = w.name == :disturbed_train ? 50 : 5000
    state, other = solve(best, 50eps(T)), solve(second, check * eps(T))
    exact = isnothing(w.profile) ? nothing : relative_error(state, exact_solution(w, w.duration))
    return (; state, difference = relative_error(other, state), distance_to_exact = exact)
end

const Method = Union{TimeMethod, Relaxation}
struct WithEqualSteps{M}
    method::M
end
function check_steps(n)
    n isa Real && !(n isa Bool) && isinteger(n) && n > 0 ||
        throw(ArgumentError("give a positive whole number of steps (got $n)"))
end
function check_tolerance(ε)
    ε isa Real && !(ε isa Bool) && 0 < ε < 1 ||
        throw(ArgumentError("every solver of a call receives the same settings, and $ε is no relative tolerance for a method " *
                            "that chooses its own steps. Compare such methods in a call of their own and join the two tables " *
                            "with [table; other], or give them as equal_steps(method)"))
end
function (s::WithEqualSteps)(w, n)
    check_steps(n)
    return advance(w, s.method; step = w.duration / n)
end
Base.show(io::IO, s::WithEqualSteps) = print(io, s.method, " with equal steps")

"""
    equal_steps(method)

Return a method that [`compare`](@ref) tests with fixed step counts even when it has an error estimate.

```jldoctest
julia> using WaterWaveBenchmarks, WaveTimeSteppers

julia> t = compare(wave(:cnoidal), equal_steps(LawsonDP54()); settings = [4096, 8192]);

julia> log2(t[1].error / t[2].error) > 4.5
true
```
"""
equal_steps(method::Method) = WithEqualSteps(method)
solver(m::Method) = has_error_estimate(m) ? m : equal_steps(m)
solver(f) = f
named(entry::Pair) = string(first(entry)) => solver(last(entry))
named(entry) = string(entry) => solver(entry)
run_solver(m::Method, w, ε) = advance(w, m; rtol = ε)
run_solver(f, w, setting) = f(w, setting)

function check_errors(errors)
    !isempty(errors) && all(e -> e isa Real && isfinite(e) && e > 0, errors) ||
        throw(ArgumentError("give at least one relative error, positive and finite, for example 1e-6"))
end

"""
    compare(w, solvers...; errors = (1e-3, 1e-6, 1e-9), settings = nothing,
            max_evaluations = 200_000, repeats = 2, target = nothing)

Return a [`Table`](@ref) of final relative errors, evaluation counts, shortest
time in seconds after a first run and any failure. A timed run of half a
second or longer needs no repeat. Use `repeats = 0` for a single run with
no timing (`seconds = missing`). Each run has its own evaluation budget.
Every answer is measured outside the clock. Counts and errors must agree
across repeats. Each solver has its own wave. A row holds `wave`, `method`,
`setting`, `error`, `evaluations`, `seconds`, `failure`, `points`, `reference`,
`precision`, `parameters` and `automatic`. An empty `failure` means that the run
finished, and a run stopped by its budget reads `evaluation budget exhausted`.
With `target = nothing` the reference is `reference(w).state`.

Adaptive methods start at tolerance 0.01 and descend by decades to machine
precision, building work-precision sweeps in the sense of
[Hairer et al. (1993)](@cite:Hairer1993a), §II.10, pp. 249 to 253, for
integrating-factor ([Lawson (1967)](@cite:Lawson1967)) and exponential
integrators ([Cox and Matthews (2002)](@cite:Cox2002);
[Kassam and Trefethen (2005)](@cite:Kassam2005);
[Krogstad (2005)](@cite:Krogstad2005)). Fixed methods double from eight steps. Stop below the smallest
request, on exhausting the budget after a run that stayed within it or
after three budget stops in a row. Try two logarithmically spaced
settings inside each crossing interval and each interval touching a budget
stop. Confirm a lone final success with a finer trial. Explicit settings
run as supplied, from coarse to fine, without adding confirmation trials.

Give a solver of your own as `"name" => f`, with `settings`, and let `f(w, setting)`
return the final state. It has the form and the element types of `w.initial`, the Fourier
coefficients `fft(u) ./ length(u)`. The rates of a single field with a diagonal linear part
are `w.problem.linear.rates[1]`. Calls to `w.problem.nonlinear!` count automatically.
Otherwise increment `w.evaluations[]` for each evaluation. When your solver stops with an
exception, the comparison goes on. The first line of the exception stands in `failure`, and
one warning names it. Another warning appears when no finished run has a relative error below
one half, a sign that the state is not scaled as above.

The settings go to every solver of the call. They are tolerances for a method that chooses
its own steps, and numbers of steps for [`equal_steps`](@ref). When your solver needs other
settings, compare it in a call of its own and join the tables:

```text
table = [compare(w, ETDRK43(), LawsonDP54());
         compare(w, "mine" => f; settings = [100, 1000])]
cost_at(table, 1e-6)
```

```jldoctest
julia> using WaterWaveBenchmarks, WaveTimeSteppers

julia> function integrate(w, n)
           u = deepcopy(w.initial)
           evolve!(u, w.problem, w.duration; method = LawsonRK4(), step = w.duration/n)
           return u
       end;

julia> compare(wave(:plane_wave), "mine" => integrate; settings = [100])[1].evaluations
400
```
"""
function compare(w::BenchmarkWave{T}, solvers...; errors = (1e-3, 1e-6, 1e-9), settings = nothing,
                 max_evaluations::Int = 200_000, repeats::Integer = 2, target = nothing) where {T}
    check_errors(errors)
    isempty(solvers) && throw(ArgumentError("give a solver, for example compare(w, LawsonDP54())"))
    repeats >= 0 && max_evaluations > 0 || throw(ArgumentError("give nonnegative repeats and a positive max_evaluations"))
    entries = named.(solvers)
    allunique(first.(entries)) || throw(ArgumentError("give each solver a distinct name with \"name\" => solver"))
    if isnothing(settings)
        all(p -> last(p) isa Union{Method,WithEqualSteps}, entries) ||
            throw(ArgumentError("give the settings of your solver, for example settings = [100, 200]"))
    else
        settings = collect(settings)
        isempty(settings) && throw(ArgumentError("give at least one setting or omit settings"))
        any(p -> last(p) isa WithEqualSteps, entries) && foreach(check_steps, settings)
        any(p -> last(p) isa Method, entries) && foreach(check_tolerance, settings)
        # A price follows the settings from coarse to fine. The order for a solver of your own is yours.
        all(((_, f),) -> !(f isa Union{Method,WithEqualSteps}) || issorted(settings; rev = f isa Method), entries) ||
            throw(ArgumentError("give the settings from coarse to fine, larger tolerances or fewer steps first"))
    end
    goal = isnothing(target) ? reference(w).state : deepcopy(check_state(w, target))
    experiment = identity_of(w, goal, isnothing(settings))
    rows = NamedTuple[]
    for (name, f) in entries
        work = deepcopy(w)
        start = length(rows) + 1
        warned = Ref(false)
        run(x) = push!(rows, measure(work, name, f, x, goal, w, repeats, max_evaluations; warned))
        if !isnothing(settings)
            foreach(run, settings)
        else
            coarse = f isa Method ? (one(T)/T(10)^p for p in 2:ceil(Int, -log10(eps(T)))) : (2^p for p in 3:60)
            for x in coarse
                run(x)
                rows[end].error < minimum(errors) && break
                if rows[end].failure == BUDGET
                    length(rows) >= start + 2 && break
                    length(rows) > start && rows[end-1].failure != BUDGET && break
                end
            end
            for i in start:length(rows)-1
                a, b = rows[i], rows[i+1]
                a.failure == BUDGET || b.failure == BUDGET || any(e -> (a.error <= e) != (b.error <= e), errors) || continue
                for j in 1:2
                    x = a.setting * (b.setting/a.setting)^(T(j)/3)
                    run(f isa Method ? x : round(Int, x))
                end
            end
            trials() = view(rows, start:length(rows))
            sort!(trials(); by = r -> r.setting, rev = f isa Method)
            x = confirmation(trials(), errors, f isa Method)
            if !isnothing(x)
                run(x)
                sort!(trials(); by = r -> r.setting, rev = f isa Method)
            end
        end
        finished = [r.error for r in view(rows, start:length(rows)) if isempty(r.failure) && isfinite(r.error)]
        if !isempty(finished) && minimum(finished) >= 0.5
            @warn "Every finished run of \"$name\" has relative error ⩾ 0.5 (smallest $(round(minimum(finished); sigdigits = 3))). Check the solver and whether it returns fft(u) ./ length(u)."
        end
    end
    return Table([(; row..., experiment...) for row in rows])
end

# Include all coefficients. The ordinary hash of a long array samples only some.
function identity_of(w, target, automatic)
    precision = string(typeof(w.duration), "/", Base.precision(w.duration))
    parameters = repr(w.parameters)
    data = repr((w.equation, w.duration, w.x, w.k, w.initial, target))
    reference = "r" * string(hash(data); base = 16, pad = 16)
    return (; reference, precision, parameters, automatic)
end

function confirmation(rows, errors, adaptive)
    finished = findall(r -> r.failure != BUDGET, rows)
    isempty(finished) && return nothing
    j = last(finished)
    previous = length(finished) == 1 ? Inf : rows[finished[end-1]].error
    any(e -> rows[j].error <= e < previous, errors) || return nothing
    x = rows[j].setting
    # If a budget stop already bounds the interval, bisect it in logarithms.
    if j < length(rows)
        y = rows[j+1].setting
        z = adaptive ? sqrt(x*y) : floor(Int, sqrt(float(x)*y))
        return z == x || z == y ? nothing : z
    end
    return adaptive ? x / 2 : ceil(Int, x * cbrt(2))
end

function measure(work::BenchmarkWave{T}, name, f, setting, goal, original, repeats, limit;
                 warned::Union{Nothing,Base.RefValue{Bool}} = nothing) where {T}
    failure, seconds, evaluations, distance = "", Inf, 0, T(Inf)
    for i in 0:repeats
        w = f isa Union{Method,WithEqualSteps} ? work : deepcopy(original)
        counter = w.evaluations
        counter.count, counter.limit, counter.exhausted = 0, limit, false
        returned = false
        try
            elapsed = @elapsed state = run_solver(f, w, setting)
            returned = true
            check_state(w, state; result = true)
            measured = relative_error(state, goal)
            if i == 0
                evaluations, distance = counter[], measured
                isfinite(distance) || error("infinite relative error, check zero reference fields")
            else
                (counter[] == evaluations && measured == distance) ||
                    error("repeats disagree in evaluation count or error, check the solver")
                seconds = min(seconds, elapsed)
            end
        catch e
            e isa InterruptException && rethrow()
            visitor = !(f isa Union{Method,WithEqualSteps})
            breakdown = e isa Union{ErrorException,DomainError,OverflowError} || (e isa ArgumentError && returned)
            visitor || breakdown || rethrow()
            failure = first(split(sprint(showerror, e), '\n'))
            isempty(failure) && (failure = string(typeof(e)))
            if visitor && !returned && !counter.exhausted && (warned === nothing || !warned[])
                warned !== nothing && (warned[] = true)
                label = startswith(failure, string(typeof(e))) ? failure : string(typeof(e), ": ", failure)
                @warn "Solver \"$name\" threw an exception and was recorded as a failure: $label"
            end
        finally
            # A visitor may have caught the exception and returned a partial solution.
            counter.exhausted && (failure = BUDGET)
            counter.limit = typemax(Int)
            for key in (:x, :k, :initial)
                isequal(getproperty(w,key), getproperty(original,key)) ||
                    (failure = "changed w.$key, work on a deepcopy")
            end
            L = w.problem.linear
            all(k -> isequal(getproperty(L,k), getproperty(original.problem.linear,k)), propertynames(L)) ||
                (failure = "changed w.problem.linear, work on a deepcopy")
        end
        if !isempty(failure)
            evaluations, distance, seconds = counter[], T(Inf), NaN
            break
        end
        i > 0 && seconds >= 0.5 && break
    end
    return (; wave = work.name, method = name, setting, error = distance, evaluations, seconds = repeats == 0 ? missing : seconds, failure, points = prod(grid_size(work)))
end

"""
    cost_at(table, errors...; cost = :evaluations)

Estimate the cost from which every finer finished run meets each request,
separately for each wave or benchmark case, grid size and solver. Choose
`cost = :seconds` for wall-clock time, `cost = :cost` for solver-reported work
from [`compare_solvers`](@ref), or `cost = :bytes` for memory allocation. Runs
without counted evaluations can rank by time, cost or bytes only. A dash means
no qualifying run. The `smallest_error` column shows the smallest finite
relative error among finished runs (`Inf` if none finished), so that a wrong
solver stands out from a slow one.

Read settings from coarse to fine. A breakdown counts as a miss. Ignore
budget stops. Between the last miss and the next hit, interpolate in both
logarithms if costs increase and the two errors are positive and finite,
evaluating work at equal global accuracy following
[Hairer et al. (1993)](@cite:Hairer1993a), §II.10, pp. 249 to 253, Figs. 10.5
and 10.6. Otherwise use the observed hit. This describes only the settings tested.
Automatic sweeps require two successive finished hits. An explicit list
uses only the trials supplied. Uncounted runs still test accuracy. For a
price in evaluations continue to the first counted hit. Never pool rows
with different reference labels, precisions or parameters. Gaps below ten
per cent between methods are inconclusive.

```jldoctest
julia> using WaterWaveBenchmarks, WaveTimeSteppers

julia> t = compare(wave(:plane_wave), LawsonDP54());

julia> cost_at(t, 1e-6)[1].method
"LawsonDP54()"
```
"""
function cost_at(table::Table, errors::Real...; cost::Symbol = :evaluations)
    cost in (:evaluations, :seconds, :cost, :bytes) ||
        throw(ArgumentError("cost is :evaluations, :seconds, :cost or :bytes (got :$cost)"))
    check_errors(errors)
    isempty(table) && throw(ArgumentError("give a nonempty table from compare or compare_solvers"))
    keycol = haskey(first(table), :wave) ? :wave : haskey(first(table), :case) ? :case : nothing
    keycol !== nothing && all(k -> haskey(first(table), k), (:method, :error, cost)) ||
        throw(ArgumentError("give a table with wave (or case), method, error and $cost columns"))
    metadata = keycol === :wave ? (:points, :reference, :precision, :parameters, :automatic) :
                                  (:reference, :precision, :parameters, :automatic)
    names = (keycol, :method, Symbol.(string.(errors))..., :smallest_error, metadata...)
    allunique(names) || throw(ArgumentError("give distinct error targets"))
    if cost == :evaluations && any(r -> isfinite(r.error) && r.evaluations == 0, table)
        @warn "Skipping runs with no counted evaluations. Use cost = :seconds to rank them by time."
    end
    group(r) = (getproperty(r, keycol), r.method, map(k -> get(r, k, missing), metadata)...)
    rows = map(unique(group.(table))) do key
        runs = filter(r -> isequal(group(r), key), table)
        prices = map(e -> cost_to_reach(runs, e, cost), errors)
        smallest = minimum((r.error for r in runs if isempty(get(r, :failure, "")) && isfinite(r.error));
                           init = oftype(float(first(runs).error), Inf))
        NamedTuple{names}((key[1], key[2], prices..., smallest, key[3:end]...))
    end
    return Table(sort(rows; by = r -> (getproperty(r, keycol), coalesce(get(r, :points, missing), 0), coalesce(r[3], Inf))))
end

# Scan backwards over the uninterrupted string of hits. The same two
# settings suffice to measure elapsed time after a sweep by evaluations.
function bracket(runs, e, cost::Symbol = :evaluations)
    hit = miss = nothing
    successes = 0
    for i in reverse(eachindex(runs))
        r = runs[i]
        failure = get(r, :failure, "")
        failure == BUDGET && continue
        if !isempty(failure) || !(r.error <= e)
            miss = i
            break
        end
        successes += 1
        if cost == :evaluations && r.evaluations == 0
            continue
        elseif cost in (:cost, :bytes) && (ismissing(r[cost]) || !(r[cost] > 0))
            continue
        end
        hit = i
    end
    get(first(runs), :automatic, false) && successes < 2 && return (miss, nothing)
    return (miss, hit)
end

function cost_to_reach(runs, e, cost)
    i, j = bracket(runs, e, cost)
    isnothing(j) && return missing
    c, b = runs[j][cost], runs[j].error
    !ismissing(c) && isfinite(c) && c > 0 || return missing
    # A run that broke down gives no point of the line, whatever error stands in its row.
    (isnothing(i) || b == 0 || b == e || !isempty(get(runs[i], :failure, ""))) && return float(c)
    d, a = runs[i][cost], runs[i].error
    !ismissing(d) && 0 < d < c && isfinite(a) && a > e || return float(c)
    lo, hi, target = log(b), log(a), log(e)
    # The strict bracket b < e < a is established before taking logs.
    # Rounding may put the target on either endpoint. Only a collapsed
    # interval loses the slope and needs the observed hit.
    lo < hi && lo <= target <= hi || return float(c)
    s = (target - lo) / (hi - lo)
    return exp((1-s)*log(c) + s*log(d))
end
