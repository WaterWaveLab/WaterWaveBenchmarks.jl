# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Solver-agnostic work-precision benchmarking (compare_solvers) and long-horizon
# geometric time-reversal benchmarking (time_reversal_benchmark).

function case_identity(case, case_name)
    if case isa AnalyticalBenchmark
        T = eltype(case)
        return (; case = isnothing(case_name) ? case.name : Symbol(case_name),
                  precision = string(T, "/", Base.precision(T)),
                  parameters = repr(case.parameters))
    elseif case isa BenchmarkWave
        T = typeof(case.duration)
        return (; case = isnothing(case_name) ? case.name : Symbol(case_name),
                  precision = string(T, "/", Base.precision(T)),
                  parameters = repr(case.parameters))
    elseif case isa Symbol
        return (; case = isnothing(case_name) ? case : Symbol(case_name),
                  precision = "Float64/53",
                  parameters = "")
    end
    return (; case = Symbol(something(case_name, :custom)),
              precision = "Float64/53",
              parameters = "")
end

function extract_solver_metrics(case, setting, result, error_of, cost_of, invariant_drift)
    if error_of === nothing
        result isa NamedTuple && haskey(result, :error) ||
            throw(ArgumentError("solver must return a NamedTuple containing :error, or pass error_of = (case, result) -> ..."))
        err = float(result.error)
        linf = haskey(result, :linf_error) && !ismissing(result.linf_error) ? float(result.linf_error) : missing
        work = cost_of !== nothing ? cost_of(case, setting, result) :
               haskey(result, :cost) ? result.cost : missing
        drift = invariant_drift !== nothing ? invariant_drift(case, result) :
                haskey(result, :invariant_drift) ? result.invariant_drift : missing
        pts = haskey(result, :points) ? result.points : missing
    else
        metric = error_of(case, result)
        if metric isa NamedTuple
            haskey(metric, :error) || throw(ArgumentError("error_of returning a NamedTuple must contain :error"))
            err = float(metric.error)
            linf = haskey(metric, :linf_error) && !ismissing(metric.linf_error) ? float(metric.linf_error) : missing
            drift_from_metric = haskey(metric, :invariant_drift) ? metric.invariant_drift : missing
        else
            err = float(metric)
            linf = missing
            drift_from_metric = missing
        end
        work = cost_of === nothing ? missing : cost_of(case, setting, result)
        drift = invariant_drift === nothing ? drift_from_metric : invariant_drift(case, result)
        pts = result isa NamedTuple && haskey(result, :points) ? result.points : missing
    end
    err isa Real && isfinite(err) && err >= 0 || error("error must be a finite nonnegative number (got $err)")
    if !ismissing(linf)
        linf isa Real && isfinite(linf) && linf >= 0 || error("linf_error must be a finite nonnegative number (got $linf)")
    end
    work_val = ismissing(work) ? missing : float(work)
    if !ismissing(work_val)
        work_val isa Real && isfinite(work_val) && work_val >= 0 || error("cost must be a finite nonnegative number (got $work_val)")
    end
    drift_val = ismissing(drift) ? missing : float(drift)
    if !ismissing(drift_val)
        drift_val isa Real && isfinite(drift_val) && drift_val >= 0 || error("invariant_drift must be a finite nonnegative number (got $drift_val)")
    end
    return (; error = err, linf_error = linf, cost = work_val, invariant_drift = drift_val, points = pts)
end

function solver_entry(entry::Pair)
    return string(first(entry)) => last(entry)
end
solver_entry(f) = string(f) => f

"""
    compare_solvers(case, solvers...; settings, error_of = nothing,
                    cost_of = nothing, invariant_drift = nothing,
                    repeats = 2, case_name = nothing)

Compare whole water-wave solvers of any discretisation or domain on a common
benchmark `case` (an [`AnalyticalBenchmark`](@ref), a [`BenchmarkWave`](@ref),
a `Symbol`, or a custom problem description) across an ordered list of
`settings` from coarse to fine, returning a [`Table`](@ref) ready for
work-precision pricing with [`cost_at`](@ref)
([Hairer et al. (1993)](@cite:Hairer1993a), §II.10, pp. 249 to 253;
[Roache (1997)](@cite:Roache1997), p. 123) and family scoring with
[`score_methods`](@ref).

Pass each solver as `"name" => f` (or a callable `f`). When `error_of` is
`nothing`, `f(case, setting)` returns a `NamedTuple` holding at least `error`
(a finite nonnegative scalar), and optionally `linf_error`, `cost`,
`invariant_drift` and `points`. When `error_of` is given, `f(case, setting)`
returns the solver output, which is timed alone; `error_of(case, result)`,
`cost_of(case, setting, result)` and `invariant_drift(case, result)` run
outside the clock.

Like [`compare`](@ref), every setting performs one warm-up run followed by up
to `repeats` timed runs (stopping after one timed run of 0.5 s or longer),
checks deterministic agreement in error and work across repeats, records the
shortest elapsed `seconds` and smallest allocated `bytes`, and isolates
exceptions in the `failure` column without aborting the sweep.

```jldoctest
julia> using WaterWaveBenchmarks

julia> b = benchmark(:bbm_solitary);

julia> s1 = (b, n) -> (error = 1.0 / n^2, cost = Float64(n));

julia> s2 = (b, n) -> (error = 4.0 / n^4, cost = 2.0 * n);

julia> t = compare_solvers(b, "second order" => s1, "fourth order" => s2;
                           settings = [8, 16, 32], repeats = 0);

julia> [row.method for row in cost_at(t, 1e-3; cost = :cost)]
2-element Vector{String}:
 "fourth order"
 "second order"
```
"""
function compare_solvers(case, solvers...; settings,
                         error_of = nothing, cost_of = nothing,
                         invariant_drift = nothing, repeats::Integer = 2,
                         case_name::Union{Nothing,Symbol,AbstractString} = nothing)
    isempty(solvers) && throw(ArgumentError("give at least one solver, for example \"spectral\" => f"))
    repeats >= 0 || throw(ArgumentError("give nonnegative repeats (got $repeats)"))
    entries = solver_entry.(solvers)
    allunique(first.(entries)) || throw(ArgumentError("give each solver a distinct name with \"name\" => solver"))
    setting_list = collect(settings)
    isempty(setting_list) && throw(ArgumentError("give at least one setting"))
    meta = case_identity(case, case_name)
    rows = NamedTuple[]
    for (name, f) in entries
        warned = Ref(false)
        for setting in setting_list
            failure = ""
            err = Inf
            linf = missing
            work = missing
            drift = missing
            pts = missing
            seconds = Inf
            bytes = typemax(Int)
            for i in 0:repeats
                try
                    timed = @timed f(case, setting)
                    m = extract_solver_metrics(case, setting, timed.value, error_of, cost_of, invariant_drift)
                    if i == 0
                        err = m.error
                        linf = m.linf_error
                        work = m.cost
                        drift = m.invariant_drift
                        pts = m.points
                    else
                        (isequal(m.error, err) && isequal(m.cost, work)) ||
                            error("repeats disagree in error or cost, check the solver")
                        seconds = min(seconds, timed.time)
                        bytes = min(bytes, timed.bytes)
                    end
                catch e
                    e isa InterruptException && rethrow()
                    failure = first(split(sprint(showerror, e), '\n'))
                    isempty(failure) && (failure = string(typeof(e)))
                    if !warned[]
                        warned[] = true
                        label = startswith(failure, string(typeof(e))) ? failure : string(typeof(e), ": ", failure)
                        @warn "Solver \"$name\" threw an exception and was recorded as a failure: $label"
                    end
                end
                if !isempty(failure)
                    err = Inf
                    linf = missing
                    work = missing
                    drift = missing
                    seconds = NaN
                    bytes = missing
                    break
                end
                i > 0 && seconds >= 0.5 && break
            end
            push!(rows, (;
                case = meta.case,
                method = name,
                setting,
                error = err,
                linf_error = linf,
                cost = work,
                seconds = !isempty(failure) ? NaN : (repeats == 0 ? missing : seconds),
                bytes = !isempty(failure) ? missing : (repeats == 0 ? missing : bytes),
                invariant_drift = drift,
                failure,
                points = pts,
                precision = meta.precision,
                parameters = meta.parameters,
                automatic = false,
            ))
        end
    end
    return Table(rows)
end

function try_energy(problem, state, energy_fn)
    if energy_fn !== nothing
        return float(energy_fn(problem, state))
    end
    try
        return float(energy(problem, state))
    catch e
        e isa NotImplementedError && return missing
        rethrow()
    end
end

"""
    time_reversal_benchmark(problem, initial; durations,
                            advance = evolve!, reverse! = reverse_flow!,
                            observe = identity, energy_fn = nothing,
                            measure = relative_error, repeats = 1)

Test the geometric time-reversal symmetry `(r, φ, t) ↦ (r, −φ, −t)` of an
`R`-reversible solver in the sense of [Hairer et al. (2006)](@cite:Hairer2002),
§V.1, pp. 143 to 146, over a sequence of positive `durations`, returning a
[`Table`](@ref) with columns `duration`, `return_error`, `involution_error`,
`energy_drift`, `seconds`, `bytes` and `failure`.

For each duration `T`, the solver starts from a `deepcopy` of `initial`,
advances by `T` with `advance(state, problem, T)`, reverses the flow with
`reverse!(state, problem)`, advances by `T` again, and reverses once more.
The column `return_error` measures the distance between the returned observation
and `observe(initial)` using `measure`. The column `involution_error` verifies
that applying `reverse!` twice to `initial` recovers `initial`. When `energy_fn`
is provided or `WaterWaveBase.energy(problem, state)` is implemented,
`energy_drift` records the relative energy drift over the full round trip.

```jldoctest
julia> using WaterWaveBenchmarks, WaterWaveBase

julia> struct StandingMode; ω::Float64; end

julia> WaterWaveBase.evolve!(s, m::StandingMode, dt) = (s .= [cos(m.ω*dt) sin(m.ω*dt); -sin(m.ω*dt) cos(m.ω*dt)] * s; s);

julia> WaterWaveBase.reverse_flow!(s, ::StandingMode) = (s[2] = -s[2]; s);

julia> WaterWaveBase.energy(::StandingMode, s) = (s[1]^2 + s[2]^2) / 2;

julia> t = time_reversal_benchmark(StandingMode(2.0), [1.0, 0.0]; durations = [1.0, 5.0], repeats = 0);

julia> all(row -> row.return_error < 1e-14 && row.energy_drift < 1e-14, t)
true
```
"""
function time_reversal_benchmark(problem, initial; durations,
                                 advance = evolve!, reverse! = reverse_flow!,
                                 observe = identity, energy_fn = nothing,
                                 measure = relative_error, repeats::Integer = 1)
    dur_list = collect(durations)
    !isempty(dur_list) && all(d -> d isa Real && isfinite(d) && d > 0, dur_list) ||
        throw(ArgumentError("give at least one positive finite duration"))
    repeats >= 0 || throw(ArgumentError("give nonnegative repeats (got $repeats)"))
    obs0 = observe(deepcopy(initial))
    E0 = try_energy(problem, deepcopy(initial), energy_fn)
    u_inv = deepcopy(initial)
    reverse!(u_inv, problem)
    reverse!(u_inv, problem)
    inv_err = float(measure(observe(u_inv), obs0))
    rows = NamedTuple[]
    for dur in dur_list
        failure = ""
        ret_err = Inf
        drift = missing
        seconds = Inf
        bytes = typemax(Int)
        for i in 0:repeats
            u = deepcopy(initial)
            try
                timed = @timed begin
                    advance(u, problem, dur)
                    reverse!(u, problem)
                    advance(u, problem, dur)
                    reverse!(u, problem)
                end
                r_err = float(measure(observe(u), obs0))
                isfinite(r_err) && r_err >= 0 || error("return_error must be finite and nonnegative (got $r_err)")
                E_end = try_energy(problem, u, energy_fn)
                d_val = (ismissing(E0) || ismissing(E_end)) ? missing :
                        (iszero(E0) ? abs(E_end - E0) : abs(E_end - E0) / abs(E0))
                if i == 0
                    ret_err = r_err
                    drift = d_val
                else
                    seconds = min(seconds, timed.time)
                    bytes = min(bytes, timed.bytes)
                end
            catch e
                e isa InterruptException && rethrow()
                failure = first(split(sprint(showerror, e), '\n'))
                isempty(failure) && (failure = string(typeof(e)))
            end
            if !isempty(failure)
                ret_err = Inf
                drift = missing
                seconds = NaN
                bytes = missing
                break
            end
            i > 0 && seconds >= 0.5 && break
        end
        push!(rows, (;
            duration = float(dur),
            return_error = ret_err,
            involution_error = inv_err,
            energy_drift = drift,
            seconds = !isempty(failure) ? NaN : (repeats == 0 ? missing : seconds),
            bytes = !isempty(failure) ? missing : (repeats == 0 ? missing : bytes),
            failure,
        ))
    end
    return Table(rows)
end
