# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# High-Precision Reference Atlas: arbitrary-precision (default 50-digit)
# exact tables of analytical water-wave benchmarks exportable to CSV and
# Markdown for cross-language solver verification.

function format_atlas_value(v::AbstractFloat, digits::Int)
    return iszero(v) ? @sprintf("%.*e", digits - 1, zero(v)) : @sprintf("%.*e", digits - 1, v)
end
format_atlas_value(v::FixedBigFloat, digits::Int) = format_atlas_value(v.val, digits)
format_atlas_value(v, ::Int) = v

function min_bigfloat_precision(x, current::Int)
    x isa BigFloat && return min(current, Base.precision(x))
    if x isa Tuple || x isa NamedTuple
        p = current
        for item in values(x)
            p = min_bigfloat_precision(item, p)
        end
        return p
    elseif x isa AbstractArray
        p = current
        for item in x
            p = min_bigfloat_precision(item, p)
        end
        return p
    end
    return current
end

function benchmark_precision_bits(b::AnalyticalBenchmark{D,T}) where {D,T}
    if T === BigFloat
        return min_bigfloat_precision(b.parameters, Base.precision(BigFloat))
    end
    return Base.precision(T)
end

function atlas_from_benchmark(b::AnalyticalBenchmark{D,T}, points, times, digits::Integer,
                              fields, chart::Symbol) where {D,T}
    digits >= 1 || throw(ArgumentError("digits must be a positive integer (got $digits)"))
    d_int = Int(digits)
    prec_bits = benchmark_precision_bits(b)
    max_digits = floor(Int, prec_bits * log10(2))
    d_int <= max_digits || throw(ArgumentError(
        "benchmark in $T holds at most $max_digits decimal digits ($prec_bits bits; requested $d_int); call reference_atlas(:$(b.name); ...) to evaluate at higher precision"))
    pts = collect(points)
    ts = collect(times)
    !isempty(pts) && !isempty(ts) || throw(ArgumentError("give at least one point and at least one time"))
    is_cg = b.name in (:carrier_greenspan_periodic, :carrier_greenspan_bay, :carrier_greenspan_packet)
    is_cg || chart === :physical ||
        throw(ArgumentError("chart = :$chart is only supported for Carrier–Greenspan benchmarks"))
    rows = NamedTuple[]
    for t in ts
        tT = check_finite_real(T, "time coordinate", t)
        for p in pts
            if is_cg
                p isa Real || throw(ArgumentError("point $p does not match Carrier–Greenspan benchmark :$(b.name); pass a real coordinate"))
                p1 = check_finite_real(T, chart === :hodograph ? "σ" : "x", p)
                res = evaluate(b, p1, tT; chart)
                coord_nt = chart === :hodograph ?
                    (; case = b.name, σ = format_atlas_value(p1, d_int), λ = format_atlas_value(tT, d_int)) :
                    (; case = b.name, x = format_atlas_value(p1, d_int), t = format_atlas_value(tT, d_int))
            elseif D == 1 && p isa Real
                p1 = check_finite_real(T, "x", p)
                res = evaluate(b, p1, tT)
                coord_nt = (; case = b.name, x = format_atlas_value(p1, d_int), t = format_atlas_value(tT, d_int))
            elseif D == 1 && p isa Tuple && length(p) == 2
                p1 = check_finite_real(T, "x", p[1])
                p2 = check_finite_real(T, "z", p[2])
                res = evaluate(b, p1, p2, tT)
                coord_nt = (; case = b.name, x = format_atlas_value(p1, d_int), z = format_atlas_value(p2, d_int),
                              t = format_atlas_value(tT, d_int))
            elseif D == 2 && p isa Tuple && length(p) == 2
                p1 = check_finite_real(T, "x", p[1])
                p2 = check_finite_real(T, "y", p[2])
                res = evaluate(b, p1, p2, tT)
                coord_nt = (; case = b.name, x = format_atlas_value(p1, d_int), y = format_atlas_value(p2, d_int),
                              t = format_atlas_value(tT, d_int))
            elseif D == 2 && p isa Tuple && length(p) == 3
                p1 = check_finite_real(T, "x", p[1])
                p2 = check_finite_real(T, "y", p[2])
                p3 = check_finite_real(T, "z", p[3])
                res = evaluate(b, p1, p2, p3, tT)
                coord_nt = (; case = b.name, x = format_atlas_value(p1, d_int), y = format_atlas_value(p2, d_int),
                              z = format_atlas_value(p3, d_int), t = format_atlas_value(tT, d_int))
            else
                throw(ArgumentError("point $p does not match $(D)D benchmark :$(b.name)"))
            end
            chosen = fields === nothing ? keys(res) : Tuple(Symbol.(fields))
            for k in chosen
                haskey(res, k) || throw(ArgumentError("benchmark :$(b.name) has no field :$k (available: $(join(keys(res), ", ")))"))
            end
            val_nt = NamedTuple{chosen}(map(k -> format_atlas_value(res[k], d_int), chosen))
            push!(rows, merge(coord_nt, val_nt))
        end
    end
    return Table(rows)
end

"""
    reference_atlas(name::Symbol; points, times, digits = 50,
                    fields = nothing, chart = :physical, kwargs...)
    reference_atlas(b::AnalyticalBenchmark; points, times, digits = 50,
                    fields = nothing, chart = :physical)

Generate a high-precision reference table of exact physical field values to
`digits` significant decimal figures (50 by default), returned as a
[`Table`](@ref) that exports directly to CSV (`MIME("text/csv")`) or Markdown
(`MIME("text/markdown")`) for verifying solvers in any language.

When called with a benchmark symbol `name`, the benchmark is constructed in
`BigFloat` at working precision `max(256, ceil(Int, digits * log2(10)) + 64)`
bits so that every rational default parameter and transcendental root is
accurate well beyond `digits` figures, supporting independent cross-language
code verification in the sense of [Roache (1997)](@cite:Roache1997), p. 123,
using arbitrary-precision quadrature and special-function algorithms from
[Press et al. (2007)](@cite:Press2007). Pass exact rational or integer values
(such as `points = [0, 1//2, 1]` and `times = [0, 1//2]`) to avoid binary
rounding of the sample coordinates.

```jldoctest
julia> using WaterWaveBenchmarks

julia> atlas = reference_atlas(:ritter_dambreak; points = [0], times = [1], digits = 30, fields = (:H, :region));

julia> atlas[1].H
"8.88888888888888888888888888889e-01"
```
"""
function reference_atlas(name::Symbol; points, times, digits::Integer = 50,
                         fields = nothing, chart::Symbol = :physical, kwargs...)
    digits >= 1 || throw(ArgumentError("digits must be a positive integer (got $digits)"))
    bits = max(256, ceil(Int, digits * log2(10)) + 64)
    @static if VERSION >= v"1.11"
        return setprecision(BigFloat, bits) do
            b = benchmark(name; T = BigFloat, kwargs...)
            atlas_from_benchmark(b, points, times, digits, fields, chart)
        end
    else
        # On Julia 1.10 setprecision(BigFloat, bits) mutates a process-wide default.
        # Use FixedBigFloat{bits} to evaluate in explicit MPFR precision without affecting other threads.
        if Base.precision(BigFloat) >= bits
            b = benchmark(name; T = BigFloat, kwargs...)
            return atlas_from_benchmark(b, points, times, digits, fields, chart)
        end
        b = benchmark(name; T = FixedBigFloat{bits}, kwargs...)
        return atlas_from_benchmark(b, points, times, digits, fields, chart)
    end
end

function reference_atlas(b::AnalyticalBenchmark; points, times, digits::Integer = 50,
                         fields = nothing, chart::Symbol = :physical)
    return atlas_from_benchmark(b, points, times, digits, fields, chart)
end
