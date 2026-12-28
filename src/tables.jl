# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    Table

A vector of named tuples holding the rows returned by [`compare`](@ref),
[`compare_solvers`](@ref), [`cost_at`](@ref), [`time_reversal_benchmark`](@ref),
[`score_methods`](@ref), [`leave_one_out`](@ref) and [`reference_atlas`](@ref).
A table prints in aligned columns. Expressions such as `table[1].error`,
`filter(row -> row.error < 1e-6, table)` and `[table; other_table]` work.
With the package `DataFrames`, use `DataFrame(table)`.

Show it as CSV or as Markdown.

```jldoctest
julia> using WaterWaveBenchmarks

julia> table = Table([(wave = :linear, cost = 4)]);

julia> table[1].cost
4

julia> show(stdout, MIME("text/csv"), table)
wave,cost
linear,4
```

To write a file use `open(io -> show(io, MIME("text/csv"), table), "table.csv", "w")`.
For Markdown use the type `text/markdown`.
"""
struct Table{R<:NamedTuple} <: AbstractVector{R}
    rows::Vector{R}
end
Base.size(t::Table) = size(t.rows)
Base.getindex(t::Table, i::Int) = t.rows[i]
Base.filter(f, t::Table) = Table(filter(f, t.rows))
function Base.vcat(t::Table, others::Table...)
    all(other -> headings(t) == headings(other), others) ||
        throw(ArgumentError("combine tables with the same columns in the same order"))
    return Table(vcat(t.rows, map(other -> other.rows, others)...))
end

headings(::Table{R}) where {names,R<:NamedTuple{names}} = collect(string.(names))
function headings(t::Table)
    isempty(t) && return String[]
    names = keys(first(t))
    all(row -> keys(row) == names, t) || throw(ArgumentError("give rows with the same columns in the same order"))
    return collect(string.(names))
end

readable(x) = string(x)
readable(::Missing) = "-"
readable(x::AbstractFloat) = isinteger(x) && abs(x) < 1e6 ? string(Int(x)) : @sprintf("%.3g", x)

function Base.show(io::IO, ::MIME"text/plain", t::Table)
    labels = headings(t)
    isempty(labels) && return
    words = [any(row -> row[j] isa Union{Symbol,AbstractString}, t.rows) for j in eachindex(labels)]
    cells = [permutedims(labels); [readable(row[j]) for row in t.rows, j in eachindex(labels)]]
    widths = maximum(length, cells; dims = 1)
    for (i, line) in enumerate(eachrow(cells))
        i == 1 || println(io)
        # Words begin at the left of a column, numbers end at its right.
        print(io, rstrip(join((words[j] ? rpad(line[j], widths[j]) : lpad(line[j], widths[j]) for j in eachindex(line)), "  ")))
    end
end

Base.show(io::IO, t::Table) = show(io, MIME("text/plain"), t)

function Base.show(io::IO, ::MIME"text/csv", t::Table)
    quoted(x) = occursin(r"[,\"\n]", x) ? "\"" * replace(x, "\"" => "\"\"") * "\"" : x
    println(io, join(headings(t), ","))
    foreach(row -> println(io, join((quoted(ismissing(x) ? "" : string(x)) for x in row), ",")), t.rows)
end

function Base.show(io::IO, ::MIME"text/markdown", t::Table)
    line(cells) = println(io, "| ", join(cells, " | "), " |")
    line(headings(t))
    line(fill("---", length(headings(t))))
    foreach(row -> line(replace(readable(x), "\n" => " ", "|" => "\\|") for x in row), t.rows)
end
