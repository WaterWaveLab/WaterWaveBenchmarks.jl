# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Read the comparison through its own reader, price estimator and scoring rules.
using WaterWaveBenchmarks
include("../comparisons/summary.jl")
const S = Summary
const dir = joinpath(@__DIR__, "data")
mkpath(dir)
function save(name, rows)
    open(joinpath(dir, "$name.csv"), "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        show(io, MIME("text/csv"), Table([(; r...) for r in rows]))
    end
end

function portraits()
    times = Dict(:linear => 0.25, :plane_wave => 0.75, :soliton => 10.,
        :bound_state => π/4, :breather => 5., :viscous_bore => 5., :carried_bore => 5.,
        :cnoidal => 1., :steady_train => 1., :overtaking => 2.,
        :serre_solitary => 10., :serre_cnoidal => 10.)
    rows = NamedTuple[]
    for name in wave_names()
        w = wave(name)
        @assert haskey(times, name) == !isnothing(w.profile)
        function field(u)
            q = on_grid(w, u)
            v = q isa Tuple ? q[1] : q
            w.parameters.envelope && name != :plane_wave ? abs.(v) : real.(v)
        end
        a = field(w.initial)
        t = get(times, name, 0.)
        b = t == 0 ? a : field(exact_solution(w,t))
        for i in eachindex(a)
            push!(rows, (; name, x=w.x[i], a=a[i], t, b=b[i]))
        end
    end
    save("fields", rows)
end

function prices()
    data = Dict(w => S.read_wave(w) for w in S.ALL_WAVES)
    for w in S.ALL_WAVES
        isnothing(data[w]) && error("Missing comparison for $w")
    end
    save("checks", [let r=data[w].reference
        (; wave=w, r.points, r.difference, r.distance_to_exact)
    end for w in S.ALL_WAVES])
    save("scores", [let x=S.score(data,m,2), y=S.score(data,m,4)
        (; method=m, x.mean, x.worst, x.wave, time=y.mean,
           omitted=S.score(data,m,2,[filter(!=(x.wave),f) for f in S.FAMILIES]).worst)
    end for m in S.candidates])
    save("families", [(; f.title, method=f.best, f.mean, f.worst, f.wave) for f in S.advice(data).families])
    rows = NamedTuple[]
    for w in S.ALL_WAVES
        table = S.read_runs(w)
        for p in cost_at(table, 1e-6)
            runs = filter(r -> r.method == p.method, table)
            i,j = WaterWaveBenchmarks.bracket(runs, 1e-6)
            for (k,r) in enumerate(runs)
                push!(rows, (; wave=w, method=p.method, r.setting, r.error, r.evaluations,
                    r.failure, price=p[3], edge=k==i ? "miss" : k==j ? "hit" : ""))
            end
        end
    end
    save("crossings", rows)
    save("long", [(; r.method, r.rtol, calls=sum(r.calls), r.error, r.shape)
                  for r in S.read_long_train()])
    refines = NamedTuple[]
    for w in (:cnoidal, :disturbed_train), n in S.TRAIN_GRIDS
        file = S.result_file(w == :disturbed_train && n == first(S.TRAIN_GRIDS) ? w : "$(w)_$n")
        runs = S.read_runs(w, file; n)
        for p in cost_at(runs, 1e-6)
            push!(refines, (; wave=w, points=n, method=p.method, calls=p[3]))
        end
    end
    save("refinement",refines)
end
portraits()
prices()
include("measure_methods.jl")
include("measure_analytical.jl")
