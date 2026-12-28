# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBenchmarks, WaterWaveBase

struct Tut4GravitySolver{W}
    wave::W
    scheme::Symbol
    h::Float64
end
function WaterWaveBase.evolve!(u, s::Tut4GravitySolver, T::Real)
    b, c = s.wave.problem.linear.b, s.wave.problem.linear.c
    n = max(1, round(Int, T / s.h)); h = T / n; η, ψ = u
    if s.scheme === :midpoint
        for _ in 1:n, j in eachindex(η)
            a = -b[j] * c * (h / 2)^2; d = 1 + a; η0, ψ0 = η[j], ψ[j]
            η[j] = ((1 - a) * η0 + h * b[j] * ψ0) / d
            ψ[j] = (h * c * η0 + (1 - a) * ψ0) / d
        end
    else
        for _ in 1:n, j in eachindex(η)
            bj = b[j]; η0, ψ0 = η[j], ψ[j]
            k1η = bj * ψ0;             k1ψ = c * η0
            k2η = bj * (ψ0 + h*k1ψ/2); k2ψ = c * (η0 + h*k1η/2)
            k3η = bj * (ψ0 + h*k2ψ/2); k3ψ = c * (η0 + h*k2η/2)
            k4η = bj * (ψ0 + h*k3ψ);   k4ψ = c * (η0 + h*k3η)
            η[j] = η0 + h * (k1η + 2k2η + 2k3η + k4η) / 6
            ψ[j] = ψ0 + h * (k1ψ + 2k2ψ + 2k3ψ + k4ψ) / 6
        end
    end
    return u
end
WaterWaveBase.reverse_flow!(u, ::Tut4GravitySolver) = (u[2] .= .-u[2]; u)
WaterWaveBase.energy(s::Tut4GravitySolver, u) =
    conserved_quantities(s.wave, u).energy

tut4_w = wave(:linear)
@assert isapprox(tut4_w.parameters.ω,
                 linear_dispersion(tut4_w.parameters.k, tut4_w.parameters.d,
                                   tut4_w.parameters.g); rtol = 1e-12)
@assert 0.8 < tut4_w.parameters.ω * 0.2 < 1.0
println("Linear wave ω = ", round(tut4_w.parameters.ω; digits = 4),
        " rad/s, period = ", round(2π / tut4_w.parameters.ω; digits = 4),
        " s, ω h = ", round(tut4_w.parameters.ω * 0.2; digits = 3))
##
tut4_durs = [1.0, 5.0, 10.0, 20.0]
tut4_mid = time_reversal_benchmark(
    Tut4GravitySolver(tut4_w, :midpoint, 0.2), tut4_w.initial;
    durations = tut4_durs, repeats = 0)
tut4_rk4 = time_reversal_benchmark(
    Tut4GravitySolver(tut4_w, :rk4, 0.2), tut4_w.initial;
    durations = tut4_durs, repeats = 0)
tut4_fwd = evolve!(deepcopy(tut4_w.initial),
                   Tut4GravitySolver(tut4_w, :midpoint, 0.2), 20.0)
tut4_phase = relative_error(tut4_fwd, exact_solution(tut4_w, 20.0))
@assert tut4_phase > 0.1
@assert all(r -> iszero(r.involution_error) &&
                 r.return_error < 1e-13 && r.energy_drift < 1e-13,
            tut4_mid)
@assert all(r -> iszero(r.involution_error), tut4_rk4)
@assert tut4_rk4[end].return_error > 0.4 &&
        tut4_rk4[end].energy_drift > 0.65

println("T (s) | mid return | mid ΔE/E | rk4 return | rk4 ΔE/E | inv")
for (rm, rr) in zip(tut4_mid, tut4_rk4)
    println(lpad(Int(rm.duration), 5), " | ",
            lpad(round(rm.return_error; sigdigits = 2), 10), " | ",
            lpad(round(rm.energy_drift; sigdigits = 2), 8), " | ",
            lpad(round(rr.return_error; sigdigits = 3), 10), " | ",
            lpad(round(rr.energy_drift; sigdigits = 3), 8), " | ",
            rm.involution_error)
end
println("Midpoint forward phase error at T = 20 s: ",
        round(tut4_phase; sigdigits = 3))
##
tut4_atlases = (
    reference_atlas(:v_basin_symmetric; points = [0, 1 // 2],
                    times = [1 // 4], digits = 50, fields = (:η, :ψ)),
    reference_atlas(:stoker_dambreak; points = [-2, 2],
                    times = [1], digits = 50, fields = (:H, :u, :region)),
    reference_atlas(:isgn_solitary; points = [0, 1],
                    times = [0], digits = 50, fields = (:η, :H, :u)),
)
tut4_guarded = try
    reference_atlas(benchmark(:stoker_dambreak);
                    points = [0], times = [1], digits = 50); false
catch e
    e isa ArgumentError
end
@assert tut4_guarded
println("H(2, 1) = ", tut4_atlases[2][2].H)
##
function tut4_verify_csv(tbl)
    csv = sprint(show, MIME("text/csv"), tbl)
    md = sprint(show, MIME("text/markdown"), tbl)
    lines = split(chomp(csv), '\n')
    cols = Symbol.(split(lines[1], ','))
    max_rel = setprecision(BigFloat, 256) do
        err = zero(BigFloat)
        for line in lines[2:end]
            vals = split(line, ',')
            b = benchmark(Symbol(vals[1]); T = BigFloat)
            exact = evaluate(b, parse(BigFloat, vals[2]),
                             parse(BigFloat, vals[3]))
            for j in 4:length(cols)
                v = exact[cols[j]]
                if v isa AbstractFloat
                    p = parse(BigFloat, vals[j])
                    r = iszero(v) ? abs(p) : abs(p - v) / abs(v)
                    err = max(err, r)
                    @assert occursin(vals[j], md)
                else
                    @assert Symbol(vals[j]) == v
                end
            end
        end
        return err
    end
    return Float64(max_rel), lines[1], length(csv), length(md)
end

for tbl in tut4_atlases
    err, hdr, ncsv, nmd = tut4_verify_csv(tbl)
    @assert err < 5e-50
    println(rpad(string(tbl[1].case), 18), "err = ",
            round(err; sigdigits = 2), ", ", hdr,
            " (", ncsv, "/", nmd, " B)")
end
