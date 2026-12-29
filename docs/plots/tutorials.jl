# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Only the drawings persist. Each animation and its printed panels read the same rows.
function record(f, dir, key, columns)
    open(joinpath(dir, key * ".csv"), "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, columns)
        f((args...) -> println(io, join(args, ",")))
    end
end

using WaterWaveBenchmarks, WaterWaveBase

# Use the tutorial's solver definitions directly, omitting the expensive final
# two-wave run and the timing comparisons. The delimiters are those of the manual.
module FirstWave
    path = joinpath(@__DIR__, "../examples/first.jl")
    blocks = split(read(path, String), "\n##\n")
    include_string(@__MODULE__, join(blocks[1:2], "\n"), path)
end
include("../examples/tut_basin.jl")
include("../examples/tut_runup_isgn.jl")
include("../examples/tut_atlas_reversal.jl")

function first_wave(dir)
    p, x = FirstWave.p, FirstWave.x
    wrong = FirstWave.LongWaves(p.box; sign=-1)
    record(dir, "first", "time_s,x_m,exact_m,wrong_sign_m") do row
        for t in 0:0.25:10
            state = FirstWave.Sea(copy(FirstWave.û))
            t > 0 && evolve!(state, wrong, t)
            eta = surface_elevation(wrong, state)
            ref = FirstWave.solitary.(x, t)
            if t == 10
                @assert maximum(abs, eta - ref) > 0.3 && FirstWave.gap < 1e-9
            end
            for i in eachindex(x)
                row(t, x[i], ref[i], eta[i])
            end
        end
    end
end

function basin(dir)
    record(dir, "basin", "x_m,z_m,u_m_s,w_m_s") do row
        for j in 1:9, i in -j:2:j
            x, z = i/10, j/10-1
            v = evaluate(vb_sym, x, z, 0.4)
            if abs(i) == j
                @assert abs(sign(i)*v.u-v.w) < 1e-13
            end
            row(x, z, v.u, v.w)
        end
    end
    record(dir, "walls", "degree,enforced,omitted,surface_omitted") do row
        for m in 4:2:12
            good = VBasinTrefftz(0.4, true)(vb_sym, m)
            bad = VBasinTrefftz(0.4, false)(vb_sym, m)
            row(m, good.error, bad.error, bad.psi_error)
        end
    end
    record(dir, "standing", "time_s,x_m,elevation_cm") do row
        for j in 0:47, x in -1:0.01:1
            t = vb_q_sym.period * j / 48
            row(t, x, 100evaluate(vb_sym, x, t).η)
        end
    end
end

function shallow(dir)
    dam = benchmark(:stoker_dambreak; h_L=2.0, h_R=0.5)
    record(dir, "fronts", "time_s,left_m,right_m,bore_m") do row
        for t in 0:0.01:1
            p = shoreline(dam, t)
            row(t, p.x_tail, p.x_head, p.x_shock)
        end
    end
    canal = benchmark(:thacker_planar; d0=1.0, L=10.0, η0=2.0)
    period = conserved_quantities(canal).period
    record(dir, "canal", "time_s,x_m,bed_m,elevation_m,wet") do row
        for j in 0:47
            t = period * j / 48
            a, b = shoreline(canal, t)
            @assert b-a ≈ 20
            for x in sort!([collect(-14:0.1:14); a; b])
                s = evaluate(canal, x, t)
                row(t, x, -bathymetry(canal, x), s.η, Int(a <= x <= b))
            end
        end
    end
end

# Invert the shoreline clock at equal PHYSICAL times. Holding the hodograph
# parameter fixed throughout a frame would sample different physical times.
function shore_at(t)
    lo, hi = -2t-1, -2t+1
    for _ in 1:60
        mid = (lo+hi)/2
        if shoreline(tut3_bay, mid).t > t
            lo = mid
        else
            hi = mid
        end
    end
    point = shoreline(tut3_bay, (lo+hi)/2)
    @assert abs(point.t-t) < 1e-13
    return point
end

function runup(dir)
    record(dir, "bay", "time,x,bed,elevation,wet") do row
        for j in 0:47
            t = π * j / 48
            sh = shore_at(t)
            for x in sort!([collect(-.1:.002:.5); sh.x_s])
                s = evaluate(tut3_bay, x, t; chart=:physical)
                @assert s.H >= 0 && s.wet == (x >= sh.x_s - 1e-14)
                row(t, x, -bathymetry(tut3_bay, x), s.η, Int(s.wet))
            end
        end
    end
    record(dir, "shore", "time,runup,velocity") do row
        for t in range(0, π; length=241)
            sh = shore_at(t)
            row(t, sh.runup, sh.u_s)
        end
    end
    record(dir, "solitary", "x_m,serre_m,improved_m") do row
        for x in -12:0.05:12
            row(x, evaluate(tut3_serre, x, 0).η, evaluate(tut3_isgn, x, 0).η)
        end
    end
end

function reversal(dir)
    w = tut4_w
    mid = Tut4GravitySolver(w, :midpoint, 0.2)
    rk = Tut4GravitySolver(w, :rk4, 0.2)
    elevation(u) = real.(first(on_grid(w, u)))
    record(dir, "forward", "x_m,initial_m,exact_m,midpoint_m,rk4_m") do row
        start = elevation(w.initial)
        ref = elevation(exact_solution(w, 20.0))
        m = elevation(tut4_fwd)
        r = elevation(evolve!(deepcopy(w.initial), rk, 20.0))
        for i in eachindex(w.x)
            row(w.x[i], start[i], ref[i], m[i], r[i])
        end
    end
    record(dir, "errors", "time_s,forward_mid,return_mid,return_rk4,energy_rk4") do row
        for (m, r) in zip(tut4_mid, tut4_rk4)
            u = evolve!(deepcopy(w.initial), mid, m.duration)
            row(m.duration, relative_error(u, exact_solution(w, m.duration)),
                m.return_error, r.return_error, r.energy_drift)
        end
    end
    function returned(solver, t)
        u = deepcopy(w.initial)
        for _ in 1:2
            evolve!(u, solver, t)
            reverse_flow!(u, solver)
        end
        return u
    end
    record(dir, "return", "time_s,x_m,midpoint_m,rk4_m") do row
        for j in 1:50
            t = 0.4j
            m, r = returned(mid, t), returned(rk, t)
            @assert relative_error(m, w.initial) < 1e-13
            if j == 50
                @assert relative_error(r, w.initial) ≈ tut4_rk4[end].return_error
            end
            em, er = elevation(m), elevation(r)
            for i in eachindex(w.x)
                row(t, w.x[i], em[i], er[i])
            end
        end
    end
end

mktempdir() do dir
    first_wave(dir)
    basin(dir)
    shallow(dir)
    runup(dir)
    reversal(dir)
    run(`$(only(ARGS)) -B $(joinpath(@__DIR__, "tutorials.py")) $dir`)
end
