# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Measured data for the analytical benchmark portraits, solver-agnostic
# work-precision sweep, time-reversal check and 50-digit reference atlas.

using FFTW: fft, ifft, fftfreq
import WaterWaveBase

function analytical_portraits()
    # 1. Closed basins: V-basin rocking & symmetric modes (peak ωt = π/2) and rectangular modes 1, 2.
    #    Each V-basin mode is plotted strictly up to its intersection with the 45° rigid walls z = |x| - d
    #    so the amplified free surface never penetrates the bed.
    br = benchmark(:v_basin_rocking; a = 0.08)
    bs = benchmark(:v_basin_symmetric; a = 0.08)
    b1 = benchmark(:rectangular_sloshing; a = 0.08, mode = 1)
    b2 = benchmark(:rectangular_sloshing; a = 0.08, mode = 2)
    t_r = π / (2 * br.parameters.ω)
    t_s = π / (2 * bs.parameters.ω)
    t_1 = π / (2 * b1.parameters.ω)
    t_2 = π / (2 * b2.parameters.ω)
    # Exact intersection of symmetric mode η_sym(x) with the right 45° wall z = x - d
    x_sym = 1.08
    for _ in 1:16
        f = evaluate(bs, x_sym, t_s).η - (x_sym - 1.0)
        h = 1e-7
        df = (evaluate(bs, x_sym + h, t_s).η - evaluate(bs, x_sym - h, t_s).η) / (2h) - 1.0
        x_sym -= f / df
    end
    basin_rows = NamedTuple[]
    for x in range(-1.18, 1.18; length = 237)
        push!(basin_rows, (; series = "vbed", x, y = abs(x) - 1.0))
    end
    for x in range(-1.0 / 1.08, 1.0 / 0.92; length = 201)
        push!(basin_rows, (; series = "vrock", x, y = evaluate(br, x, t_r).η))
    end
    for x in range(-x_sym, x_sym; length = 201)
        push!(basin_rows, (; series = "vsym", x, y = evaluate(bs, x, t_s).η))
    end
    for x in range(0.0, 2π; length = 201)
        push!(basin_rows, (; series = "rm1", x, y = evaluate(b1, x, t_1).η))
        push!(basin_rows, (; series = "rm2", x, y = evaluate(b2, x, t_2).η))
    end
    save("analytical_basins", basin_rows)

    # 2. Run-up: Carrier-Greenspan periodic (max run-up λ = π/2, max run-down λ = 3π/2)
    #    and Thacker planar canal (t = 0 and t = T/2).
    cg = benchmark(:carrier_greenspan_periodic; A = 0.6, k = 1.0)
    runup_rows = NamedTuple[]
    for (tag, λ) in (("cg_up", π / 2), ("cg_down", 3π / 2))
        for σ in range(0.0, 6.0; length = 180)
            s = evaluate(cg, σ, λ; chart = :hodograph)
            push!(runup_rows, (; series = tag, x = s.x, y = s.η, bed = -s.x))
        end
    end
    tp = benchmark(:thacker_planar; d0 = 1.0, L = 10.0, η0 = 3.0)
    T_tp = conserved_quantities(tp).period
    for (tag, t) in (("thacker_0", 0.0), ("thacker_half", T_tp / 2))
        sh = shoreline(tp, t)
        for x in range(sh.x_left, sh.x_right; length = 160)
            s = evaluate(tp, x, t)
            push!(runup_rows, (; series = tag, x, y = s.η, bed = -bathymetry(tp, x)))
        end
    end
    save("analytical_runup", runup_rows)

    # 3. Shallow-water: Ritter vs Stoker dam-breaks, MSV steep-bed steady flow, iSGN(β) solitary.
    brit = benchmark(:ritter_dambreak; h_L = 2.0)
    bstk = benchmark(:stoker_dambreak; h_L = 2.0, h_R = 0.5)
    msv_sup = benchmark(:msv_steady_flow; branch = :supercritical, u0 = 2.0)
    msv_sub = benchmark(:msv_steady_flow; branch = :subcritical, u0 = 0.2)
    isgn_0 = benchmark(:isgn_solitary; a = 0.5, β = 0.0)
    isgn_opt = benchmark(:isgn_solitary; a = 0.5, β = 2 / 15)
    shallow_rows = NamedTuple[]
    for x in range(-6.0, 10.0; length = 240)
        push!(shallow_rows, (; panel = "dambreak", x,
            a = evaluate(brit, x, 1.0).H,
            b = evaluate(bstk, x, 1.0).H,
            bed = 0.0))
    end
    for x in range(-4.0, 4.0; length = 200)
        push!(shallow_rows, (; panel = "msv", x,
            a = evaluate(msv_sup, x, 0.0).η,
            b = evaluate(msv_sub, x, 0.0).η,
            bed = -bathymetry(msv_sup, x)))
    end
    for x in range(-10.0, 10.0; length = 200)
        push!(shallow_rows, (; panel = "isgn", x,
            a = evaluate(isgn_0, x, 0.0).η,
            b = evaluate(isgn_opt, x, 0.0).η,
            bed = 0.0))
    end
    save("analytical_shallow", shallow_rows)
end

struct DocMidpointOsc
    ω::Float64
    dt::Float64
end
function WaterWaveBase.evolve!(s::Vector{Float64}, m::DocMidpointOsc, T::Real)
    n = max(1, round(Int, T / m.dt))
    h = T / n
    a = (m.ω * h / 2)^2
    c1, c2 = (1 - a) / (1 + a), (m.ω * h) / (1 + a)
    for _ in 1:n
        q, p = s[1], s[2]
        s[1], s[2] = c1 * q + c2 * p, -c2 * q + c1 * p
    end
    return s
end
WaterWaveBase.reverse_flow!(s::Vector{Float64}, ::DocMidpointOsc) = (s[2] = -s[2]; s)
WaterWaveBase.energy(::DocMidpointOsc, s::Vector{Float64}) = (s[1]^2 + s[2]^2) / 2

struct DocEulerOsc
    ω::Float64
    dt::Float64
end
function WaterWaveBase.evolve!(s::Vector{Float64}, m::DocEulerOsc, T::Real)
    n = max(1, round(Int, T / m.dt))
    h = T / n
    for _ in 1:n
        q, p = s[1], s[2]
        s[1], s[2] = q + h * m.ω * p, p - h * m.ω * q
    end
    return s
end
WaterWaveBase.reverse_flow!(s::Vector{Float64}, ::DocEulerOsc) = (s[2] = -s[2]; s)
WaterWaveBase.energy(::DocEulerOsc, s::Vector{Float64}) = (s[1]^2 + s[2]^2) / 2

function solver_measurements()
    b = benchmark(:bbm_solitary; L = 50.0)
    function run_bbm(case, N; fd2::Bool)
        p = case.parameters
        L, dx = 2 * p.L, 2 * p.L / N
        xs = [-p.L + j * dx for j in 0:N-1]
        η = [evaluate(case, xi, 0.0).η for xi in xs]
        k = fftfreq(N, N) .* (2π / L)
        θ = 2π .* (0:N-1) ./ N
        d1 = fd2 ? im .* sin.(θ) ./ dx : im .* k
        d2 = fd2 ? (2 .* cos.(θ) .- 2) ./ dx^2 : -(k .^ 2)
        fac = @. -d1 / (1 - (p.d^2 / 6) * d2)
        rhs(u) = real.(ifft(fac .* (p.c0 .* fft(u) .+ (3 * p.c0 / (4 * p.d)) .* fft(u .^ 2))))
        nsteps = max(40, N)
        dt = 2.0 / nsteps
        for _ in 1:nsteps
            k1 = rhs(η)
            k2 = rhs(η .+ (dt / 2) .* k1)
            k3 = rhs(η .+ (dt / 2) .* k2)
            k4 = rhs(η .+ dt .* k3)
            η .+= (dt / 6) .* (k1 .+ 2 .* k2 .+ 2 .* k3 .+ k4)
        end
        ref = [evaluate(case, xi, 2.0).η for xi in xs]
        return (; error = relative_error(η, ref), cost = Float64(4 * nsteps * N), points = N)
    end
    tbl = compare_solvers(b,
        "Fourier spectral" => (c, N) -> run_bbm(c, N; fd2 = false),
        "2nd-order FD" => (c, N) -> run_bbm(c, N; fd2 = true);
        settings = [32, 64, 128, 256, 512, 1024], repeats = 1)
    prices = Dict(r.method => r[3] for r in cost_at(tbl, 1e-3; cost = :cost))
    save("solver_sweep", [(; r.method, setting = r.setting, r.error, r.cost,
                             price = prices[r.method]) for r in tbl])

    # Long-horizon time-reversal comparison
    durs = [0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 10.0]
    t_mid = time_reversal_benchmark(DocMidpointOsc(2.0, 0.05), [1.0, 0.0]; durations = durs, repeats = 0)
    t_eul = time_reversal_benchmark(DocEulerOsc(2.0, 0.05), [1.0, 0.0]; durations = durs, repeats = 0)
    save("reversal_sweep", [
        [(; method = "Implicit midpoint", r.duration, r.return_error, r.energy_drift) for r in t_mid];
        [(; method = "Explicit Euler", r.duration, r.return_error, r.energy_drift) for r in t_eul];
    ])

    # High-precision 50-digit atlas showcase rows (30 digits displayed cleanly in book table)
    a_v = reference_atlas(:v_basin_symmetric; points = [0, 1 // 2], times = [1 // 4], digits = 25, fields = (:η, :ψ))
    a_s = reference_atlas(:stoker_dambreak; points = [-2, 2], times = [1], digits = 25, fields = (:H, :u))
    a_i = reference_atlas(:isgn_solitary; points = [0, 1], times = [0], digits = 25, fields = (:η, :u))
    atlas_rows = [
        (; case = "v_basin_symmetric", coord = "(0, 0.25)", field = "η", value = a_v[1].η),
        (; case = "v_basin_symmetric", coord = "(0.5, 0.25)", field = "ψ", value = a_v[2].ψ),
        (; case = "stoker_dambreak", coord = "(-2, 1)", field = "H", value = a_s[1].H),
        (; case = "stoker_dambreak", coord = "(2, 1)", field = "u", value = a_s[2].u),
        (; case = "isgn_solitary", coord = "(1, 0)", field = "η", value = a_i[2].η),
    ]
    save("atlas_sample", atlas_rows)
end

module _TutShallowMeasure
    using WaterWaveBenchmarks
    redirect_stdout(devnull) do
        include(joinpath(@__DIR__, "examples", "tut_shallow.jl"))
    end
end

function tutorial_measurements()
    r_rus = _TutShallowMeasure.FVScheme(1.0, false)(_TutShallowMeasure.sw_dam, 160)
    r_mh = _TutShallowMeasure.FVScheme(1.0, true)(_TutShallowMeasure.sw_dam, 160)
    prof_rows = NamedTuple[]
    for i in eachindex(r_rus.xs)
        x = r_rus.xs[i]
        -8.0 <= x <= 8.0 || continue
        push!(prof_rows, (; x, exact = r_rus.h_ref[i],
                            rusanov = r_rus.h[i], muscl = r_mh.h[i]))
    end
    save("tut_shallow_profiles", prof_rows)

    price_map = Dict((r.case, r.method) => r[3] for r in _TutShallowMeasure.sw_work)
    work_rows = [(; case = string(r.case), r.method, grid = r.setting,
                    r.error, r.cost, price = price_map[(r.case, r.method)])
                 for r in _TutShallowMeasure.sw_tbl]
    save("tut_shallow_work", work_rows)
end

analytical_portraits()
solver_measurements()
tutorial_measurements()
