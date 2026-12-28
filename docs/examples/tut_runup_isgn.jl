# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBenchmarks

tut3_kw = (; A = 1 // 5, k = 1, m = 3 // 2)
tut3_bay = benchmark(:carrier_greenspan_bay; tut3_kw...)
tut3_q = conserved_quantities(tut3_bay)
tut3_hod = evaluate(tut3_bay, 2, 1 // 2; chart = :hodograph)
tut3_phy = evaluate(tut3_bay, tut3_hod.x, tut3_hod.t; chart = :physical)
@assert tut3_phy.wet && tut3_phy.J_c > 0 && tut3_q.delta_break ≈ 16 / 25
@assert abs(tut3_phy.H - tut3_hod.H) < 1e-13 &&
        abs(tut3_phy.u - tut3_hod.u) < 1e-13

tut3_sh = shoreline(tut3_bay, 1 // 2)
tut3_xd = tut3_sh.x_s - 1 // 4
tut3_dry = evaluate(tut3_bay, tut3_xd, tut3_sh.t; chart = :physical)
@assert !tut3_dry.wet && iszero(tut3_dry.H) && iszero(tut3_dry.u)
@assert tut3_dry.η ≈ -tut3_xd && tut3_sh.J_c >= tut3_q.delta_break

tut3_Hbig, tut3_rtbig = setprecision(BigFloat, 256) do
    b = benchmark(:carrier_greenspan_bay; T = BigFloat, tut3_kw...)
    h = evaluate(b, 2, 1 // 2; chart = :hodograph)
    p = evaluate(b, h.x, h.t; chart = :physical)
    ref = evaluate(b, 1 // 2, 1 // 4; chart = :physical)
    return ref.H, max(abs(p.H - h.H), abs(p.u - h.u), abs(p.σ - 2))
end
@assert Float64(tut3_rtbig) < 1e-74

println("Bay δ_break = ", round(tut3_q.delta_break; digits = 4),
        ", J_c = ", round(tut3_phy.J_c; digits = 4),
        ", dry H = ", tut3_dry.H, " (wet = ", tut3_dry.wet, ")")
for (T, b) in ((Float32, benchmark(:carrier_greenspan_bay;
                                   T = Float32, tut3_kw...)),
               (Float64, tut3_bay))
    h = evaluate(b, 2, 1 // 2; chart = :hodograph)
    p = evaluate(b, h.x, h.t; chart = :physical)
    rt = max(abs(p.H - h.H), abs(p.u - h.u))
    s = evaluate(b, 1 // 2, 1 // 4; chart = :physical)
    rel = Float64(abs(BigFloat(s.H) - tut3_Hbig) / tut3_Hbig)
    @assert rt < 256 * eps(T) && rel < 256 * eps(T)
    println(rpad(string(T), 13), "roundtrip = ",
            round(Float64(rt); sigdigits = 2),
            ", vs BigFloat = ", round(rel; sigdigits = 2))
end
println(rpad("BigFloat/256", 13), "roundtrip = ",
        round(Float64(tut3_rtbig); sigdigits = 2))
##
function tut3_isgn_ode(::Type{T}, β) where {T<:AbstractFloat}
    b = benchmark(:isgn_solitary; T, a = 1 // 4, β)
    d, a, βT = b.parameters.d, b.parameters.a, b.parameters.β
    F, x = one(T) + a / d, T(3) / 2
    h = T === Float64 ? T(1e-3) : T(10)^(-15)
    r(z) = evaluate(b, z, zero(T)).H / d
    r0 = r(x)
    dr = (r(x - 2h) - 8r(x - h) + 8r(x + h) - r(x + 2h)) / (12h)
    rhs = 6 * (r0 - 1)^2 * (F - r0) / (d^2 * ((2 + 3βT) * F - 3βT * r0^3))
    return Float64(abs(dr^2 - rhs)), b
end

tut3_res64, tut3_isgn = tut3_isgn_ode(Float64, 2 // 15)
tut3_sres, tut3_serre = tut3_isgn_ode(Float64, 0)
tut3_resbig, _ = setprecision(BigFloat, 256) do
    tut3_isgn_ode(BigFloat, 2 // 15)
end
@assert tut3_res64 < 1e-12 && tut3_sres < 1e-12 && tut3_resbig < 1e-60
@assert tut3_isgn.parameters.c ≈ tut3_serre.parameters.c
@assert tut3_isgn.parameters.κ < tut3_serre.parameters.κ

tut3_ceil = sqrt(1 + 2 / (3 * (2 / 15))) - 1
tut3_steep = benchmark(:isgn_solitary; a = 144 // 100, β = 2 // 15)
@assert evaluate(tut3_steep, 0.0, 0.0).η ≈ 1.44
tut3_blocked = try
    benchmark(:isgn_solitary; a = 145 // 100, β = 2 // 15); false
catch e
    e isa ArgumentError
end
@assert tut3_blocked

println("iSGN c = ", round(tut3_isgn.parameters.c; digits = 5),
        " (Serre ", round(tut3_serre.parameters.c; digits = 5),
        "), κ = ", round(tut3_isgn.parameters.κ; digits = 5),
        " vs ", round(tut3_serre.parameters.κ; digits = 5))
println("Ceiling a/d < ", round(tut3_ceil; digits = 5),
        ", ODE res: F64 = ", round(tut3_res64; sigdigits = 2),
        ", Big/256 = ", round(tut3_resbig; sigdigits = 2))
##
for (tag, kw) in (("supercritical", (; branch = :supercritical)),
                  ("subcritical", (; branch = :subcritical, u0 = 1 // 5)))
    b = benchmark(:msv_steady_flow; kw...)
    g, d0, u0 = b.parameters.g, b.parameters.d0, b.parameters.u0
    xs = (-2.0, -b.parameters.b_half / sqrt(3), 0.0,
          b.parameters.b_half / sqrt(3), 2.0)
    b_err = maximum(xs) do x
        s = evaluate(b, x, 0.0)
        abs(g * s.η + s.u^2 * (1 + s.d_x^2) / 2 - u0^2 / 2)
    end
    q_err = maximum(x -> abs(evaluate(b, x, 0.0).H *
                             evaluate(b, x, 0.0).u - d0 * u0), xs)
    h_gap = maximum(xs) do x
        s = evaluate(b, x, 0.0)
        abs(g * s.η + s.u^2 / 2 - u0^2 / 2)
    end
    @assert b_err < 1e-14 && q_err < 1e-14 && h_gap > 1e-3
    println("MSV ", rpad(tag, 14), "Bernoulli err = ",
            round(b_err; sigdigits = 2),
            ", hydrostatic gap = ", round(h_gap; sigdigits = 3))
end
