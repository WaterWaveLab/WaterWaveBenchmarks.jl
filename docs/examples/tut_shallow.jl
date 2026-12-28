# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBenchmarks

sw_dam = benchmark(:stoker_dambreak; h_L = 2.0, h_R = 0.5)
sw_th = benchmark(:thacker_planar; d0 = 1.0, L = 10.0, η0 = 2.0)
sw_qd = conserved_quantities(sw_dam)
sw_qt = conserved_quantities(sw_th)
sw_half = sw_qt.period / 2
@assert abs(sw_qd.shock_speed * (sw_qd.plateau_depth - 0.5) -
            sw_qd.plateau_depth * sw_qd.plateau_velocity) < 1e-14
@assert sw_qt.volume ≈ 40 / 3

fv_minmod(a, b) = a * b > 0 ? copysign(min(abs(a), abs(b)), a) : 0.0
fv_phys(h, u, g) = (h * u, h * u^2 + 0.5 * g * h^2)
function fv_rusanov(hL, uL, hR, uR, g)
    f1L, f2L = fv_phys(hL, uL, g); f1R, f2R = fv_phys(hR, uR, g)
    s = max(abs(uL) + sqrt(g * hL), abs(uR) + sqrt(g * hR))
    return 0.5 * (f1L + f1R) - 0.5 * s * (hR - hL),
           0.5 * (f2L + f2R) - 0.5 * s * (hR * uR - hL * uL)
end

println("Stoker plateau H_m = ", round(sw_qd.plateau_depth; digits = 4),
        " m, bore speed S = ", round(sw_qd.shock_speed; digits = 4), " m/s")
println("Thacker half-period T/2 = ", round(sw_half; digits = 4),
        " s, area = ", round(sw_qt.volume; digits = 4), " m^2")
##
function fv_cell_states(h, eta, zb, u, i, hr, g, dry, muscl)
    hl, hri, zl, zr, ul, ur = h[i], h[i], zb[i], zb[i], u[i], u[i]
    if muscl && 1 < i < length(h)
        sh = fv_minmod(h[i] - h[i-1], h[i+1] - h[i])
        se = fv_minmod(eta[i] - eta[i-1], eta[i+1] - eta[i])
        su = fv_minmod(u[i] - u[i-1], u[i+1] - u[i])
        hl, hri = h[i] - 0.5 * sh, h[i] + 0.5 * sh
        zl, zr = eta[i] - 0.5 * se - hl, eta[i] + 0.5 * se - hri
        ul, ur = u[i] - 0.5 * su, u[i] + 0.5 * su
        if hl > dry && hri > dry
            f1l, f2l = fv_phys(hl, ul, g); f1r, f2r = fv_phys(hri, ur, g)
            sc = 0.5 * g * (hl + hri) * (zl - zr)
            dhp, dqp = hr * (f1l - f1r), hr * (f2l - f2r + sc)
            if hl + dhp > dry && hri + dhp > dry
                ul = (hl * ul + dqp) / (hl + dhp)
                ur = (hri * ur + dqp) / (hri + dhp)
                hl, hri = hl + dhp, hri + dhp
            end
        end
    end
    return hl, hri, zl, zr, ul, ur
end

let zb = [-0.8, -0.5, -0.1], eta = fill(0.0, 3)
    h = eta .- zb; u = zeros(3)
    hl, hri, zl, zr, ul, ur =
        fv_cell_states(h, eta, zb, u, 2, 0.05, 9.81, 1e-8, true)
    @assert abs(hl + zl) < 1e-15 && abs(hri + zr) < 1e-15 &&
            abs(ul) < 1e-15 && abs(ur) < 1e-15
    println("MUSCL lake-at-rest predictor: max |eta| = ",
            round(max(abs(hl + zl), abs(hri + zr)); sigdigits = 2),
            ", max |u| = ", round(max(abs(ul), abs(ur)); sigdigits = 2))
end
##
function fv_run(dx::Float64, g::Float64, zb::Vector{Float64},
                h::Vector{Float64}, q::Vector{Float64},
                t_end::Float64, muscl::Bool)
    N, inv_dx, dry = length(h), 1.0 / dx, 1e-8
    hL, hR, uL, uR = similar(h), similar(h), similar(h), similar(h)
    zL, zR, eta, u = similar(h), similar(h), similar(h), similar(h)
    dh, dq = similar(h), similar(h); t, sweeps, min_h = 0.0, 0, Inf
    while t < t_end - 1e-12
        smax = 1e-12
        @inbounds for i in 1:N
            hi = h[i]; eta[i] = hi + zb[i]; u[i] = hi > dry ? q[i] / hi : 0.0
            hi > dry && (smax = max(smax, abs(u[i]) + sqrt(g * hi)))
        end
        dt = min(0.45 * dx / smax, t_end - t); hr = 0.5 * dt * inv_dx
        @inbounds for i in 1:N
            hL[i], hR[i], zL[i], zR[i], uL[i], uR[i] =
                fv_cell_states(h, eta, zb, u, i, hr, g, dry, muscl)
            dh[i] = 0.0
            dq[i] = 0.5 * g * (hL[i] + hR[i]) * (zL[i] - zR[i]) * inv_dx
        end
        @inbounds for i in 0:N
            hl, ul, zl = i == 0 ? (hL[1], uL[1], zL[1]) :
                                  (hR[i], uR[i], zR[i])
            hri, ur, zr = i == N ? (hR[N], uR[N], zR[N]) :
                                   (hL[i+1], uL[i+1], zL[i+1])
            zs = max(zl, zr)
            hls = max(0.0, hl + zl - zs); hrs = max(0.0, hri + zr - zs)
            f1, f2 = fv_rusanov(hls, ul, hrs, ur, g)
            pL = 0.5 * g * (hl^2 - hls^2); pR = 0.5 * g * (hri^2 - hrs^2)
            i >= 1 && (dh[i] -= f1 * inv_dx; dq[i] -= (f2 + pL) * inv_dx)
            i < N && (dh[i+1] += f1 * inv_dx; dq[i+1] += (f2 + pR) * inv_dx)
        end
        @inbounds for i in 1:N
            h[i] += dt * dh[i]; q[i] += dt * dq[i]
            min_h = min(min_h, h[i]); h[i] <= dry && (q[i] = 0.0)
        end
        t += dt; sweeps += 1
    end
    return h, min_h, sweeps
end

let dom = domain(sw_th), N = 80
    xlo, xhi = dom.bounds[1]; dx = (xhi - xlo) / N
    xs = [xlo + (i - 0.5) * dx for i in 1:N]
    zb = [-bathymetry(sw_th, x) for x in xs]
    hlake = [max(0.0, -0.2 - z) for z in zb]
    h1, mh1, _ = fv_run(dx, dom.gravity, zb, copy(hlake), zeros(N), 2.0, true)
    wb = maximum(abs, h1 .- hlake); @assert wb < 1e-14 && mh1 >= 0.0
    println("Lake-at-rest error: ", round(wb; sigdigits = 2),
            ", min H = ", mh1, " m")
end
##
struct FVScheme; t_end::Float64; muscl::Bool; end
function (s::FVScheme)(b, N::Int)
    dom = domain(b); xlo, xhi = dom.bounds[1]
    g, dx = Float64(dom.gravity), Float64(xhi - xlo) / N
    xs = [xlo + (i - 0.5) * dx for i in 1:N]
    zb = [Float64(-bathymetry(b, x)) for x in xs]
    h0 = [Float64(evaluate(b, x, 0.0).H) for x in xs]
    q0 = [h0[i] * Float64(evaluate(b, xs[i], 0.0).u) for i in 1:N]
    v0 = sum(h0) * dx
    h, min_h, sweeps = fv_run(dx, g, zb, h0, q0, s.t_end, s.muscl)
    h_ref = [Float64(evaluate(b, x, s.t_end).H) for x in xs]
    drift = v0 > 0 ? abs(sum(h) * dx - v0) / v0 : 0.0
    return (; xs, h, h_ref, min_h, error = relative_error(h, h_ref),
              cost = Float64(sweeps * N), invariant_drift = drift, points = N)
end

sw_dam_rus = FVScheme(1.0, false)(sw_dam, 160)
sw_dam_mh = FVScheme(1.0, true)(sw_dam, 160)
sw_th_run = FVScheme(sw_half, true)(sw_th, 160)
sw_sh = shoreline(sw_th, sw_half)
sw_wet = findall(>(1e-4), sw_th_run.h)
sw_dx = sw_th_run.xs[2] - sw_th_run.xs[1]
sw_sh_err = max(abs(sw_th_run.xs[first(sw_wet)] - sw_sh.x_left),
                abs(sw_th_run.xs[last(sw_wet)] - sw_sh.x_right))
@assert sw_dam_mh.error < 0.6 * sw_dam_rus.error
@assert sw_th_run.min_h >= 0.0 && sw_th_run.invariant_drift < 1e-13
@assert sw_sh_err < sw_dx

println("Stoker (N = 160): Rusanov err = ",
        round(sw_dam_rus.error; sigdigits = 3),
        ", MUSCL-Hancock err = ", round(sw_dam_mh.error; sigdigits = 3))
println("Thacker (N = 160): min H = ", sw_th_run.min_h,
        " m, shoreline err = ", round(sw_sh_err; digits = 4), " m")
##
sw_tbl_dam = compare_solvers(sw_dam,
    "Rusanov" => FVScheme(1.0, false),
    "MUSCL-Hancock" => FVScheme(1.0, true);
    settings = [80, 160, 320, 640], repeats = 1)
sw_tbl_th = compare_solvers(sw_th,
    "Rusanov" => FVScheme(sw_half, false),
    "MUSCL-Hancock" => FVScheme(sw_half, true);
    settings = [20, 40, 80, 160, 320], repeats = 1)
sw_tbl = [sw_tbl_dam; sw_tbl_th]
@assert all(r -> isempty(r.failure), sw_tbl)

sw_work = cost_at(sw_tbl, 0.02; cost = :cost)
sw_sec = cost_at(sw_tbl, 0.02; cost = :seconds)
sw_score = score_methods(sw_tbl, 0.02; cost = :cost)
sw_sec_score = score_methods(sw_tbl, 0.02; cost = :seconds)
sw_loo = leave_one_out(sw_tbl, 0.02; cost = :cost)
@assert all(r -> !ismissing(r[3]) && r[3] > 0, sw_work)
@assert all(r -> !ismissing(r[3]) && r[3] > 0, sw_sec)
@assert sw_score.leader == "MUSCL-Hancock" &&
        sw_sec_score.leader == "MUSCL-Hancock"
@assert all(r -> r.leader == "MUSCL-Hancock", sw_loo)

for r in sw_work
    println(rpad(string(r.case), 17), rpad(r.method, 15),
            "work at 0.02: ", round(Int, r[3]))
end
println("Wall-clock leader at 0.02: ", sw_sec_score.leader)
for r in sw_score.ranking
    println("Rank ", r.rank, ": ", rpad(r.method, 15),
            "mean = ", round(r.mean_ratio; digits = 2),
            ", worst = ", round(r.worst_ratio; digits = 2))
end
println("Leave-one-out leaders: ",
        join([r.leader for r in sw_loo], ", "))
