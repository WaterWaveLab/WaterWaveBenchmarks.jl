# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBenchmarks, LinearAlgebra

vb_rock = benchmark(:v_basin_rocking)
vb_sym = benchmark(:v_basin_symmetric)
vb_dom = domain(vb_rock)
vb_q_rock = conserved_quantities(vb_rock)
vb_q_sym = conserved_quantities(vb_sym)
vb_sh = shoreline(vb_rock, 0.4)
vb_int = evaluate(vb_sym, 0.4, -0.6, 0.4)
@assert vb_dom.depth == 1.0 && bathymetry(vb_rock, 0.25) == 0.75
@assert abs(vb_int.u - vb_int.w) < 1e-14

println("Basin depth d = ", vb_dom.depth, " m, rock shoreline x_R = ",
        round(vb_sh.x_right; digits = 4), " m")
println("Frequencies: rock ", round(vb_q_rock.frequency; digits = 4),
        ", sym ", round(vb_q_sym.frequency; digits = 4), " rad/s")
println("Right-wall normal flux |u - w|/sqrt(2) = ",
        round(abs(vb_int.u - vb_int.w) / sqrt(2); sigdigits = 2))
##
function vb_fit(d::Float64, xs_s::Vector{Float64}, psi_s::Vector{Float64},
                xs::Vector{Float64}, M::Int, walls::Bool)
    R, nc, ks, kw = sqrt(2) * d, 2M + 1, length(xs_s), walls ? M + 4 : 0
    A, rhs = zeros(ks + 2kw, nc), zeros(ks + 2kw)
    for j in 1:ks
        wc, p = (d + im * xs_s[j]) / R, 1.0 + 0.0im
        A[j, 1], rhs[j] = 1.0, psi_s[j]
        for n in 1:M
            p *= wc; A[j, 2n], A[j, 2n + 1] = real(p), imag(p)
        end
    end
    if walls
        row = ks
        for sgn in (1.0, -1.0), j in 1:kw
            row += 1
            z0 = 0.5 * d * (1 - cos(pi * (j - 0.5) / kw))
            wc = (z0 + im * sgn * z0) / R
            fac, p = 0.5 * (sgn * im - 1.0), 1.0 + 0.0im
            for n in 1:M
                g = fac * n * p; A[row, 2n], A[row, 2n + 1] = real(g), imag(g)
                p *= wc
            end
        end
    end
    c, psi_num, w_num = A \ rhs, zeros(length(xs)), zeros(length(xs))
    for (j, x) in enumerate(xs)
        wc, p, val, wz = (d + im * x) / R, 1.0 + 0.0im, c[1], 0.0
        for n in 1:M
            g = (n / R) * p; wz += c[2n] * real(g) + c[2n + 1] * imag(g)
            p *= wc; val += c[2n] * real(p) + c[2n + 1] * imag(p)
        end
        psi_num[j], w_num[j] = val, wz
    end
    return psi_num, w_num, Float64(size(A, 1) * nc^2)
end

struct VBasinTrefftz; t::Float64; walls::Bool; end
function (s::VBasinTrefftz)(b, M::Int)
    d, ks = Float64(b.parameters.d), 2M + 6
    xs_s = [d * cos(pi * (j - 0.5) / ks) for j in 1:ks]
    psi_s = [Float64(evaluate(b, x, s.t).ψ) for x in xs_s]
    xs = collect(range(-d, d; length = 65))
    psi_num, w_num, work = vb_fit(d, xs_s, psi_s, xs, M, s.walls)
    psi_ref = [Float64(evaluate(b, x, s.t).ψ) for x in xs]
    w_ref = [Float64(evaluate(b, x, s.t).w) for x in xs]
    return (; error = relative_error(w_num, w_ref),
              psi_error = relative_error(psi_num, psi_ref),
              cost = work, points = 2M + 1)
end

vb_r_ok = VBasinTrefftz(0.4, true)(vb_rock, 4)
@assert vb_r_ok.error < 1e-14 && vb_r_ok.psi_error < 1e-14
println("Rocking DtN error (M = 4): w err = ",
        round(vb_r_ok.error; sigdigits = 2),
        ", psi err = ", round(vb_r_ok.psi_error; sigdigits = 2))
##
vb_s_bad = VBasinTrefftz(0.4, false)(vb_sym, 12)
@assert vb_s_bad.psi_error < 1e-9 && vb_s_bad.error > 0.2
println("Symmetric without walls (M = 12): psi err = ",
        round(vb_s_bad.psi_error; sigdigits = 2),
        ", w err = ", round(vb_s_bad.error; sigdigits = 3))
##
vb_tbl = compare_solvers(vb_sym,
    "Trefftz (walls)" => VBasinTrefftz(0.4, true),
    "Trefftz (no walls)" => VBasinTrefftz(0.4, false);
    settings = [4, 6, 8, 10, 12], repeats = 0)
vb_prices = cost_at(vb_tbl, 1e-6; cost = :cost)
@assert !ismissing(vb_prices[1][3]) && vb_prices[1].smallest_error < 1e-6
@assert ismissing(vb_prices[2][3]) && vb_prices[2].smallest_error > 0.2

for r in vb_prices
    work = ismissing(r[3]) ? "none" : string(round(Int, r[3]))
    println(rpad(r.method, 20), "work at 1e-6: ", rpad(work, 8),
            "min err: ", round(r.smallest_error; sigdigits = 3))
end
