# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Generic-precision verification of all fourteen solver-agnostic analytical
# benchmarks, normalized Bessel eigenfunctions, PDE residuals, boundary
# conditions, moving shorelines, Rankine-Hugoniot jumps and zero allocations.

module AnalyticalTests

using Test, WaterWaveBase, WaterWaveBenchmarks
const W = WaterWaveBenchmarks

# High-order central differences in arbitrary precision T for PDE residual checks.
fd1(f, x::T, h::T) where {T} = (-f(x + 2h) + 8 * f(x + h) - 8 * f(x - h) + f(x - 2h)) / (12 * h)
fd2(f, x::T, h::T) where {T} = (-f(x + 2h) + 16 * f(x + h) - 30 * f(x) + 16 * f(x - h) - f(x - 2h)) / (12 * h^2)

function gl_integrate(f, a::T, b::T, N::Int = 48; panels::Int = 1) where {T<:AbstractFloat}
    nodes, weights = W.gauss_legendre(T, N)
    total = zero(T)
    h = (b - a) / panels
    for p in 0:panels-1
        lo = a + p * h
        mid = lo + h / 2
        half = h / 2
        total += half * sum(weights[i] * f(mid + half * nodes[i]) for i in eachindex(nodes))
    end
    return total
end

@testset "normalized Bessel functions calJ and Gauss-Legendre quadrature" begin
    setprecision(BigFloat, 256) do
        for T in (Float32, Float64, BigFloat)
            tol = T === Float32 ? 32 * eps(T) : 64 * eps(T)
            for z in T[0, 0.25, 1.5, 2.0, 2.05, 4.5, 11.0, 22.0]
                @test abs(W.calJ(-one(T) / 2, z) - cos(z)) <= tol * (1 + abs(z))
                sinc_val = iszero(z) ? one(T) : sin(z) / z
                @test abs(W.calJ(one(T) / 2, z) - sinc_val) <= tol * (1 + abs(z))
                if !iszero(z)
                    j32 = 3 * (sin(z) - z * cos(z)) / z^3
                    @test abs(W.calJ(T(3) / 2, z) - j32) <= 4 * tol * (1 + abs(z)^2)
                end
                for ν in T[0, 0.5, 1.0, 1.5, 2.25]
                    c0, c1, c2 = W.calJ_triple(ν, z)
                    @test abs(c0 - W.calJ(ν, z)) <= tol
                    @test abs(c1 - W.calJ(ν + 1, z)) <= tol
                    @test abs(c2 - W.calJ(ν + 2, z)) <= tol
                    if ν > 0
                        lhs = W.calJ(ν - 1, z)
                        rhs = c0 - (z * z / (4 * ν * (ν + 1))) * c1
                        @test abs(lhs - rhs) <= 4 * tol * (1 + abs(c0) + abs(z)^2)
                    end
                end
            end
        end
        # Verify Bessel differential equation z u'' + (2ν + 1) u' + z u = 0 to 60 digits.
        h = BigFloat(10)^(-12)
        for ν in (BigFloat(0), BigFloat(1) / 2, BigFloat(3) / 2, BigFloat(23) / 10),
            z in (BigFloat(1) / 2, BigFloat(3), BigFloat(15))
            u = W.calJ(ν, z)
            du = fd1(ξ -> W.calJ(ν, ξ), z, h)
            d2u = fd2(ξ -> W.calJ(ν, ξ), z, h)
            @test abs(z * d2u + (2 * ν + 1) * du + z * u) < BigFloat(10)^(-45)
        end
        # Gauss-Legendre integrates polynomials up to degree 2N - 1 exactly.
        xs, ws = W.gauss_legendre(BigFloat, 20)
        @test abs(sum(ws) - 2) < BigFloat(10)^(-70)
        @test abs(sum(ws .* xs .^ 38) - BigFloat(2) / 39) < BigFloat(10)^(-70)
    end
    @test_throws DomainError W.calJ(-1.0, 1.0)
    @test_throws DomainError W.calJ(0.0, Inf)
    @test_throws DomainError W.calJ_triple(-1.5, 1.0)
end

@testset "all fourteen analytical benchmarks across Float32, Float64 and BigFloat" begin
    @test length(benchmark_names()) == 14
    @test_throws ArgumentError benchmark(:nonexistent)
    @test_throws ArgumentError benchmark(:v_basin_rocking; T = Float16)
    setprecision(BigFloat, 256) do
        for name in benchmark_names()
            b32 = benchmark(name; T = Float32)
            b64 = benchmark(name; T = Float64)
            bbig = benchmark(name; T = BigFloat)
            @test b64 isa AnalyticalBenchmark
            @test eltype(b32) === Float32 && eltype(b64) === Float64 && eltype(bbig) === BigFloat
            @test domain(b64) isa AbstractWaveDomain
            D = WaterWaveBase.horizontal_dimension(b64)
            @test D in (1, 2)
            @test occursin(string(name), string(b64))
            @test occursin(string(name), repr("text/plain", b64))
            q64 = conserved_quantities(b64)
            qbig = conserved_quantities(bbig)
            @test keys(q64) == keys(qbig)
            for k in keys(q64)
                @test abs(q64[k] - Float64(qbig[k])) <= 128 * eps(Float64) * max(1.0, abs(Float64(qbig[k])))
            end
            # Wrong coordinate arity throws ArgumentError.
            if D == 1
                @test_throws ArgumentError bathymetry(b64, 0.0, 0.0)
            else
                @test_throws ArgumentError bathymetry(b64, 0.0)
            end
        end
    end
end

@testset "closed-basin sloshing: rectangular tank and 45-degree V-shaped basin" begin
    setprecision(BigFloat, 256) do
        h = BigFloat(10)^(-12)
        # Rectangular tank (modes 1, 2, 3)
        for mode in (1, 2, 3)
            b = benchmark(:rectangular_sloshing; T = BigFloat, mode)
            p = b.parameters
            x0, z0, t0 = p.L * BigFloat(3) / 10, -p.d * BigFloat(2) / 5, BigFloat(7) / 10
            φ_xx = fd2(x -> evaluate(b, x, z0, t0).φ, x0, h)
            φ_zz = fd2(z -> evaluate(b, x0, z, t0).φ, z0, h)
            @test abs(φ_xx + φ_zz) < BigFloat(10)^(-45)
            # Wall and bed impermeability
            @test abs(evaluate(b, BigFloat(0), z0, t0).u) < BigFloat(10)^(-70)
            @test abs(evaluate(b, p.L, z0, t0).u) < BigFloat(10)^(-70)
            @test abs(evaluate(b, x0, -p.d, t0).w) < BigFloat(10)^(-70)
            # Linearised free-surface conditions
            η_t = fd1(t -> evaluate(b, x0, t).η, t0, h)
            ψ_t = fd1(t -> evaluate(b, x0, t).ψ, t0, h)
            surf = evaluate(b, x0, t0)
            @test abs(η_t - surf.w) < BigFloat(10)^(-45)
            @test abs(ψ_t + p.g * surf.η) < BigFloat(10)^(-45)
            # Exact energy via quadrature at peak potential energy (ωt = π/2)
            t_peak = BigFloat(π) / (2 * p.ω)
            E_quad = gl_integrate(x -> p.g * evaluate(b, x, t_peak).η^2 / 2, BigFloat(0), p.L, 40)
            @test abs(E_quad - conserved_quantities(b).energy) < BigFloat(10)^(-65)
        end
        @test_throws ArgumentError shoreline(benchmark(:rectangular_sloshing), 0.0)
        @test_throws DomainError evaluate(benchmark(:rectangular_sloshing), 0.5, -2.0, 0.0)

        # V-basin antisymmetric rocking mode
        br = benchmark(:v_basin_rocking; T = BigFloat)
        pr = br.parameters
        x0, z0, t0 = BigFloat(3) / 10, -BigFloat(2) / 5, BigFloat(4) / 5
        @test abs(fd2(x -> evaluate(br, x, z0, t0).φ, x0, h) +
                  fd2(z -> evaluate(br, x0, z, t0).φ, z0, h)) < BigFloat(10)^(-45)
        for sgn in (-1, 1)
            xs = sgn * (z0 + pr.d)
            s = evaluate(br, xs, z0, t0)
            # Normal to x = ±(z + d) is (±1, -1)/√2
            @test abs(sgn * s.u - s.w) < BigFloat(10)^(-70)
        end
        @test abs(fd1(t -> evaluate(br, x0, t).η, t0, h) - evaluate(br, x0, t0).w) < BigFloat(10)^(-45)
        @test abs(fd1(t -> evaluate(br, x0, t).ψ, t0, h) + pr.g * evaluate(br, x0, t0).η) < BigFloat(10)^(-45)
        sh = shoreline(br, t0)
        @test abs(sh.z_right - pr.a * sin(pr.ω * t0)) < BigFloat(10)^(-70)
        @test abs(bathymetry(br, BigFloat(1) / 4) - BigFloat(3) / 4) < BigFloat(10)^(-70)
        t_peak = BigFloat(π) / (2 * pr.ω)
        E_quad = gl_integrate(x -> pr.g * evaluate(br, x, t_peak).η^2 / 2, -pr.d, pr.d, 20)
        @test abs(E_quad - conserved_quantities(br).energy) < BigFloat(10)^(-68)

        # V-basin symmetric two-node mode
        bs = benchmark(:v_basin_symmetric; T = BigFloat)
        ps = bs.parameters
        @test abs(tan(ps.s) + tanh(ps.s)) < BigFloat(10)^(-70)
        @test abs(evaluate(bs, ps.node_x, t0).η) < BigFloat(10)^(-70)
        @test abs(fd2(x -> evaluate(bs, x, z0, t0).φ, x0, h) +
                  fd2(z -> evaluate(bs, x0, z, t0).φ, z0, h)) < BigFloat(10)^(-45)
        for sgn in (-1, 1)
            xs = sgn * (z0 + ps.d)
            s = evaluate(bs, xs, z0, t0)
            @test abs(sgn * s.u - s.w) < BigFloat(10)^(-68)
        end
        @test abs(fd1(t -> evaluate(bs, x0, t).η, t0, h) - evaluate(bs, x0, t0).w) < BigFloat(10)^(-45)
        @test abs(fd1(t -> evaluate(bs, x0, t).ψ, t0, h) + ps.g * evaluate(bs, x0, t0).η) < BigFloat(10)^(-45)
        t_peak_s = BigFloat(π) / (2 * ps.ω)
        E_quad_s = gl_integrate(x -> ps.g * evaluate(bs, x, t_peak_s).η^2 / 2, -ps.d, ps.d, 60)
        @test abs(E_quad_s - conserved_quantities(bs).energy) < BigFloat(10)^(-65)
    end
end

@testset "Carrier-Greenspan nonlinear plane-beach, bay and packet run-up" begin
    setprecision(BigFloat, 256) do
        h = BigFloat(10)^(-12)
        for (name, kw) in ((:carrier_greenspan_periodic, (; A = BigFloat(1) / 2, k = BigFloat(1))),
                           (:carrier_greenspan_bay, (; A = BigFloat(1) / 5, k = BigFloat(1), m = BigFloat(3) / 2)),
                           (:carrier_greenspan_bay, (; A = BigFloat(1) / 5, k = BigFloat(1), m = BigFloat(5) / 2)),
                           (:carrier_greenspan_packet, (;)))
            b = benchmark(name; T = BigFloat, kw...)
            m = b.parameters.m
            σ0, λ0 = BigFloat(23) / 10, BigFloat(7) / 10
            # Verify hodograph PDE φ_λλ = φ_σσ + ((2m - 1)/σ) φ_σ
            φ_λλ = fd2(λ -> evaluate(b, σ0, λ; chart = :hodograph).φ, λ0, h)
            φ_σσ = fd2(σ -> evaluate(b, σ, λ0; chart = :hodograph).φ, σ0, h)
            φ_σ = fd1(σ -> evaluate(b, σ, λ0; chart = :hodograph).φ, σ0, h)
            @test abs(φ_λλ - (φ_σσ + (2 * m - 1) / σ0 * φ_σ)) < BigFloat(10)^(-45)

            # Verify hodograph -> physical -> hodograph round-trip and nonlinear SWE PDE
            hod = evaluate(b, σ0, λ0; chart = :hodograph)
            phys = evaluate(b, hod.x, hod.t; chart = :physical)
            @test phys.wet
            @test abs(phys.σ - σ0) < BigFloat(10)^(-65)
            @test abs(phys.λ - λ0) < BigFloat(10)^(-65)
            @test abs(phys.H - hod.H) < BigFloat(10)^(-65)
            @test abs(phys.u - hod.u) < BigFloat(10)^(-65)
            @test abs(phys.η - (phys.H - hod.x)) < BigFloat(10)^(-68)

            # Physical nonlinear shallow-water conservation laws:
            # (H^m)_t + (H^m u)_x = 0 and u_t + u u_x + η_x = 0
            x0, t0 = hod.x, hod.t
            Hm_t = fd1(t -> evaluate(b, x0, t).H^m, t0, h)
            Hmu_x = fd1(x -> (s = evaluate(b, x, t0); s.H^m * s.u), x0, h)
            u_t = fd1(t -> evaluate(b, x0, t).u, t0, h)
            u_x = fd1(x -> evaluate(b, x, t0).u, x0, h)
            η_x = fd1(x -> evaluate(b, x, t0).η, x0, h)
            @test abs(Hm_t + Hmu_x) < BigFloat(10)^(-40)
            @test abs(u_t + phys.u * u_x + η_x) < BigFloat(10)^(-40)

            # Dry point landward of moving shoreline
            sh = shoreline(b, λ0)
            dry = evaluate(b, sh.x_s - BigFloat(1) / 2, sh.t)
            @test !dry.wet && iszero(dry.H) && iszero(dry.u)
        end
    end
    # Caustic guard: onset A k^3 = 1 works in hodograph only; A k^3 > 1 rejected.
    onset = benchmark(:carrier_greenspan_periodic; A = 1.0, k = 1.0)
    @test conserved_quantities(onset).delta_break == 0.0
    @test evaluate(onset, 1.0, 0.5; chart = :hodograph).H ≈ 1 / 16
    @test_throws ArgumentError evaluate(onset, 1.0, 0.5; chart = :physical)
    @test_throws ArgumentError benchmark(:carrier_greenspan_periodic; A = 1.1, k = 1.0)
    @test_throws ArgumentError evaluate(benchmark(:carrier_greenspan_periodic), 1.0, 0.5; chart = :unknown)
end

@testset "Thacker 1D planar canal and 2D axisymmetric parabolic bowl" begin
    setprecision(BigFloat, 256) do
        h = BigFloat(10)^(-12)
        for f_rot in (BigFloat(0), BigFloat(3) / 10)
            b1 = benchmark(:thacker_planar; T = BigFloat, f = f_rot)
            p1 = b1.parameters
            x0, t0 = BigFloat(3) / 2, BigFloat(7) / 10
            s = evaluate(b1, x0, t0)
            @test s.wet && s.H > 0
            H_t = fd1(t -> evaluate(b1, x0, t).H, t0, h)
            Hu_x = fd1(x -> (v = evaluate(b1, x, t0); v.H * v.u), x0, h)
            u_t = fd1(t -> evaluate(b1, x0, t).u, t0, h)
            u_x = fd1(x -> evaluate(b1, x, t0).u, x0, h)
            v_t = fd1(t -> evaluate(b1, x0, t).v, t0, h)
            v_x = fd1(x -> evaluate(b1, x, t0).v, x0, h)
            η_x = fd1(x -> evaluate(b1, x, t0).η, x0, h)
            @test abs(H_t + Hu_x) < BigFloat(10)^(-45)
            @test abs(u_t + s.u * u_x - p1.f * s.v + p1.g * η_x) < BigFloat(10)^(-45)
            @test abs(v_t + s.u * v_x + p1.f * s.u) < BigFloat(10)^(-45)
            sh = shoreline(b1, t0)
            @test !evaluate(b1, sh.x_left - BigFloat(1) / 10, t0).wet
            @test !evaluate(b1, sh.x_right + BigFloat(1) / 10, t0).wet
            vol = gl_integrate(x -> evaluate(b1, x, t0).H, sh.x_left, sh.x_right, 20)
            @test abs(vol - conserved_quantities(b1).volume) < BigFloat(10)^(-68)

            b2 = benchmark(:thacker_bowl; T = BigFloat, f = f_rot)
            p2 = b2.parameters
            y0 = -BigFloat(2) / 3
            s2 = evaluate(b2, x0, y0, t0)
            @test s2.wet && s2.H > 0
            H_t2 = fd1(t -> evaluate(b2, x0, y0, t).H, t0, h)
            Hu_x2 = fd1(x -> (v = evaluate(b2, x, y0, t0); v.H * v.u), x0, h)
            Hv_y2 = fd1(y -> (v = evaluate(b2, x0, y, t0); v.H * v.v), y0, h)
            u_t2 = fd1(t -> evaluate(b2, x0, y0, t).u, t0, h)
            u_x2 = fd1(x -> evaluate(b2, x, y0, t0).u, x0, h)
            u_y2 = fd1(y -> evaluate(b2, x0, y, t0).u, y0, h)
            v_t2 = fd1(t -> evaluate(b2, x0, y0, t).v, t0, h)
            v_x2 = fd1(x -> evaluate(b2, x, y0, t0).v, x0, h)
            v_y2 = fd1(y -> evaluate(b2, x0, y, t0).v, y0, h)
            η_x2 = fd1(x -> evaluate(b2, x, y0, t0).η, x0, h)
            η_y2 = fd1(y -> evaluate(b2, x0, y, t0).η, y0, h)
            @test abs(H_t2 + Hu_x2 + Hv_y2) < BigFloat(10)^(-45)
            @test abs(u_t2 + s2.u * u_x2 + s2.v * u_y2 - p2.f * s2.v + p2.g * η_x2) < BigFloat(10)^(-45)
            @test abs(v_t2 + s2.u * v_x2 + s2.v * v_y2 + p2.f * s2.u + p2.g * η_y2) < BigFloat(10)^(-45)
            R = shoreline(b2, t0).radius
            @test !evaluate(b2, R + BigFloat(1) / 10, BigFloat(0), t0).wet
            # Exact volume ∫_0^R 2π r H(r, t) dr = π L^2 d0 / 2 (correcting Thacker Eq. (47)).
            vol2 = gl_integrate(r -> 2 * BigFloat(π) * r * evaluate(b2, r, BigFloat(0), t0).H, BigFloat(0), R, 20)
            @test abs(vol2 - conserved_quantities(b2).volume) < BigFloat(10)^(-65)
        end
    end
end

@testset "Ritter dry-bed and Stoker wet-bed shallow-water dam-breaks" begin
    setprecision(BigFloat, 256) do
        h = BigFloat(10)^(-12)
        br = benchmark(:ritter_dambreak; T = BigFloat)
        pr = br.parameters
        @test evaluate(br, -BigFloat(1), BigFloat(0)).region === :left
        @test evaluate(br, BigFloat(1), BigFloat(0)).region === :dry
        dam = evaluate(br, BigFloat(0), BigFloat(1))
        @test abs(dam.H - BigFloat(4) / 9 * pr.h_L) < BigFloat(10)^(-70)
        @test abs(dam.u - BigFloat(2) / 3 * pr.c_L) < BigFloat(10)^(-70)
        # Rarefaction PDE check
        x0, t0 = BigFloat(1), BigFloat(2)
        s = evaluate(br, x0, t0)
        @test s.region === :rarefaction
        @test abs(fd1(t -> evaluate(br, x0, t).H, t0, h) +
                  fd1(x -> (v = evaluate(br, x, t0); v.H * v.u), x0, h)) < BigFloat(10)^(-45)
        @test abs(fd1(t -> evaluate(br, x0, t).u, t0, h) + s.u * fd1(x -> evaluate(br, x, t0).u, x0, h) +
                  pr.g * fd1(x -> evaluate(br, x, t0).H, x0, h)) < BigFloat(10)^(-45)
        @test_throws DomainError evaluate(br, BigFloat(0), -BigFloat(1))

        bs = benchmark(:stoker_dambreak; T = BigFloat)
        qs = conserved_quantities(bs)
        ps = bs.parameters
        S, hm, um, hR, g = qs.shock_speed, qs.plateau_depth, qs.plateau_velocity, ps.h_R, ps.g
        # Exact Rankine-Hugoniot mass and momentum jump conditions
        @test abs(S * (hm - hR) - hm * um) < BigFloat(10)^(-68)
        @test abs(S * (hm * um) - (hm * um^2 + g * (hm^2 - hR^2) / 2)) < BigFloat(10)^(-68)
        # Lax entropy condition and Riemann invariant across rarefaction
        @test um + qs.c_plateau > S > qs.c_right
        @test abs(um + 2 * qs.c_plateau - 2 * qs.c_left) < BigFloat(10)^(-68)
        # All four regions at t = 1
        sh = shoreline(bs, BigFloat(1))
        @test evaluate(bs, sh.x_tail - 1, BigFloat(1)).region === :left
        @test evaluate(bs, (sh.x_tail + sh.x_head) / 2, BigFloat(1)).region === :rarefaction
        @test evaluate(bs, (sh.x_head + sh.x_shock) / 2, BigFloat(1)).region === :plateau
        @test evaluate(bs, sh.x_shock + 1, BigFloat(1)).region === :right
        # Dry-bed limit h_R -> 0 converges to Ritter at rate O((h_R / h_L)^(1/6))
        nearly_dry = benchmark(:stoker_dambreak; h_L = 2.0, h_R = 1e-12)
        @test isapprox(conserved_quantities(nearly_dry).shock_speed, 2 * sqrt(9.81 * 2.0); rtol = 5e-3)
    end
    @test_throws ArgumentError benchmark(:stoker_dambreak; h_L = 1.0, h_R = 2.0)
end

@testset "Clamond-Dutykh MSV steep-bed steady flow over a bump" begin
    setprecision(BigFloat, 256) do
        for (branch, u0) in ((:supercritical, BigFloat(2)), (:subcritical, BigFloat(1) / 5))
            b = benchmark(:msv_steady_flow; T = BigFloat, branch, u0)
            q = conserved_quantities(b)
            p = b.parameters
            for x in BigFloat[-4, -1.5, -0.5, 0.0, 0.75, 2.0, 4.0]
                s = evaluate(b, x, BigFloat(0))
                # Exact mass conservation H u = d0 u0
                @test abs(s.H * s.u - q.discharge) < BigFloat(10)^(-70)
                # Exact Bernoulli invariant g η + ½ u² (1 + d_x²) = ½ u0²
                B = p.g * s.η + s.u^2 * (1 + s.d_x^2) / 2
                @test abs(B - q.bernoulli) < BigFloat(10)^(-70)
                # Exact bed impermeability w_bed = -u d_x and depth consistency H = d + η
                @test abs(s.w_bed + s.u * s.d_x) < BigFloat(10)^(-70)
                @test abs(s.H - (s.d + s.η)) < BigFloat(10)^(-70)
                # Far field recovers flat still water η = 0, u = u0
                if abs(x) >= p.b_half
                    @test abs(s.η) < BigFloat(10)^(-70)
                    @test abs(s.u - p.u0) < BigFloat(10)^(-70)
                end
            end
        end
        # Counterexample to the printed Eq. (2.24) of Dutykh2013: as u0 -> 0,
        # water at rest over a bump has η -> 0 (H -> d(x)), NOT H -> d0.
        still = benchmark(:msv_steady_flow; T = BigFloat, branch = :subcritical, u0 = BigFloat(10)^(-10))
        crest = evaluate(still, BigFloat(0), BigFloat(0))
        @test abs(crest.η) < BigFloat(10)^(-18)
        @test abs(crest.H - BigFloat(1) / 2) < BigFloat(10)^(-18)
    end
    @test_throws ArgumentError benchmark(:msv_steady_flow; branch = :transcritical)
    # Transcritical blocking throws DomainError
    @test_throws DomainError benchmark(:msv_steady_flow; u0 = 1.0, a = 0.5)
end

@testset "iSGN(β) solitary wave, BBM solitary wave and 2D oblique linear wave" begin
    setprecision(BigFloat, 256) do
        h = BigFloat(10)^(-12)
        # iSGN(β = 0) reduces identically to the classical Serre solitary wave.
        b0 = benchmark(:isgn_solitary; T = BigFloat, β = BigFloat(0))
        p0 = b0.parameters
        κ_serre = sqrt(3 * p0.a / (p0.d + p0.a)) / p0.d
        for x in BigFloat[-5, -1, 0, 2.5, 7]
            s = evaluate(b0, x, BigFloat(1))
            η_serre = p0.a * sech(κ_serre * (x - p0.c) / 2)^2
            @test abs(s.η - η_serre) < BigFloat(10)^(-70)
        end

        # iSGN(β = 2/15) and β = 1/5 satisfy the exact steady ODE
        # (dH/dx)² = 6 (H - d)² (F d - H) / (d² ((2 + 3β) F d - 3β H³ / d²)).
        for β_val in (BigFloat(2) / 15, BigFloat(1) / 5)
            bi = benchmark(:isgn_solitary; T = BigFloat, β = β_val, a = BigFloat(1) / 4)
            pi = bi.parameters
            F = 1 + pi.a / pi.d
            for x in BigFloat[-4, -1.5, 0.75, 3.0]
                t0 = BigFloat(1) / 2
                s = evaluate(bi, x, t0)
                Hx = fd1(ξ -> evaluate(bi, ξ, t0).H, x, h)
                Ht = fd1(t -> evaluate(bi, x, t).H, t0, h)
                Hux = fd1(ξ -> (v = evaluate(bi, ξ, t0); v.H * v.u), x, h)
                rhs = 6 * (s.H - pi.d)^2 * (F * pi.d - s.H) / (pi.d^2 * ((2 + 3 * β_val) * F * pi.d - 3 * β_val * s.H^3 / pi.d^2))
                @test abs(Hx^2 - rhs) < BigFloat(10)^(-42)
                @test abs(Ht + Hux) < BigFloat(10)^(-45)
            end
        end
        # Ceiling a/d < √(1 + 2/(3β)) - 1 = √6 - 1 ≈ 1.44949 at β = 2/15
        @test_throws ArgumentError benchmark(:isgn_solitary; a = 1.5, β = 2 / 15)

        # Near-limit smooth iSGN solitary wave (a = 7247/5000 = 1.4494 < √6 - 1) matches independent 62-digit value.
        b_near = benchmark(:isgn_solitary; T = BigFloat, a = BigFloat(7247) / 5000)
        s_near = evaluate(b_near, BigFloat(1), BigFloat(0))
        ref_near = parse(BigFloat, "0.52123251564227816828559223830591695208844261081033")
        @test abs(s_near.η - ref_near) < BigFloat(10)^(-49)
        @test evaluate(benchmark(:isgn_solitary; a = 7247 / 5000), 1.0, 0.0).η ≈ Float64(ref_near) rtol = 1e-13

        # Tiny iSGN amplitude retains exact inverse width and profile without F - 1 cancellation.
        for (T_small, a_small) in ((Float32, Float32(2)^(-30)), (Float64, Float64(2)^(-60)))
            b_sm = benchmark(:isgn_solitary; T = T_small, a = a_small, L = 2 / sqrt(a_small))
            @test b_sm.parameters.κ > 0
            @test isapprox(evaluate(b_sm, 1 / sqrt(a_small), zero(T_small)).η / a_small, 0.51091082768569; rtol = 1e-5)
        end

        # Extreme Ritter dam-break depth avoids g * h_L overflow in all floating-point types.
        for T_big in (Float32, Float64, BigFloat)
            b_big = benchmark(:ritter_dambreak; T = T_big, h_L = floatmax(T_big) / 4)
            s_big = evaluate(b_big, zero(T_big), one(T_big))
            @test isfinite(s_big.H)
            @test s_big.H ≈ conserved_quantities(b_big).depth_at_dam rtol = 16 * eps(T_big)
        end

        # Non-finite coordinates, times and physical parameters are rejected before branch selection.
        @test_throws DomainError evaluate(benchmark(:ritter_dambreak), NaN, 1.0)
        @test_throws DomainError evaluate(benchmark(:ritter_dambreak), 0.0, Inf)
        @test_throws DomainError evaluate(benchmark(:stoker_dambreak), NaN, 1.0)
        @test_throws DomainError evaluate(benchmark(:msv_steady_flow), NaN, 0.0)
        @test_throws DomainError evaluate(benchmark(:thacker_bowl), NaN, 0.0, 0.0)
        @test_throws DomainError evaluate(benchmark(:ritter_dambreak; T = Float32), 1e50, 1.0)
        @test_throws ArgumentError benchmark(:ritter_dambreak; h_L = Inf)
        @test_throws ArgumentError benchmark(:isgn_solitary; a = Inf)

        # BBM solitary wave PDE residual and exact conservation integrals
        bb = benchmark(:bbm_solitary; T = BigFloat)
        pb = bb.parameters
        x0, t0 = BigFloat(2), BigFloat(3) / 2
        η = evaluate(bb, x0, t0).η
        η_t = fd1(t -> evaluate(bb, x0, t).η, t0, h)
        η_x = fd1(x -> evaluate(bb, x, t0).η, x0, h)
        η_xxt = fd1(t -> fd2(x -> evaluate(bb, x, t).η, x0, h), t0, h)
        res = η_t + pb.c0 * η_x + (3 * pb.c0 / (2 * pb.d)) * η * η_x - (pb.d^2 / 6) * η_xxt
        @test abs(res) < BigFloat(10)^(-35)
        qb = conserved_quantities(bb)
        vol_b = gl_integrate(x -> evaluate(bb, x, BigFloat(0)).η, -BigFloat(300), BigFloat(300), 40; panels = 60)
        mom_b = pb.ρ * sqrt(pb.g / pb.d) * gl_integrate(x -> begin
            s = sech(pb.κ * x)
            ηv = pb.a * s^2
            ηxv = -2 * pb.a * pb.κ * s^2 * tanh(pb.κ * x)
            ηv^2 + (pb.d^2 / 6) * ηxv^2
        end, -BigFloat(300), BigFloat(300), 40; panels = 60)
        en_b = pb.ρ * pb.g * gl_integrate(x -> begin
            ηv = evaluate(bb, x, BigFloat(0)).η
            ηv^2 + ηv^3 / (2 * pb.d)
        end, -BigFloat(300), BigFloat(300), 40; panels = 60)
        @test abs(vol_b - qb.excess_volume) < BigFloat(10)^(-45) * abs(qb.excess_volume)
        @test abs(mom_b - qb.momentum) < BigFloat(10)^(-42) * abs(qb.momentum)
        @test abs(en_b - qb.energy) < BigFloat(10)^(-42) * abs(qb.energy)

        # 2D oblique linear gravity wave
        b2d = benchmark(:linear_2d; T = BigFloat)
        p2d = b2d.parameters
        x2, y2, z2, t2 = BigFloat(1), BigFloat(2), -BigFloat(1) / 2, BigFloat(3) / 4
        lap = fd2(x -> evaluate(b2d, x, y2, z2, t2).φ, x2, h) +
              fd2(y -> evaluate(b2d, x2, y, z2, t2).φ, y2, h) +
              fd2(z -> evaluate(b2d, x2, y2, z, t2).φ, z2, h)
        @test abs(lap) < BigFloat(10)^(-45)
        @test abs(evaluate(b2d, x2, y2, -p2d.d, t2).w) < BigFloat(10)^(-70)
        surf2 = evaluate(b2d, x2, y2, t2)
        @test abs(fd1(t -> evaluate(b2d, x2, y2, t).η, t2, h) - surf2.w) < BigFloat(10)^(-45)
        @test abs(fd1(t -> evaluate(b2d, x2, y2, t).ψ, t2, h) + p2d.g * surf2.η) < BigFloat(10)^(-45)
    end
end

@testset "zero heap allocations for scalar Float64 evaluations" begin
    function alloc_eval(b, x, t)
        evaluate(b, x, t)
        return @allocated evaluate(b, x, t)
    end
    function alloc_eval(b, x, y, t)
        evaluate(b, x, y, t)
        return @allocated evaluate(b, x, y, t)
    end
    function alloc_calJ(ν, z)
        W.calJ(ν, z)
        return @allocated W.calJ(ν, z)
    end
    function alloc_calJ3(ν, z)
        W.calJ_triple(ν, z)
        return @allocated W.calJ_triple(ν, z)
    end
    @test alloc_calJ(0.5, 4.0) == 0
    @test alloc_calJ3(0.5, 4.0) == 0
    @test alloc_eval(benchmark(:rectangular_sloshing), 1.0, 0.5) == 0
    @test alloc_eval(benchmark(:rectangular_sloshing), 1.0, -0.5, 0.5) == 0
    @test alloc_eval(benchmark(:v_basin_rocking), 0.3, 0.5) == 0
    @test alloc_eval(benchmark(:v_basin_rocking), 0.3, -0.5, 0.5) == 0
    @test alloc_eval(benchmark(:v_basin_symmetric), 0.3, 0.5) == 0
    @test alloc_eval(benchmark(:v_basin_symmetric), 0.3, -0.5, 0.5) == 0
    @test alloc_eval(benchmark(:thacker_planar), 1.0, 0.5) == 0
    @test alloc_eval(benchmark(:thacker_bowl), 1.0, -0.5, 0.5) == 0
    @test alloc_eval(benchmark(:ritter_dambreak), 0.5, 1.0) == 0
    @test alloc_eval(benchmark(:stoker_dambreak), 0.5, 1.0) == 0
    @test alloc_eval(benchmark(:msv_steady_flow), 0.5, 0.0) == 0
    @test alloc_eval(benchmark(:bbm_solitary), 1.0, 0.5) == 0
    @test alloc_eval(benchmark(:linear_2d), 1.0, 2.0, 0.5) == 0
end

end
