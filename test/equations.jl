# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# The equations on the grid: free of aliasing, consistent with the exact solutions, conservative.

module EquationTests

using Test, GenericFFT, JLArrays, LinearAlgebra, WaterWaveBenchmarks, WaveTimeSteppers

const EXACT = filter(name -> wave(name).profile !== nothing, wave_names())
const DEVELOPED = (:focusing_sea, :defocusing_sea)
fields(u) = components(u)

@testset "a choice of grid for every wave" for name in wave_names()
    n = name in DEVELOPED ? 511 : 33
    w = wave(name, n; T = Float32)
    @test length(w.x) == n && eltype(w.x) == Float32
    @test w.initial == wave(name; n, T = Float32).initial
end

@testset "measurements of fields stored on a device" begin
    JLArrays.allowscalar(false)
    for T in (Float32, Float64), name in (:soliton, :cnoidal, :linear)
        w = wave(name; T)
        u = w.initial isa Tuple ? map(JLArray, w.initial) : JLArray(w.initial)
        @test on_grid(w, u) == on_grid(w, w.initial)
        @test conserved_quantities(w, u) == conserved_quantities(w, w.initial)
    end
end

# The linear part of the equation.
linear_rate(L::DiagonalLinear, (u,)) = (only(L.rates) .* u,)
linear_rate(L::PairLinear, (x, y)) = (L.a .* x .+ L.b .* y, L.c .* x .+ L.d .* y)

function rate_of_change(w, u, t = 0)
    rate = deepcopy(u)
    w.problem.nonlinear!(rate, u, t)
    return fields(rate) .+ linear_rate(w.problem.linear, fields(u))
end

@testset "the products of waves are those of the sums over their wavenumbers, $T" for T in (Float32, Float64, BigFloat)
    n, K = 9, 4
    u = Complex{T}[complex(T(j - 5) / 7, T(j % 3) / 4) for j in 1:n]    # as large at the last wavenumbers as at the first
    entry(k) = mod(k, n) + 1
    schroedinger, mmt, kdv = wave(:breather; T, n), wave(:plane_wave; T, n), wave(:cnoidal; T, n)
    weight(k) = k == 0 ? zero(T) : abs(mmt.k[entry(k)])^(-T(1) / 4)
    cubic(w, k) = sum(w(k) * w(p) * w(q) * w(r) * u[entry(p)] * u[entry(q)] * conj(u[entry(r)])
                      for p in -K:K, q in -K:K, r in -K:K if p + q - r == k)
    square(k) = sum(u[entry(p)] * u[entry(k - p)] for p in -K:K if abs(k - p) <= K)
    bore, film = wave(:viscous_bore; T, n), wave(:falling_film; T, n)
    sums = (Complex{T}[im * cubic(k -> one(T), k) for k in [0:K; -K:-1]],
            Complex{T}[-im * cubic(weight, k) for k in [0:K; -K:-1]],
            Complex{T}[-3im * kdv.k[entry(k)] * square(k) for k in [0:K; -K:-1]],
            Complex{T}[-im * k * square(k) / 2 for k in [0:K; -K:-1]])
    for (w, exact) in zip((schroedinger, mmt, kdv, bore, film), (sums..., sums[4] ./ 16))
        rate = similar(u)
        w.problem.nonlinear!(rate, u, 0)
        @test norm(rate - exact) <= 50eps(T) * norm(exact)
    end
end

@testset "the equation of :$name moves its exact solution" for name in EXACT
    w, h = wave(name), 1e-3
    at(j) = fields(exact_solution(w, 1 + j * h))
    exact = (at(-2) .- 8 .* at(-1) .+ 8 .* at(1) .- at(2)) ./ 12h
    computed = rate_of_change(w, exact_solution(w, 1))
    @test all(norm.(computed .- exact) .<= 1e-8 .* (norm.(exact) .+ norm.(at(0))))
end

@testset "Total and excess volume on a period of :$name" for name in (:linear, :serre_solitary, :serre_cnoidal)
    w = wave(name)
    u = deepcopy(w.initial)
    # Choose a nonzero mean depression so that neither volume equals the mean.
    u[1][1] = -1/8
    L = 2π / w.k[2]
    q = conserved_quantities(w, u)
    @test q.excess_volume ≈ -L / 8
    @test q.volume ≈ L * (w.parameters.d - 1/8)
end

@testset "energy over a period and its mean, $T" for T in (Float32, Float64, BigFloat)
    w = wave(:linear; T)
    q = conserved_quantities(w, w.initial)
    (; g, a) = w.parameters
    @test q.mean_energy ≈ g * a^2 / 2
    @test q.energy ≈ T(π) * g * a^2
    @test q.energy == w.problem.energy(w.initial)
    @test all(x -> x isa T, values(q))
end

@testset "the reference of :$name" for name in wave_names()
    w = wave(name)
    r = reference(w)
    @test r.difference < 1e-9
    r.distance_to_exact === nothing || @test r.distance_to_exact < 1e-11
    before, after = conserved_quantities(w, w.initial), conserved_quantities(w, r.state)
    @test keys(before) == keys(after)
    @test all(abs.(values(before) .- values(after)) .< 1e-12)
    @test isempty(before) == (name === :damped_turbulence || name in DEVELOPED)
end

@testset "long waves feed damped modes on the falling film" begin
    w = wave(:falling_film)
    @test w.duration == 30 && length(w.x) == 193 && w.parameters.L == 32π
    @test w.k == [0:96; -96:-1] ./ 16
    @test on_grid(w,w.initial) ≈ @. cos(w.x/16) * (1 + sin(w.x/16))
    @test only(w.problem.linear.rates) == w.k .^ 2 .- w.k .^ 4
    @test only(rate_of_change(w,w.initial))[1] == 0
    @test_throws ArgumentError exact_solution(w,30)
    r = reference(w)
    @test isnothing(r.distance_to_exact) && r.difference < 1e-11
    # Halving h from 0.003 checks the bias shared by two fourth-order rules.
    fine = deepcopy(w.initial)
    evolve!(fine, w.problem, w.duration; method = Krogstad4(), step = w.duration/20000)
    @test relative_error(fine,r.state) < 1e-11
end

@testset "resolution, dissipation and stiffness of the viscous bore" begin
    w = wave(:viscous_bore)
    (; A, ν) = w.parameters
    q = A / (1 + sqrt(1 - A^2))
    @test q^(length(w.x) ÷ 2) < eps()
    # Differentiating the Fourier series of log φ gives sine coefficients
    # −4ν(−q)^j. The first grid point supplies the phase of the transform.
    spectrum = [2im * ν * sign(k) * (-q)^abs(Int(k)) * cis(k * w.x[1]) for k in w.k]
    @test relative_error(w.initial, spectrum) < 100eps()
    u = deepcopy(w.initial)
    rate = only(rate_of_change(w, u))
    @test real(dot(u,rate)) ≈ -ν * sum(abs2, w.k .* u) rtol = 1e-12
    run = evolve!(u, w.problem, w.duration; method = LawsonDP54(), rtol = 1e-6)
    @test run.largest * maximum(abs, only(w.problem.linear.rates)) > 100
    @test relative_error(u, exact_solution(w, w.duration)) < 1e-6
end

@testset "a resolved front in a uniform current on $n points" for n in (577, 1153)
    w = wave(:carried_bore; n)
    still = wave(:viscous_bore; n)
    (; A, ν, U) = w.parameters
    @test U == 1 && w.duration == 5 && length(w.x) == n
    @test only(w.problem.linear.rates) == -ν .* w.k .^ 2
    for t in (0.0, 0.75, 5.0)
        b = A * exp(-ν*t)
        q = b / (1 + sqrt(1-b^2))
        @test q^(n÷2) < 2e-18
        # Translation adds a phase to each mode. Only the mean gains U.
        spectrum = [k == 0 ? U : 2im*ν*sign(k)*(-q)^abs(Int(k))*cis(k*(w.x[1]-U*t)) for k in w.k]
        u = exact_solution(w,t)
        @test relative_error(u, spectrum) < 100eps()
        @test w.profile(0.2,t) ≈ U + still.profile(0.2-U*t,t)
        @test relative_error(only(rate_of_change(w,u)),
            only(rate_of_change(still,exact_solution(still,t))) .* cis.(-U*t .* w.k) .- im*U .* w.k .* u) < 1e-10
    end
end

@testset "five conjugate pairs disturb the travelling train" begin
    @test length(wave(:disturbed_train).x) == 65
    @test_throws ArgumentError wave(:disturbed_train, 9)
    original = wave(:cnoidal).initial
    a = abs(original[2]) / 10
    for j in 1:5
        δ = (a / 2^(j-1)) * cis(Float64(j^2))
        original[j+1] += δ
        original[66-j] += conj(δ)
    end
    base = wave(:disturbed_train)
    @test reinterpret(UInt64, base.initial) == reinterpret(UInt64, original)
    for n in (11, 65, 129, 257)
        w = wave(:disturbed_train, n)
        u = wave(:cnoidal, n).initial
        @test isnothing(w.profile) && w.duration == 5
        δ = w.initial - u
        @test iszero(δ[1]) && all(iszero, δ[7:n-5])
        x = first(base.x) - first(w.x)
        @test δ[2:6] .* cis.(w.k[2:6] .* x) ≈ [a * 2.0^(1-j) * cis(j^2) for j in 1:5]
        @test δ[end:-1:end-4] ≈ conj.(δ[2:6])
    end
end

@testset "dispersion balances nonlinear transport in a stationary train" begin
    w = wave(:steady_train)
    moving = wave(:cnoidal)
    @test iszero(w.parameters.c) && w.initial == exact_solution(w,w.duration)
    @test on_grid(w,w.initial) ≈ on_grid(moving,moving.initial) .- 1/6
    dispersion = im .* w.k.^3 .* w.initial
    @test norm(dispersion) > 1
    # Three derivatives amplify the uncertainty in the sampled coefficients.
    @test norm(only(rate_of_change(w,w.initial))) < eps()*maximum(abs,w.k)^3
end

@testset "Serre energy from physical fields and Fourier coefficients" begin
    w = wave(:serre_cnoidal)
    p, H = w.parameters, w.parameters.d .+ on_grid(w, w.initial)[1]
    u = p.c .* (1 .- p.d ./ H)
    u_x = real.(GenericFFT.ifft(im .* w.k .* GenericFFT.fft(u)))
    q = conserved_quantities(w, w.initial)
    @test q.energy ≈ (2π / w.k[2]) * q.mean_energy
    @test q.mean_energy ≈ sum(@. H * u^2 + H^3 * u_x^2 / 3 + p.g * (H - p.d)^2) / 2length(u) rtol = 1e-12
end

@testset "the damped sea loses its waves, each at its own rate" begin
    w = wave(:damped_turbulence)
    γ = -real.(only(w.problem.linear.rates))
    @test γ[1] == 0 && all(>(0), γ[2:end])
    # d/dt Σ|ψ̂|² = −2 Σ γ|ψ̂|², since the nonlinear part keeps the sum
    u = w.initial
    @test 2real(dot(u, only(rate_of_change(w, u)))) ≈ -2sum(γ .* abs2.(u)) rtol = 1e-12
end

@testset "a developed sea on its own grid" for name in DEVELOPED
    w = wave(name)
    @test w.duration == 2 && w.parameters.envelope && w.parameters.damped
    @test isnothing(w.profile) && isnothing(w.problem.energy)
    @test_throws ArgumentError wave(name, 255)
    @test_throws ArgumentError wave(name, 1023)
    @test_throws ArgumentError wave(name; largest = 9)
    @test wave(name; T = BigFloat).initial == w.initial
    u = copy(w.initial)
    v = similar(u)
    w.problem.nonlinear!(v, u, 0)
    @test iszero(u[1]) && iszero(v[1])
    # The signed quartic energy equals −Im⟨u,N(u)⟩/2. At the precision
    # of Fig. 17 and p. 601, the initial ratios match the reported means.
    ratio = -imag(dot(u,v)) / (2sum(sqrt.(abs.(w.k)) .* abs2.(u)))
    @test round(ratio; digits = 1) == (name == :focusing_sea ? -0.2 : 0.4)

    # Integrate the action budget independently by Simpson's rule.
    ν = name == :focusing_sea ? 2.1e-47 : 5.39e-48
    growth(k) = (6 <= k <= 9 ? 0.2 : 0.0) - 196.61/k^8 - ν*(1024k/255)^16
    rates = [iszero(k) ? 0.0 : growth(abs(k)) for k in w.k]
    @test only(w.problem.linear.rates) ≈ rates .- im .* sqrt.(abs.(w.k))
    h = 2.0^-15
    input(a) = 2sum(rates .* abs2.(a))
    flux = Float64[]
    evolve!(u, w.problem, 32h; step = h, method = LawsonRK4(), observe = (a,t) -> push!(flux, input(a)))
    integral = h/3 * (first(flux) + 4sum(flux[2:2:32]) + 2sum(flux[3:2:31]) + last(flux))
    @test iszero(u[1])
    @test sum(abs2,u) - sum(abs2,w.initial) ≈ integral atol = 128eps()
end

@testset "fixed modes, drag and momentum" begin
    coarse = wave(:damped_turbulence; n = 15)
    fine = wave(:damped_turbulence; n = 31, largest = 4)
    for j in -7:7
        i, l = mod(j,15)+1, mod(j,31)+1
        @test coarse.initial[i] == fine.initial[l]
        γ = j == 0 ? 0.0 : 1/(20abs(j)) + (j/4)^8
        @test -real(only(fine.problem.linear.rates)[l]) ≈ γ
        @test -real(only(coarse.problem.linear.rates)[i]) ≈ γ
    end
    @test on_grid(coarse,coarse.initial)[1] ≈ on_grid(fine,fine.initial)[1]
    @test count(!iszero, fine.initial) == 6
    @test_throws ArgumentError wave(:turbulence; n = 5)
    @test_throws ArgumentError wave(:turbulence; n = 7, largest = 5)
    w = wave(:plane_wave)
    @test conserved_quantities(w,w.initial).momentum ≈ 2*(3/4)^2
end

@testset "the collision is centred at the stated meeting time" begin
    w = wave(:overtaking)
    for x in (-4.,-1.,0.,1.,4.)
        @test w.profile(x,w.parameters.meeting) ≈ 1.5sech(x/2)^2
    end
    for t in (-3.,7.)
        @test max(w.profile(-40.,t),w.profile(40.,t)) < 1e-14
    end
    @test_throws DomainError exact_solution(w,-3.01)
end

@testset "the five factors of the Serre flux, without intermediate truncation" begin
    # Manufacture G from a prescribed velocity by full convolution in signed mode order.
    function product(a,b)
        c = zeros(ComplexF64,length(a)+length(b)-1)
        for i in eachindex(a), j in eachindex(b)
            c[i+j-1] += a[i]*b[j]
        end
        c
    end
    K = 4
    modes = -K:K
    w = wave(:serre_cnoidal; n = 2K+1)
    order = mod.(modes,2K+1) .+ 1
    cut(a) = a[(length(a)÷2+1) .+ modes]
    D = im .* w.k[order]
    η = cis.(modes) ./ 50
    u = cis.(3 .* modes) ./ 10
    H = copy(η)
    H[K+1] += 1
    H² = product(H,H)
    H³ = product(H²,H)
    Hu = cut(product(H,u))
    G = Hu - D .* cut(product(H³,D .* u))/3
    flux = cut(product(u,G)) + cut(H²)/2 - 2cut(product(H³,product(D .* u,D .* u)))/3
    a,b = rate_of_change(w, (η[invperm(order)], G[invperm(order)]))
    # The dense sums and iterative inverse accumulate several dozen roundoff errors.
    @test a[order] ≈ -D .* Hu rtol = 100eps()
    @test b[order] ≈ -D .* flux rtol = 100eps()
end

@testset "the same waves in every number type" begin
    for name in wave_names(), T in (Float32, BigFloat)
        w, v = wave(name), wave(name; T)
        @test real(eltype(fields(v.initial)[1])) === T
        # The less precise of the two types rounds each coefficient, and the equation multiplies this by its fastest rate.
        rounding = 20 * max(eps(T), eps(Float64)) * maximum(norm, fields(w.initial))
        fastest = 1 + maximum(maximum(abs, field) for field in linear_rate(w.problem.linear, map(u -> one.(u), fields(w.initial))))
        @test all(norm.(fields(w.initial) .- fields(v.initial)) .<= rounding)
        @test all(norm.(rate_of_change(w, w.initial) .- rate_of_change(v, v.initial)) .<= rounding * fastest)
    end
end

@testset "an evaluation needs no new memory" begin
    allocated(w, rate) = (w.problem.nonlinear!(rate, w.initial, 0.0); @allocated w.problem.nonlinear!(rate, w.initial, 0.0))
    for name in wave_names()
        w = wave(name)
        @test allocated(w, deepcopy(w.initial)) == 0
        @test w.evaluations[] == 2
    end
end

@testset "requests that cannot be met" begin
    @test_throws "the names are :linear" wave(:tsunami)
    @test_throws "odd number" wave(:soliton; n = 512)
    @test_throws "odd number" wave(:soliton; n = 3)
    @test_throws "at least single precision" wave(:soliton; T = Float16)
    @test_throws "use reference(w)" exact_solution(wave(:turbulence), 1)
    @test_throws DomainError exact_solution(wave(:overtaking), 8)
    w = wave(:serre_solitary)
    shallow = (copy(w.initial[1]), copy(w.initial[2]))
    shallow[1][1] = -1.5
    @test_throws "shorter steps" w.problem.nonlinear!(deepcopy(shallow), shallow, 0)
    @test_throws "depth of the water" conserved_quantities(w, shallow)
end

end
