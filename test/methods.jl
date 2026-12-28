# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
module MethodTests
using Test, LinearAlgebra, WaterWaveBenchmarks
const W = WaterWaveBenchmarks

@testset "placement and return of every signed mode" for p in (2,3,5)
    n = 65
    g = W.FineGrid(Float64,n,p)
    m = length(g.values)
    @test m ÷ 2 <= (p+1)*32 < m
    @test W.place.(Ref(g),1:n) == mod.([0:32; -32:-1],m) .+ 1
    v = W.to_grid!(j -> j == 33 ? 1 : 0, g)
    v .= v.^p
    u = zeros(ComplexF64,n)
    W.from_grid!((j,c) -> u[j] = c,g)
    @test norm(u) <= 32eps() # no retained harmonic of the power
end

@testset "period and profile with independent values at the quarter points" begin
    setprecision(256) do
        # Expand the defining integral. The ratio of successive terms is below one half.
        term = s = BigFloat(1)
        for j in 1:270
            term *= (BigFloat(2j-1)/(2j))^2/2
            s += term
        end
        for (T,N) in ((Float32,7),(Float64,14),(BigFloat,60))
            K = W.quarter_period(T)
            @test abs(K-BigFloat(π)*s/2) <= 16eps(T)
            q = exp(-BigFloat(π))
            @test (N+1)^2*q^(N+1) < eps(T)/100 < N^2*q^N
            # Reflection about the half period and the differential equation give these values.
            y = sqrt(T(2))-1
            for (x,f,v) in ((zero(T),1,0),(K/2,y,-2y),(K,0,0),(2K,1,0))
                a,b,c = W.cn²(x,K)
                @test max(abs(a-f),abs(b-v),abs(c-(1-3f^2))) <= 64eps(T)
            end
            defect = maximum(0:64) do j
                a,b,_ = W.cn²(2K*j/65,K)
                abs(b^2-2a*(1-a^2))
            end
            @test defect <= 64eps(T)
        end
    end
end

@testset "finite single precision tails and collision weights" begin
    for name in (:bound_state,:overtaking)
        w, v = wave(name; T=Float32), wave(name)
        @test all(isfinite,w.initial)
        @test relative_error(ComplexF64.(w.initial), v.initial) < 16eps(Float32)
        for x in (first(w.x),0f0,last(w.x)), t in (0f0,w.duration)
            a = w.profile(x,t)
            @test a ≈ v.profile(Float64(x),Float64(t)) rtol=128eps(Float32)
        end
    end
    # The fourth exponential dominates and the sum of scaled terms is less than one.
    l,r = 80+log(3),40+log(3)
    @test 1/9 <= exp(-l-r)+exp(-l)+exp(-r)+1/9 < 1
    w = wave(:viscous_bore)
    t = log(w.parameters.A)/w.parameters.ν
    @test_throws DomainError exact_solution(w,t-1e-6)
    @test all(isfinite,exact_solution(w,t+1e-6))
end

@testset "the depth bounds cover the preconditioned spectrum" begin
    w = wave(:serre_cnoidal,17)
    η,G = w.initial
    d = w.parameters.d
    op = W.SerreVelocity(w.k,d)
    op.depth .= d .+ real.(W.to_grid!(j -> η[j],op.grids[1]))
    l,r = extrema(op.depth) ./ d
    D = Diagonal(sqrt.(op.still))
    A = zeros(ComplexF64,length(G),length(G))
    for j in eachindex(G)
        e = zero(G)
        e[j] = 1
        W.serre_operator!(view(A,:,j),op,e)
    end
    @test A ≈ A'
    a,b = extrema(eigvals(Hermitian(D*A*D)))
    @test min(l,l^3) <= a <= b <= max(r,r^3)
    @test norm(A*op(G)-G) <= 64eps()*norm(G)
    @test iszero(op(zero(G)))
    op.depth .= d
    @test op(G) ≈ op.still .* G
end
end
