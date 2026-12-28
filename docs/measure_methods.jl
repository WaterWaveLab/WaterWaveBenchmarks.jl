# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using LinearAlgebra: norm, dot, Diagonal
const W = WaterWaveBenchmarks

function padding(name, factors)
    n = length(wave(name).x)
    grid = W.FineGrid(Float64, n, factors)
    return (; name, n, cutoff=n÷2, factors, points=length(grid.values))
end

function elliptic(T)
    a, b = one(T), sqrt(T(1)/2)
    steps = 0
    while a-b > 2eps(T)
        a, b = (a+b)/2, sqrt(a*b)
        steps += 1
    end
    K = W.quarter_period(T)
    @assert K == T(π)/(a+b)
    q = exp(-T(π))
    power, j = q, 1
    while j^2 * power > eps(T)/100
        power *= q
        j += 1
    end
    defect = maximum(0:64) do l
        y, v, _ = W.cn²(2K*l/65, K)
        abs(v^2 - 2y*(1-y^2))
    end
    return (; bits=precision(T), steps, terms=j-1, K, defect)
end

# Count updates with the same operator, then check the returned solution independently of the recurrence.
function velocity(name, n)
    w = wave(name, n)
    η, G = w.initial
    d = w.parameters.d
    op = W.SerreVelocity(w.k, d)
    op.depth .= d .+ real.(W.to_grid!(j -> η[j], first(op.grids)))
    low, high = extrema(op.depth) ./ d
    bound = max(high, high^3) / min(low, low^3)
    M = Diagonal(op.still)
    u, r = zero(G), copy(G)
    p, v = M*r, similar(G)
    ρ = real(dot(r,p))
    stop = eps()^2 * ρ
    for updates in 0:2n-1
        if ρ <= stop
            actual = op(G)
            @assert actual == u
            W.serre_operator!(v, op, actual)
            return (; name, n, low, high, bound, updates, residual=norm(v-G)/norm(G))
        end
        W.serre_operator!(v, op, p)
        α = ρ / real(dot(p,v))
        u .+= α .* p
        r .-= α .* v
        old, ρ = ρ, real(dot(r,M,r))
        p .= op.still .* r .+ (ρ / old) .* p
    end
    error("Check the depth and the convergence of the velocity on $name.")
end

function direct(name, x)
    name == :bound_state && return 4f0 * cis(0f0) * (cosh(3x) + 3cis(0f0)*cosh(x)) /
        (cosh(4x) + 4cosh(2x) + 3)
    l, r = 2(x+8) + log(3f0), x+2 + log(3f0)
    return 1 + exp(l) + exp(r) + exp(l+r)/9
end

function scaling(name)
    a, b = wave(name; T=Float32), wave(name)
    bad = count(x -> !isfinite(direct(name,x)), a.x)
    @assert all(isfinite, a.initial)
    return (; name, points=length(a.x), bad, difference=relative_error(ComplexF64.(a.initial), b.initial))
end

save("padding", [padding(name,p) for (name,p) in
    ((:cnoidal,2), (:viscous_bore,2), (:falling_film,2), (:soliton,3),
     (:turbulence,3), (:serre_cnoidal,5), (:serre_solitary,5))])
setprecision(256) do
    save("elliptic", [elliptic(T) for T in (Float32,Float64,BigFloat)])
end
save("velocity", [velocity(name,n) for (name, grids) in
    ((:serre_solitary,(341,683)), (:serre_cnoidal,(65,129))) for n in grids])
save("scaling", scaling.([:bound_state, :overtaking]))

function ends(name)
    w = wave(name)
    half = π/w.k[2]
    field(x) = first(w.profile(x,0.0))
    peak = maximum(abs ∘ field, w.x)
    return (; name, half, ratio=max(abs(field(-half)),abs(field(half)))/peak)
end
save("ends", ends.([:soliton, :bound_state, :overtaking, :serre_solitary]))
