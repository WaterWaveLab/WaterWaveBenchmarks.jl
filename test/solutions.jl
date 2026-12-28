# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Each exact solution satisfies its equation, written here in its physical form and not as in the library.
# The derivatives come from differences on 25 points, in numbers of 77 digits.

module SolutionTests

using Test, GenericFFT, WaterWaveBenchmarks

# The weights of the points −12, …, 12 for the derivatives of orders 1, 2 and 3 at zero, by exact arithmetic:
# the Taylor coefficients of the polynomials that are 1 at one point and 0 at the others.
function difference_weights()
    points = -12:12
    return map(points) do i
        c = Rational{BigInt}[1, 0, 0, 0]
        for j in points
            j == i || (c = ([0; c[1:3]] .- j .* c) ./ (i - j))
        end
        [1, 2, 6] .* c[2:4]
    end
end
const WEIGHTS = difference_weights()
const STEP = big"0.002"

derivative(f, order, h = STEP) = sum(WEIGHTS[j+13][order] * f(j * h) for j in -12:12) / h^order

# How far the wave is from solving its equation at one place and one time.
function residual(w, x, t, h = STEP)
    p = w.parameters
    ∂t(i = 1) = derivative(s -> w.profile(x, t + s)[i], 1, h)
    ∂x(order) = derivative(s -> w.profile(x + s, t)[1], order, h)
    u = w.profile(x, t)
    if w.equation == WaterWaveBenchmarks.LINEAR
        return max(abs(∂t(1) - p.k * tanh(p.k * p.d) * u[2]), abs(∂t(2) + p.g * u[1]))
    elseif w.equation == WaterWaveBenchmarks.SCHROEDINGER
        return abs(im * ∂t() + ∂x(2) / 2 + abs2(u) * u)
    elseif w.equation == WaterWaveBenchmarks.MMT                          # |∂ₓ| multiplies this wave by k
        return abs(im * ∂t() - sqrt(p.k) * u - p.k^(-big"0.25") * abs2(p.k^(-big"0.25") * u) * p.k^(-big"0.25") * u)
    elseif w.equation == WaterWaveBenchmarks.BURGERS
        return abs(∂t() + u * ∂x(1) - p.ν * ∂x(2))
    elseif w.equation == WaterWaveBenchmarks.KDV
        return abs(∂t() + 6u * ∂x(1) + ∂x(3))
    end
    w.equation == WaterWaveBenchmarks.SERRE || error("add a residual for $(w.equation)")
    # The Serre equations for the velocity: u_t + u u_x + g H_x = [H³ (u_xt + u u_xx − u_x²)]_x / (3H). The wave
    # travels, so that the derivative in time is −c times that in space.
    depth(x) = p.d + w.profile(x, t)[1]
    velocity(x) = p.c * (1 - p.d / depth(x))
    at(f, order) = derivative(s -> f(x + s), order)
    H, H_x = depth(x), at(depth, 1)
    v, v_x, v_xx, v_xxx = velocity(x), at(velocity, 1), at(velocity, 2), at(velocity, 3)
    acceleration = (v - p.c) * v_xx - v_x^2
    pressure = H * H_x * acceleration + H^2 * ((v - p.c) * v_xxx + v_xx * v_x - 2v_x * v_xx) / 3
    G = H * v - (3H^2 * H_x * v_x + H^3 * v_xx) / 3
    moved = w.profile(x + p.c / 3, t + big(1) / 3) .- u
    return maximum(abs, ((v - p.c) * v_x + p.g * H_x - pressure, u[2] - G, moved...))
end

@testset "the exact solution of :$name solves its equation" for name in wave_names()
    isnothing(wave(name).profile) && continue
    w = wave(name; T = BigFloat, n = 9)
    for x in big.((-1.3, 0.0, 0.7, 2.1)), t in big.((0.0, 0.3, 0.8, 2.0))
        @test residual(w, x, t) < 1e-28
    end
end

@testset "the steep sides of the front in :$name" for name in (:viscous_bore, :carried_bore)
    w = wave(name; T = BigFloat, n = 9)
    # Near π the time scale (1 − A)/ν and the spatial scale √(1 − A)
    # are short. Resolve both with the same stencil on a smaller interval.
    for x in (big(π) - big"0.05", big(π) + big"0.1")
        @test residual(w, x, big"0.0", big"0.0001") < 1e-28
    end
end

@testset "the exact solution of :$name is periodic" for name in wave_names()
    w = wave(name)
    isnothing(w.profile) && continue
    get(w.parameters, :periodic, true) || continue
    L = length(w.x) * (w.x[2] - w.x[1])
    for t in (0.0, 1.0, 100.0)
        @test all(isapprox.(w.profile(0.3, t), w.profile(0.3 + L, t); atol = 1e-12))
    end
end

end
