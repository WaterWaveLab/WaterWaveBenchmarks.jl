# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# The equations of the waves, for their Fourier coefficients û = fft(u)/n. Each function returns a
# SemilinearProblem that counts the evaluations of its nonlinear part in `count`.

# i ψ_t = ω(k) ψ + λ W(|Wψ|² Wψ), where W multiplies each coefficient by w(k), with the damping rate γ(k):
# the cubic Schrödinger equation and the model of Majda, McLaughlin and Tabak.
function cubic_equation(ω, λ, w, γ, count)
    grid = FineGrid(eltype(w), length(w), 3)
    factor = -im * λ .* w
    action = all(iszero, γ) ? (u -> sum(abs2, u)) : nothing
    return SemilinearProblem(DiagonalLinear(-im .* ω .- γ); energy = action) do rate, u, t
        count[] += 1
        φ = to_grid!(j -> w[j] * u[j], grid)
        φ .= abs2.(φ) .* φ
        from_grid!((j, c) -> rate[j] = factor[j] * c, grid)
    end
end

# Both long-wave equations have a flux proportional to u².
function quadratic_flux(k, linear, factor, count; energy = nothing)
    grid = FineGrid(eltype(k), length(k), 2)
    return SemilinearProblem(DiagonalLinear(linear); energy) do rate, u, t
        count[] += 1
        v = to_grid!(j -> u[j], grid)
        v .= v .* v
        from_grid!((j, c) -> rate[j] = -im * factor * k[j] * c, grid)
    end
end

korteweg_de_vries(k, count) = quadratic_flux(k, im .* k .^ 3, 3, count; energy = u -> sum(abs2, u))
burgers(k, ν, count) = quadratic_flux(k, -ν .* k .^ 2, one(ν)/2, count)

# η_t = k tanh(kd) ψ − γη, ψ_t = −gη − γψ
function linear_water_waves(k, L, d, g, γ, count)
    energy(u) = L * sum(g .* abs2.(u[1]) .+ k .* tanh.(k .* d) .* abs2.(u[2])) / 2
    linear = PairLinear(-γ, k .* tanh.(k .* d), -g, -γ)
    return SemilinearProblem(linear; energy = iszero(γ) ? energy : nothing) do rate, u, t
        count[] += 1
        foreach(field -> fill!(field, 0), rate)
    end
end

# The velocity u of the Serre equations solves H u − (H³ u_x)_x/3 = G. This operator is symmetric and
# positive, so that conjugate gradients converge, quickly once they start from the operator of still water.
struct SerreVelocity{T,G<:FineGrid}
    k::Vector{T}
    still::Vector{T}                       # 1/(d + d³k²/3)
    depth::Vector{T}                       # H on the fine grid
    grids::Tuple{G,G}
    vectors::NTuple{4,Vector{Complex{T}}}
end

function SerreVelocity(k::Vector{T}, d) where {T}
    n = length(k)
    grids = (FineGrid(T, n, 5), FineGrid(T, n, 5))
    return SerreVelocity(k, @.(1 / (d + d^3 * k^2 / 3)), zeros(T, length(grids[1].values)), grids,
                         ntuple(_ -> zeros(Complex{T}, n), 4))
end

function serre_operator!(result, s::SerreVelocity, u)
    k, H = s.k, s.depth
    v = to_grid!(j -> u[j], s.grids[1])
    v .= H .* v
    v_x = to_grid!(j -> im * k[j] * u[j], s.grids[2])
    v_x .= H .^ 3 .* v_x
    from_grid!((j, c) -> result[j] = c, s.grids[1])
    from_grid!((j, c) -> result[j] -= im * k[j] * c / 3, s.grids[2])
end

function (s::SerreVelocity{T})(G) where {T}
    u, residual, direction, image = s.vectors
    M = Diagonal(s.still)
    u .= 0
    residual .= G
    mul!(direction, M, residual)
    ρ = ρ₀ = real(dot(residual, direction))
    for _ in 1:2length(u)
        ρ <= eps(T)^2 * ρ₀ && return u
        serre_operator!(image, s, direction)
        α = ρ / real(dot(direction, image))
        u .+= α .* direction
        residual .-= α .* image
        previous, ρ = ρ, real(dot(residual, M, residual))
        direction .= s.still .* residual .+ (ρ / previous) .* direction
    end
    error("the velocity of the Serre equations was not found; the depth or the velocity is too rough for this grid")
end

# H_t + (H u)_x = 0 and G_t + (u G + g H²/2 − 2 H³ u_x²/3)_x = 0 with G = H u − (H³ u_x)_x/3 and H = d + η.
# The linear part is that of long waves on still water, η_t = −i k d u and G_t = −i k g d η with u = G/(d + d³k²/3).
function serre_equations(k, d, g, count)
    velocity = SerreVelocity(k, d)
    H, (first_grid, second_grid) = velocity.depth, velocity.grids
    third_grid = FineGrid(eltype(k), length(k), 5)
    b, c = @.(-im * k * d * velocity.still), @.(-im * k * g * d)
    function set_depth!(η)
        H .= d .+ real.(to_grid!(j -> η[j], first_grid))
        minimum(H) > 0 || error("the depth of the water became negative; take shorter steps")
    end
    mean_energy((η, G)) = (set_depth!(η); (real(dot(velocity(G), G)) + g * sum(abs2, η)) / 2)
    problem = SemilinearProblem(PairLinear(0, b, c, 0)) do (η_t, G_t), (η, G), t
        count[] += 1
        set_depth!(η)
        û = velocity(G)
        u = to_grid!(j -> û[j], first_grid)
        u_x = to_grid!(j -> im * k[j] * û[j], second_grid)
        flux = to_grid!(j -> G[j], third_grid)
        flux .= u .* flux .+ g .* H .^ 2 ./ 2 .- 2 .* H .^ 3 .* u_x .^ 2 ./ 3
        u .*= H
        from_grid!((j, f) -> η_t[j] = -im * k[j] * f - b[j] * G[j], first_grid)
        from_grid!((j, f) -> G_t[j] = -im * k[j] * f - c[j] * η[j], third_grid)
    end
    return problem, mean_energy
end
