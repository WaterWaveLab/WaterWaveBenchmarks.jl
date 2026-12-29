# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Solver-agnostic exact analytical water-wave benchmarks spanning closed basins,
# nonlinear sloping-beach run-up, moving-shoreline parabolic bowls, shallow-water
# dam-breaks, steep-bed steady flows, improved Serre-Green-Naghdi solitary waves,
# BBM solitary waves and two-dimensional oblique gravity waves.

"""
    AnalyticalBenchmark

A solver-agnostic analytical water-wave benchmark in arbitrary floating-point
precision, returned by [`benchmark`](@ref). Unlike [`BenchmarkWave`](@ref),
which prescribes periodic Fourier coefficients for time-stepper comparisons, an
`AnalyticalBenchmark` supplies exact physical fields, bathymetry, moving
shorelines or wave fronts where present, and exact conserved quantities on a
`WaterWaveBase` domain (`BoundedBasinDomain`, `CoastalGridDomain`, or
`PeriodicBoxDomain`). Its fourteen benchmarks draw on classical and modern
derivations including [Lamb (1916)](@cite:Lamb1916),
[Stoker (1957)](@cite:Stoker1957),
[Carrier and Greenspan (1958)](@cite:Carrier1958),
[Peregrine (1966)](@cite:Peregrine1966),
[Thacker (1981)](@cite:Thacker1981),
[Dutykh and Clamond (2016)](@cite:Dutykh2013) and
[Clamond et al. (2017)](@cite:Clamond2015c).

Query its geometry with `domain(b)`, its horizontal dimension with
`horizontal_dimension(b)`, its still-water depth with [`bathymetry`](@ref), its
exact physical fields with [`evaluate`](@ref), its moving shoreline or front
positions with [`shoreline`](@ref), and its exact invariants with
[`conserved_quantities`](@ref).

```jldoctest
julia> using WaterWaveBenchmarks

julia> b = benchmark(:v_basin_rocking)
AnalyticalBenchmark :v_basin_rocking, exact antisymmetric rocking mode in a 45° V-shaped basin
  1D bounded basin in Float64, frequency ω = 3.132 rad/s

julia> evaluate(b, 0.5, 0.0).ψ ≈ 0.5 * b.parameters.a * b.parameters.ω
true
```
"""
struct AnalyticalBenchmark{D,T<:AbstractFloat,Dom<:AbstractWaveDomain{D,T},P<:NamedTuple,B,E,S,C}
    name::Symbol
    description::String
    equation::String
    source::String
    domain::Dom
    parameters::P
    bathymetry_fn::B
    evaluate_fn::E
    shoreline_fn::S
    conserved_fn::C
end

"""
    domain(b::AnalyticalBenchmark)

Return the `WaterWaveBase` domain (`BoundedBasinDomain`, `CoastalGridDomain`,
or `PeriodicBoxDomain`) on which the analytical benchmark `b` lives.

```jldoctest
julia> using WaterWaveBenchmarks

julia> domain(benchmark(:rectangular_sloshing)).depth
1.0
```
"""
domain(b::AnalyticalBenchmark) = b.domain
horizontal_dimension(::Type{<:AnalyticalBenchmark{D}}) where {D} = D
horizontal_dimension(b::AnalyticalBenchmark) = horizontal_dimension(typeof(b))
Base.eltype(::Type{<:AnalyticalBenchmark{D,T}}) where {D,T} = T
Base.eltype(b::AnalyticalBenchmark) = eltype(typeof(b))

function Base.show(io::IO, b::AnalyticalBenchmark{D,T}) where {D,T}
    print(io, "AnalyticalBenchmark :", b.name, " (", D, "D, ", T, ")")
end

function Base.show(io::IO, ::MIME"text/plain", b::AnalyticalBenchmark{D,T}) where {D,T}
    println(io, "AnalyticalBenchmark :", b.name, ", ", b.description)
    kind = b.domain isa BoundedBasinDomain ? "bounded basin" :
           b.domain isa PeriodicBoxDomain ? "periodic box" : "coastal domain"
    print(io, "  ", D, "D ", kind, " in ", T)
    if haskey(b.parameters, :ω)
        print(io, ", frequency ω = ", round(Float64(b.parameters.ω); sigdigits = 4), " rad/s")
    elseif haskey(b.parameters, :delta_break)
        print(io, ", breaking margin δ_break = ", round(Float64(b.parameters.delta_break); sigdigits = 4))
    elseif haskey(b.parameters, :shock_speed)
        print(io, ", shock speed S = ", round(Float64(b.parameters.shock_speed); sigdigits = 4), " m/s")
    elseif haskey(b.parameters, :froude)
        print(io, ", upstream Froude number Fr = ", round(Float64(b.parameters.froude); sigdigits = 4))
    elseif haskey(b.parameters, :c)
        print(io, ", wave speed c = ", round(Float64(b.parameters.c); sigdigits = 4))
    end
end

@inline function check_finite_real(::Type{T}, name::AbstractString, x::Real) where {T<:AbstractFloat}
    x isa Bool && throw(ArgumentError("$name must be a finite real number (got Bool $x)"))
    v = T(x)
    isfinite(v) || throw(DomainError(x, "$name must be finite in $T (got $x)"))
    return v
end

"""
    bathymetry(b::AnalyticalBenchmark, coords...)

Return the still-water depth `d(x)` (or `d(x, y)` in two horizontal dimensions)
of the analytical benchmark `b`, positive below still water `z = 0` and negative
above `z = 0` on dry sloping banks.

```jldoctest
julia> using WaterWaveBenchmarks

julia> bathymetry(benchmark(:v_basin_rocking), 0.25)
0.75
```
"""
function bathymetry(b::AnalyticalBenchmark{1,T}, x::Real) where {T}
    return b.bathymetry_fn(check_finite_real(T, "x", x))
end
function bathymetry(b::AnalyticalBenchmark{2,T}, x::Real, y::Real) where {T}
    return b.bathymetry_fn(check_finite_real(T, "x", x), check_finite_real(T, "y", y))
end
function bathymetry(b::AnalyticalBenchmark{D}, args...) where {D}
    throw(ArgumentError("benchmark :$(b.name) has horizontal dimension $D; pass $D spatial coordinate(s) to bathymetry"))
end

"""
    evaluate(b::AnalyticalBenchmark, args...; kwargs...)

Evaluate the exact physical fields of `b` at the given space and time coordinates,
returning a named tuple. One-dimensional benchmarks accept `(x, t)` for surface
or depth-averaged fields (and `(x, z, t)` when an interior potential field is
defined); two-dimensional benchmarks accept `(x, y, t)` (and `(x, y, z, t)` for
interior fields). Run-up benchmarks following
[Carrier and Greenspan (1958)](@cite:Carrier1958) and
[Rybkin et al. (2014)](@cite:Rybkin2014) also accept
`evaluate(b, σ, λ; chart = :hodograph)` for direct hodograph evaluation, using
Miller's downward Bessel recurrence ([Press et al. (2007)](@cite:Press2007),
§5.4.1). Improved-dispersion solitary profiles invert the parametric quadrature
of [Clamond et al. (2017)](@cite:Clamond2015c) by adaptive Gauss–Legendre
integration ([Press et al. (2007)](@cite:Press2007), §4.6.1).

```jldoctest
julia> using WaterWaveBenchmarks

julia> s = evaluate(benchmark(:ritter_dambreak), 0.0, 1.0);

julia> s.H ≈ 8 / 9
true
```
"""
@inline function evaluate(b::AnalyticalBenchmark{D,T}, a1::Real, a2::Real; chart::Union{Nothing,Symbol} = nothing) where {D,T}
    v1 = check_finite_real(T, "first coordinate", a1)
    v2 = check_finite_real(T, "second coordinate", a2)
    return chart === nothing ? b.evaluate_fn(v1, v2) : b.evaluate_fn(v1, v2; chart)
end
@inline function evaluate(b::AnalyticalBenchmark{D,T}, a1::Real, a2::Real, a3::Real) where {D,T}
    v1 = check_finite_real(T, "first coordinate", a1)
    v2 = check_finite_real(T, "second coordinate", a2)
    v3 = check_finite_real(T, "third coordinate", a3)
    return b.evaluate_fn(v1, v2, v3)
end
@inline function evaluate(b::AnalyticalBenchmark{D,T}, a1::Real, a2::Real, a3::Real, a4::Real) where {D,T}
    v1 = check_finite_real(T, "first coordinate", a1)
    v2 = check_finite_real(T, "second coordinate", a2)
    v3 = check_finite_real(T, "third coordinate", a3)
    v4 = check_finite_real(T, "fourth coordinate", a4)
    return b.evaluate_fn(v1, v2, v3, v4)
end

"""
    shoreline(b::AnalyticalBenchmark, t_or_λ)

Return the moving shoreline, contact point, or wave-front positions of the
analytical benchmark `b` at physical time `t` (or hodograph time `λ` for the
sloping-beach and bay run-up benchmarks of
[Carrier and Greenspan (1958)](@cite:Carrier1958) and
[Rybkin et al. (2014)](@cite:Rybkin2014), returning `t`, `x_s`, `runup`, `u_s`
and `J_c`). Also tracks wet-dry boundaries of
[Thacker (1981)](@cite:Thacker1981), contact points of
[Lamb (1916)](@cite:Lamb1916), and rarefaction and bore fronts of
[Stoker (1957)](@cite:Stoker1957). Throws `ArgumentError` when `b` has fixed
boundaries without a moving front.

```jldoctest
julia> using WaterWaveBenchmarks

julia> s = shoreline(benchmark(:thacker_planar), 0.0);

julia> (s.x_left, s.x_right)
(-8.0, 12.0)
```
"""
function shoreline(b::AnalyticalBenchmark{D,T}, arg::Real) where {D,T}
    b.shoreline_fn === nothing &&
        throw(ArgumentError("benchmark :$(b.name) has no moving shoreline or front"))
    return b.shoreline_fn(check_finite_real(T, "time coordinate", arg))
end

"""
    conserved_quantities(b::AnalyticalBenchmark)

Return the exact analytical invariants or headline diagnostic numbers of `b`
as a named tuple (energies, volumes, frequencies, shock speeds, breaking
margins or Froude numbers according to the benchmark), including the corrected
bowl volume of [Thacker (1981)](@cite:Thacker1981), p. 505, and the three
exact invariants of [Cheviakov and Dutykh (2023)](@cite:Cheviakov2023), p. 3.

```jldoctest
julia> using WaterWaveBenchmarks

julia> q = conserved_quantities(benchmark(:thacker_planar));

julia> q.volume ≈ 40 / 3
true
```
"""
conserved_quantities(b::AnalyticalBenchmark) = b.conserved_fn()

# ------------------------------------------------------------------------------
# Overflow-free hyperbolic vertical profile ratios on z ∈ [−d, 0]
# ------------------------------------------------------------------------------
function vertical_ratios(k::T, d::T, z::T) where {T<:AbstractFloat}
    # cosh(k(z + d)) / cosh(k d) and sinh(k(z + d)) / cosh(k d) without overflow
    e1 = exp(k * z)
    e2 = exp(-k * (z + 2d))
    den = one(T) + exp(-2k * d)
    return (e1 + e2) / den, (e1 - e2) / den
end

# ------------------------------------------------------------------------------
# 1. Closed-basin sloshing: rectangular tank (B02)
# ------------------------------------------------------------------------------
const RECTANGULAR_SLOSHING_EQ = "Δφ = 0 in (0, L) × (−d, 0), ∂_n φ = 0 on walls and bed, η_t = φ_z, φ_t + g η = 0 on z = 0"

struct RectangularSloshingEval{T<:AbstractFloat}
    d::T
    g::T
    a::T
    k::T
    ω::T
end
function (e::RectangularSloshingEval{T})(x_in::Real, t_in::Real) where {T}
    x, t = T(x_in), T(t_in)
    sx, cx = sincos(e.k * x)
    st, ct = sincos(e.ω * t)
    η = e.a * cx * st
    ψ = (e.a * e.g / e.ω) * cx * ct
    u = -(e.a * e.g * e.k / e.ω) * sx * ct
    w = e.a * e.ω * cx * ct
    return (; η, ψ, u, w)
end
function (e::RectangularSloshingEval{T})(x_in::Real, z_in::Real, t_in::Real) where {T}
    x, z, t = T(x_in), T(z_in), T(t_in)
    -e.d <= z <= zero(T) || throw(DomainError(z, "interior depth z must satisfy −d ⩽ z ⩽ 0"))
    sx, cx = sincos(e.k * x)
    st, ct = sincos(e.ω * t)
    C, S = vertical_ratios(e.k, e.d, z)
    η = e.a * cx * st
    φ = (e.a * e.g / e.ω) * cx * C * ct
    u = -(e.a * e.g * e.k / e.ω) * sx * C * ct
    w = (e.a * e.g * e.k / e.ω) * cx * S * ct
    return (; η, φ, u, w)
end

function rectangular_sloshing(::Type{T}; L = 2T(π), d = one(T), g = T(981) / 100,
                              a = one(T) / 100, mode::Integer = 1) where {T<:AbstractFloat}
    mode >= 1 || throw(ArgumentError("mode must be a positive integer (got $mode)"))
    LT, dT, gT, aT = T(L), T(d), T(g), T(a)
    all(isfinite, (LT, dT, gT, aT)) && LT > 0 && dT > 0 && gT > 0 || throw(ArgumentError("give finite positive L, d, g and finite a"))
    k = T(mode) * T(π) / LT
    ω = sqrt(gT * k * tanh(k * dT))
    dom = BoundedBasinDomain(((zero(T), LT), (-dT, dT)); depth = dT, gravity = gT)
    bath(x) = dT
    eval_fn = RectangularSloshingEval(dT, gT, aT, k, ω)
    conserved() = (; excess_volume = zero(T), volume = LT * dT,
                     energy = LT * gT * aT^2 / 4, frequency = ω, period = 2T(π) / ω)
    return AnalyticalBenchmark(
        :rectangular_sloshing,
        "linear standing gravity mode in a closed rectangular tank",
        RECTANGULAR_SLOSHING_EQ,
        "Dean and Dalrymple (1991), pp. 62–63, and Lamb (1916), §257, p. 433, Eqs. (1)–(5).",
        dom,
        (; L = LT, d = dT, g = gT, a = aT, mode = Int(mode), k, ω),
        bath, eval_fn, nothing, conserved,
    )
end

# ------------------------------------------------------------------------------
# 2. Closed-basin sloshing: 45° V-shaped basin rocking mode (B05, Lamb 1916)
# ------------------------------------------------------------------------------
const V_BASIN_EQ = "Δφ = 0 in |x| < z + d (−d < z < 0), ∂_n φ = 0 on x = ±(z + d), η_t = φ_z, φ_t + g η = 0 on z = 0"

struct VBasinRockingEval{T<:AbstractFloat}
    d::T
    a::T
    A::T
    ω::T
end
function (e::VBasinRockingEval{T})(x_in::Real, t_in::Real) where {T}
    x, t = T(x_in), T(t_in)
    st, ct = sincos(e.ω * t)
    η = (e.a / e.d) * x * st
    ψ = e.A * e.d * x * ct
    u = e.A * e.d * ct
    w = e.A * x * ct
    return (; η, ψ, u, w)
end
function (e::VBasinRockingEval{T})(x_in::Real, z_in::Real, t_in::Real) where {T}
    x, z, t = T(x_in), T(z_in), T(t_in)
    z + e.d >= abs(x) - 64 * eps(T) * e.d && z <= zero(T) + 64 * eps(T) * e.d ||
        throw(DomainError((x, z), "point must lie in the resting 45° V-basin |x| ⩽ z + d, −d ⩽ z ⩽ 0"))
    st, ct = sincos(e.ω * t)
    η = (e.a / e.d) * x * st
    φ = e.A * x * (z + e.d) * ct
    u = e.A * (z + e.d) * ct
    w = e.A * x * ct
    return (; η, φ, u, w)
end

function v_basin_rocking(::Type{T}; d = one(T), g = T(981) / 100, a = one(T) / 100) where {T<:AbstractFloat}
    dT, gT, aT = T(d), T(g), T(a)
    all(isfinite, (dT, gT, aT)) && dT > 0 && gT > 0 || throw(ArgumentError("give finite positive d, g and finite a"))
    ω = sqrt(gT / dT)
    A = aT * ω / dT
    dom = BoundedBasinDomain(((-dT, dT), (-dT, dT)); depth = dT, gravity = gT)
    bath(x) = dT - abs(x)
    eval_fn = VBasinRockingEval(dT, aT, A, ω)
    shore(t) = (δ = aT * sin(ω * t); (; x_left = -dT + δ, x_right = dT + δ, z_left = -δ, z_right = δ))
    conserved() = (; excess_volume = zero(T), volume = dT^2,
                     energy = gT * aT^2 * dT / 3, frequency = ω, period = 2T(π) / ω)
    return AnalyticalBenchmark(
        :v_basin_rocking,
        "exact antisymmetric rocking mode in a 45° V-shaped basin",
        V_BASIN_EQ,
        "Lamb (1916), §258, pp. 435–436, Eqs. (11)–(13) (with the velocity potential sign reversed and Eq. (13) divided by g).",
        dom,
        (; d = dT, g = gT, a = aT, A, ω),
        bath, eval_fn, shore, conserved,
    )
end

# ------------------------------------------------------------------------------
# 3. Closed-basin sloshing: 45° V-shaped basin symmetric mode (B05, Lamb 1916)
# ------------------------------------------------------------------------------
# Unique root s ∈ (π/2, π) of tan(s) + tanh(s) = 0, solved via f(s) = sin(s)cosh(s) + cos(s)sinh(s).
function v_basin_even_root(::Type{T}) where {T<:AbstractFloat}
    πT = T(π)
    lo, hi = πT / 2 + T(1) / 10, πT
    s = 3πT / 4
    tol = 8 * eps(T)
    for _ in 1:64
        ss, cs = sincos(s)
        sh, ch = sinh(s), cosh(s)
        f = ss * ch + cs * sh
        df = 2 * cs * ch
        if f > 0
            lo = s
        else
            hi = s
        end
        step = f / df
        s_new = s - step
        abs(step) <= tol * (one(T) + abs(s)) && return s_new
        if !(lo <= s_new <= hi)
            s_new = (lo + hi) / 2
        end
        s = s_new
    end
    return s
end

# Unique positive node x_node ∈ (0, d) where F(x, 0) = cosh(kx)cos(s) + cos(kx)cosh(s) = 0.
function v_basin_even_node(s::T, d::T) where {T<:AbstractFloat}
    cs, chs = cos(s), cosh(s)
    lo, hi = zero(T), one(T)
    ξ = T(55) / 100
    tol = 8 * eps(T)
    for _ in 1:64
        sx, cx = sincos(s * ξ)
        shx, chx = sinh(s * ξ), cosh(s * ξ)
        f = chx * cs + cx * chs
        df = s * (shx * cs - sx * chs)
        if f > 0
            lo = ξ
        else
            hi = ξ
        end
        step = f / df
        ξ_new = ξ - step
        abs(step) <= tol && return ξ_new * d
        if !(lo <= ξ_new <= hi)
            ξ_new = (lo + hi) / 2
        end
        ξ = ξ_new
    end
    return ξ * d
end

struct VBasinSymmetricEval{T<:AbstractFloat}
    d::T
    a::T
    B::T
    k::T
    ω::T
    ss::T
    cs::T
    shs::T
    chs::T
    F_wall::T
end
function (e::VBasinSymmetricEval{T})(x_in::Real, t_in::Real) where {T}
    x, t = T(x_in), T(t_in)
    st, ct = sincos(e.ω * t)
    sx, cx = sincos(e.k * x)
    shx, chx = sinh(e.k * x), cosh(e.k * x)
    F0 = chx * e.cs + cx * e.chs
    Fx = e.k * (shx * e.cs - sx * e.chs)
    Fz = e.k * (-chx * e.ss + cx * e.shs)
    η = (e.a * F0 / e.F_wall) * st
    ψ = e.B * F0 * ct
    u = e.B * Fx * ct
    w = e.B * Fz * ct
    return (; η, ψ, u, w)
end
function (e::VBasinSymmetricEval{T})(x_in::Real, z_in::Real, t_in::Real) where {T}
    x, z, t = T(x_in), T(z_in), T(t_in)
    z + e.d >= abs(x) - 64 * eps(T) * e.d && z <= zero(T) + 64 * eps(T) * e.d ||
        throw(DomainError((x, z), "point must lie in the resting 45° V-basin |x| ⩽ z + d, −d ⩽ z ⩽ 0"))
    st, ct = sincos(e.ω * t)
    ζ = z + e.d
    sx, cx = sincos(e.k * x)
    shx, chx = sinh(e.k * x), cosh(e.k * x)
    sz, cz = sincos(e.k * ζ)
    shz, chz = sinh(e.k * ζ), cosh(e.k * ζ)
    F0 = chx * e.cs + cx * e.chs
    F = chx * cz + cx * chz
    Fx = e.k * (shx * cz - sx * chz)
    Fz = e.k * (-chx * sz + cx * shz)
    η = (e.a * F0 / e.F_wall) * st
    φ = e.B * F * ct
    u = e.B * Fx * ct
    w = e.B * Fz * ct
    return (; η, φ, u, w)
end

function v_basin_symmetric(::Type{T}; d = one(T), g = T(981) / 100, a = one(T) / 100) where {T<:AbstractFloat}
    dT, gT, aT = T(d), T(g), T(a)
    all(isfinite, (dT, gT, aT)) && dT > 0 && gT > 0 || throw(ArgumentError("give finite positive d, g and finite a"))
    s = v_basin_even_root(T)
    k = s / dT
    ω = sqrt(gT * k * tanh(s))
    ss, cs = sincos(s)
    shs, chs = sinh(s), cosh(s)
    F_wall = 2 * cs * chs
    B = aT * gT / (ω * F_wall)
    x_node = v_basin_even_node(s, dT)
    dom = BoundedBasinDomain(((-dT, dT), (-dT, dT)); depth = dT, gravity = gT)
    bath(x) = dT - abs(x)
    eval_fn = VBasinSymmetricEval(dT, aT, B, k, ω, ss, cs, shs, chs, F_wall)
    shore(t) = (δ = aT * sin(ω * t); (; x_left = -(dT + δ), x_right = dT + δ, z_left = δ, z_right = δ))
    # Exact integral ∫_{-d}^d F(x, 0)² dx = d (cos²(s) + cosh²(s)) using tan(s) + tanh(s) = 0.
    energy_val = (gT * aT^2 * dT / 8) * (inv(cs^2) + inv(chs^2))
    conserved() = (; excess_volume = zero(T), volume = dT^2,
                     energy = energy_val, frequency = ω, period = 2T(π) / ω,
                     root_kd = s, node_x = x_node)
    return AnalyticalBenchmark(
        :v_basin_symmetric,
        "exact even two-node oscillation in a 45° V-shaped basin",
        V_BASIN_EQ,
        "Lamb (1916), §258, pp. 435–436, Eqs. (2)–(5).",
        dom,
        (; d = dT, g = gT, a = aT, B, k, s, ω, node_x = x_node),
        bath, eval_fn, shore, conserved,
    )
end

# ------------------------------------------------------------------------------
# 4, 5, 6. Nonlinear sloping-beach and bay run-up (Carrier & Greenspan 1958)
# ------------------------------------------------------------------------------
const CG_BEACH_EQ = "H_t + (H u)_x = 0, u_t + u u_x + η_x = 0 with H = x + η (dimensionless seaward chart σ = 4 √H)"
const CG_BAY_EQ = "(H^m)_t + (H^m u)_x = 0, u_t + u u_x + η_x = 0 with H = x + η (power-law bay chart σ = 4 √(m H))"

# Hodograph fields for a finite sum of bay modes φ(σ, λ) = Σ A_j calJ(m − 1, k_j σ) cos(k_j λ + θ_j).
function cg_modes_hodograph(modes, m::T, σ::T, λ::T) where {T<:AbstractFloat}
    ν = m - one(T)
    φ = zero(T)
    φ_λ = zero(T)
    φ_λλ = zero(T)
    u = zero(T)
    u_λ = zero(T)
    u_σ = zero(T)
    for (A, k, θ0) in modes
        z = k * σ
        st, ct = sincos(k * λ + θ0)
        j0, j1, j2 = calJ_triple(ν, z)
        φ += A * j0 * ct
        φ_λ += -A * k * j0 * st
        φ_λλ += -A * k * k * j0 * ct
        u += -(A * k * k / 2) * j1 * ct
        u_λ += (A * k * k * k / 2) * j1 * st
        u_σ += (A * k^4 * σ / (4 * (m + one(T)))) * j2 * ct
    end
    H = σ * σ / (16 * m)
    η = φ_λ / 4 - u * u / 2
    x = H - η
    t = u - λ / 2
    J_c = (one(T) - 2 * u_λ)^2 - (2 * u_σ)^2
    return (; x, t, H, η, u, φ, J_c, u_σ, u_λ, φ_λλ)
end

function cg_modes_shoreline(modes, m::T, λ::T) where {T<:AbstractFloat}
    h = cg_modes_hodograph(modes, m, zero(T), λ)
    return (; t = h.t, x_s = h.x, runup = -h.x, u_s = h.u, J_c = h.J_c)
end

# Invert t_s(λ) = u(0, λ) − λ/2 = t for λ_s on the pre-caustic branch (dt_s/dλ < 0).
function cg_invert_shoreline(modes, m::T, t::T) where {T<:AbstractFloat}
    bound = sum(abs(A) * k * k / 2 for (A, k, _) in modes)
    lo = -2 * t - bound - one(T) / 10
    hi = -2 * t + bound + one(T) / 10
    λ = -2 * t
    tol = 32 * eps(T)
    for _ in 1:80
        h = cg_modes_hodograph(modes, m, zero(T), λ)
        f = h.t - t
        df = h.u_λ - one(T) / 2
        if f > 0
            lo = λ
        else
            hi = λ
        end
        if abs(df) > eps(T)
            step = f / df
            λ_new = λ - step
            abs(step) <= tol * (one(T) + abs(λ)) && return λ_new
        else
            λ_new = (lo + hi) / 2
        end
        if !(lo <= λ_new <= hi)
            λ_new = (lo + hi) / 2
        end
        λ = λ_new
    end
    return λ
end

# Invert (x, t) -> (σ, λ) via damped Newton with exact Jacobian for pre-caustic Carrier-Greenspan waves.
function cg_modes_physical(modes, m::T, x::T, t::T) where {T<:AbstractFloat}
    λ_s = cg_invert_shoreline(modes, m, t)
    s0 = cg_modes_hodograph(modes, m, zero(T), λ_s)
    if x < s0.x - 64 * eps(T) * (one(T) + abs(s0.x))
        return (; H = zero(T), η = -x, u = zero(T), J_c = s0.J_c, σ = zero(T), λ = λ_s, wet = false)
    elseif x <= s0.x + 64 * eps(T) * (one(T) + abs(s0.x))
        return (; H = zero(T), η = s0.η, u = s0.u, J_c = s0.J_c, σ = zero(T), λ = λ_s, wet = true)
    end
    σ = 4 * sqrt(m * max(x - s0.x, eps(T)))
    λ = λ_s
    tol = 64 * eps(T)
    for _ in 1:80
        h = cg_modes_hodograph(modes, m, σ, λ)
        f1 = h.x - x
        f2 = h.t - t
        err = max(abs(f1), abs(f2))
        if err <= tol * (one(T) + abs(x) + abs(t))
            return (; H = h.H, η = h.η, u = h.u, J_c = h.J_c, σ, λ, wet = true)
        end
        # φ_σ = σ u / m ⇒ η_σ = (σ / (4 m)) u_λ − u u_σ,  η_λ = φ_λλ / 4 − u u_λ
        η_σ = (σ / (4 * m)) * h.u_λ - h.u * h.u_σ
        η_λ = h.φ_λλ / 4 - h.u * h.u_λ
        j11 = σ / (8 * m) - η_σ
        j12 = -η_λ
        j21 = h.u_σ
        j22 = h.u_λ - one(T) / 2
        det = j11 * j22 - j12 * j21
        abs(det) > eps(T)^2 || error("Carrier–Greenspan hodograph Jacobian vanished near (x=$x, t=$t); check breaking margin")
        dσ = -(j22 * f1 - j12 * f2) / det
        dλ = -(-j21 * f1 + j11 * f2) / det
        step = one(T)
        while σ + step * dσ < zero(T)
            step /= 2
        end
        best_err = err
        for _ in 1:12
            σ_try = max(zero(T), σ + step * dσ)
            λ_try = λ + step * dλ
            ht = cg_modes_hodograph(modes, m, σ_try, λ_try)
            e_try = max(abs(ht.x - x), abs(ht.t - t))
            if e_try < best_err || step < T(1) / 1024
                σ, λ = σ_try, λ_try
                break
            end
            step /= 2
        end
    end
    h = cg_modes_hodograph(modes, m, σ, λ)
    max(abs(h.x - x), abs(h.t - t)) <= 1024 * eps(T) * (one(T) + abs(x) + abs(t)) ||
        error("Carrier–Greenspan physical inversion did not converge at (x=$x, t=$t)")
    return (; H = h.H, η = h.η, u = h.u, J_c = h.J_c, σ, λ, wet = true)
end

function carrier_greenspan_periodic(::Type{T}; A = one(T) / 2, k = one(T), θ0 = zero(T), L = T(10)) where {T<:AbstractFloat}
    AT, kT, θT, LT = T(A), T(k), T(θ0), T(L)
    all(isfinite, (AT, kT, θT, LT)) && AT > 0 && kT > 0 && LT > 0 || throw(ArgumentError("give finite positive A, k, L and finite θ0"))
    AT * kT^3 <= one(T) || throw(ArgumentError("pre-caustic single-mode run-up requires A k³ ⩽ 1 (got $(AT * kT^3))"))
    modes = ((AT, kT, θT),)
    m = one(T)
    δ_break = (one(T) - AT * kT^3)^2
    dom = CoastalGridDomain(((-AT * kT, LT),); gravity = one(T), density = one(T))
    bath(x) = x
    function eval_fn(a1::Real, a2::Real; chart::Symbol = :physical)
        if chart === :hodograph
            h = cg_modes_hodograph(modes, m, T(a1), T(a2))
            return (; h.x, h.t, h.H, h.η, h.u, h.φ, h.J_c)
        elseif chart === :physical
            AT * kT^3 < one(T) || throw(ArgumentError("physical inversion requires strictly sub-caustic A k³ < 1; use chart = :hodograph at onset"))
            return cg_modes_physical(modes, m, T(a1), T(a2))
        end
        throw(ArgumentError("chart must be :physical or :hodograph (got :$chart)"))
    end
    shore(λ) = cg_modes_shoreline(modes, m, λ)
    conserved() = (; R_max = AT * kT / 4, R_min = -AT * kT / 4,
                     U_s_max = AT * kT^2 / 2, delta_break = δ_break)
    return AnalyticalBenchmark(
        :carrier_greenspan_periodic,
        "exact nonlinear periodic standing wave on a plane sloping beach",
        CG_BEACH_EQ,
        "Carrier and Greenspan (1958), pp. 98–101, Eqs. (2.1)–(2.14), in seaward chart σ = 4 √H.",
        dom,
        (; A = AT, k = kT, θ0 = θT, m, L = LT, delta_break = δ_break),
        bath, eval_fn, shore, conserved,
    )
end

function carrier_greenspan_bay(::Type{T}; A = one(T) / 5, k = one(T), m = T(3) / 2, θ0 = zero(T), L = T(10)) where {T<:AbstractFloat}
    AT, kT, mT, θT, LT = T(A), T(k), T(m), T(θ0), T(L)
    all(isfinite, (AT, kT, mT, θT, LT)) && AT > 0 && kT > 0 && mT > 0 && LT > 0 || throw(ArgumentError("give finite positive A, k, m, L and finite θ0"))
    AT * kT^3 <= one(T) || throw(ArgumentError("pre-caustic bay run-up requires A k³ ⩽ 1 (got $(AT * kT^3))"))
    modes = ((AT, kT, θT),)
    δ_break = (one(T) - AT * kT^3)^2
    dom = CoastalGridDomain(((-AT * kT, LT),); gravity = one(T), density = one(T))
    bath(x) = x
    function eval_fn(a1::Real, a2::Real; chart::Symbol = :physical)
        if chart === :hodograph
            h = cg_modes_hodograph(modes, mT, T(a1), T(a2))
            return (; h.x, h.t, h.H, h.η, h.u, h.φ, h.J_c)
        elseif chart === :physical
            AT * kT^3 < one(T) || throw(ArgumentError("physical inversion requires strictly sub-caustic A k³ < 1; use chart = :hodograph at onset"))
            return cg_modes_physical(modes, mT, T(a1), T(a2))
        end
        throw(ArgumentError("chart must be :physical or :hodograph (got :$chart)"))
    end
    shore(λ) = cg_modes_shoreline(modes, mT, λ)
    conserved() = (; R_max = AT * kT / 4, R_min = -AT * kT / 4,
                     U_s_max = AT * kT^2 / 2, delta_break = δ_break, bay_exponent = mT)
    return AnalyticalBenchmark(
        :carrier_greenspan_bay,
        "exact nonlinear periodic run-up in a power-law sloping bay",
        CG_BAY_EQ,
        "Carrier and Greenspan (1958), pp. 98–101, extended to power-law bay cross-sections S(H) = C H^m in seaward chart σ = 4 √(m H).",
        dom,
        (; A = AT, k = kT, m = mT, θ0 = θT, L = LT, delta_break = δ_break),
        bath, eval_fn, shore, conserved,
    )
end

function carrier_greenspan_packet(::Type{T};
                                  modes = ((T(3) / 25, one(T), zero(T)),
                                           (T(3) / 100, T(2), zero(T)),
                                           (T(3) / 250, T(3), zero(T))),
                                  L = T(10)) where {T<:AbstractFloat}
    LT = T(L)
    isfinite(LT) && LT > 0 && !isempty(modes) || throw(ArgumentError("give finite positive L and at least one harmonic (A, k, θ0)"))
    ms = Tuple((T(a), T(k), T(θ)) for (a, k, θ) in modes)
    all(entry -> all(isfinite, entry) && entry[2] > 0, ms) || throw(ArgumentError("every harmonic must have finite parameters and positive wavenumber k"))
    slope_bound = sum(abs(a) * k^3 for (a, k, _) in ms)
    slope_bound < one(T) || throw(ArgumentError("packet requires Σ |A_j| k_j³ < 1 for guaranteed monotonicity (got $slope_bound)"))
    m = one(T)
    amp_bound = sum(abs(a) * k for (a, k, _) in ms)
    # Tight shoreline extrema and breaking margin over one period for the packet.
    dom = CoastalGridDomain(((-amp_bound, LT),); gravity = one(T), density = one(T))
    bath(x) = x
    function eval_fn(a1::Real, a2::Real; chart::Symbol = :physical)
        if chart === :hodograph
            h = cg_modes_hodograph(ms, m, T(a1), T(a2))
            return (; h.x, h.t, h.H, h.η, h.u, h.φ, h.J_c)
        elseif chart === :physical
            return cg_modes_physical(ms, m, T(a1), T(a2))
        end
        throw(ArgumentError("chart must be :physical or :hodograph (got :$chart)"))
    end
    shore(λ) = cg_modes_shoreline(ms, m, λ)
    conserved() = (; U_s_bound = sum(abs(a) * k^2 / 2 for (a, k, _) in ms),
                     shoreline_slope_bound = slope_bound,
                     shoreline_Jc_min_bound = (one(T) - slope_bound)^2)
    return AnalyticalBenchmark(
        :carrier_greenspan_packet,
        "exact nonlinear three-harmonic Bessel packet on a plane sloping beach",
        CG_BEACH_EQ,
        "Carrier and Greenspan (1958), pp. 98–101, superposed across three periodic Bessel harmonics in seaward chart σ = 4 √H.",
        dom,
        (; modes = ms, m, L = LT),
        bath, eval_fn, shore, conserved,
    )
end

# ------------------------------------------------------------------------------
# 7 & 8. Thacker (1981) exact parabolic-basin moving-shoreline oscillations
# ------------------------------------------------------------------------------
const SHALLOW_1D_EQ = "H_t + (H u)_x = 0, u_t + u u_x − f v + g η_x = 0, v_t + u v_x + f u = 0 with H = d(x) + η"
const SHALLOW_2D_EQ = "H_t + (H u)_x + (H v)_y = 0, u_t + u u_x + v u_y − f v + g η_x = 0, v_t + u v_x + v v_y + f u + g η_y = 0"

function thacker_planar(::Type{T}; d0 = one(T), L = T(10), g = T(981) / 100,
                        η0 = T(2), f = zero(T)) where {T<:AbstractFloat}
    dT, LT, gT, ηT, fT = T(d0), T(L), T(g), T(η0), T(f)
    all(isfinite, (dT, LT, gT, ηT, fT)) && dT > 0 && LT > 0 && gT > 0 && ηT > 0 || throw(ArgumentError("give finite positive d0, L, g, η0 and finite f"))
    ω = sqrt(fT^2 + 2 * gT * dT / LT^2)
    span = LT + ηT + LT / 5
    dom = CoastalGridDomain(((-span, span),); gravity = gT)
    bath(x) = dT * (one(T) - (x / LT)^2)
    function eval_fn(x_in::Real, t_in::Real)
        x, t = T(x_in), T(t_in)
        st, ct = sincos(ω * t)
        xc = ηT * ct
        wet = abs(x - xc) < LT
        if !wet
            return (; H = zero(T), η = -bath(x), u = zero(T), v = zero(T), wet = false)
        end
        η = 2 * ηT * (dT / LT) * ct * (x / LT - (ηT / (2 * LT)) * ct)
        H = dT * (one(T) - ((x - xc) / LT)^2)
        u = -ηT * ω * st
        v = -ηT * fT * ct
        return (; H, η, u, v, wet = true)
    end
    shore(t) = (xc = ηT * cos(ω * t); (; x_left = xc - LT, x_right = xc + LT))
    conserved() = (; volume = T(4) / 3 * dT * LT, frequency = ω, period = 2T(π) / ω)
    return AnalyticalBenchmark(
        :thacker_planar,
        "nonlinear planar surface oscillation with moving shorelines in a parabolic canal",
        SHALLOW_1D_EQ,
        "Thacker (1981), pp. 503–504, Eqs. (33)–(35).",
        dom,
        (; d0 = dT, L = LT, g = gT, η0 = ηT, f = fT, ω),
        bath, eval_fn, shore, conserved,
    )
end

function thacker_bowl(::Type{T}; d0 = one(T), L = T(10), g = T(981) / 100,
                      η0 = T(2) / 5, f = zero(T)) where {T<:AbstractFloat}
    dT, LT, gT, ηT, fT = T(d0), T(L), T(g), T(η0), T(f)
    all(isfinite, (dT, LT, gT, ηT, fT)) && dT > 0 && LT > 0 && gT > 0 || throw(ArgumentError("give finite positive d0, L, g and finite η0, f"))
    ηT > -dT || throw(ArgumentError("central initial elevation must satisfy η0 > −d0"))
    ω = sqrt(8 * gT * dT / LT^2 + fT^2)
    A = ((dT + ηT)^2 - dT^2) / ((dT + ηT)^2 + dT^2)
    sA = sqrt(one(T) - A^2)
    r_max = LT * sqrt((one(T) + abs(A)) / sA)
    span = r_max * T(6) / 5
    dom = CoastalGridDomain(((-span, span), (-span, span)); gravity = gT)
    bath(x, y) = dT * (one(T) - (x * x + y * y) / LT^2)
    function eval_fn(x_in::Real, y_in::Real, t_in::Real)
        x, y, t = T(x_in), T(y_in), T(t_in)
        st, ct = sincos(ω * t)
        den = one(T) - A * ct
        q = sA / den
        r2 = x * x + y * y
        H_val = dT * q * (one(T) - (r2 / LT^2) * q)
        if H_val <= zero(T)
            return (; H = zero(T), η = -bath(x, y), u = zero(T), v = zero(T), wet = false)
        end
        η = H_val - bath(x, y)
        rot = fT * (sA + A * ct - one(T)) / 2
        rad = ω * A * st / 2
        u = (rad * x - rot * y) / den
        v = (rot * x + rad * y) / den
        return (; H = H_val, η, u, v, wet = true)
    end
    shore(t) = (; radius = LT * sqrt((one(T) - A * cos(ω * t)) / sA))
    conserved() = (; volume = T(π) * LT^2 * dT / 2, frequency = ω, period = 2T(π) / ω,
                     amplitude_parameter = A)
    return AnalyticalBenchmark(
        :thacker_bowl,
        "axisymmetric curved-surface oscillation in a circular parabolic bowl",
        SHALLOW_2D_EQ,
        "Thacker (1981), pp. 504–505, Eqs. (43) and (50)–(51) (exact volume V = π L² d0 / 2, correcting the factor η in Eq. (47)).",
        dom,
        (; d0 = dT, L = LT, g = gT, η0 = ηT, f = fT, ω, A),
        bath, eval_fn, shore, conserved,
    )
end

# ------------------------------------------------------------------------------
# 9 & 10. Shallow-water dam-break solutions: Ritter (1892) and Stoker (1957)
# ------------------------------------------------------------------------------
const DAMBREAK_EQ = "H_t + (H u)_x = 0, (H u)_t + (H u² + g H² / 2)_x = 0"

function ritter_dambreak(::Type{T}; h_L = T(2), g = T(981) / 100, x0 = zero(T), L = T(20)) where {T<:AbstractFloat}
    hT, gT, xT, LT = T(h_L), T(g), T(x0), T(L)
    all(isfinite, (hT, gT, xT, LT)) && hT > 0 && gT > 0 && LT > 0 || throw(ArgumentError("give finite positive h_L, g, L and finite x0"))
    c_L = sqrt(gT) * sqrt(hT)
    isfinite(c_L) || throw(ArgumentError("left wave speed √(g h_L) overflows $T"))
    dom = CoastalGridDomain(((xT - LT, xT + LT),); gravity = gT)
    bath(x) = zero(T)
    function eval_fn(x_in::Real, t_in::Real)
        x, t = T(x_in), T(t_in)
        t >= zero(T) || throw(DomainError(t, "dam-break solution requires t ⩾ 0"))
        if iszero(t)
            return x < xT ? (; H = hT, u = zero(T), c = c_L, region = :left) :
                            (; H = zero(T), u = zero(T), c = zero(T), region = :dry)
        end
        ξ = (x - xT) / t
        if ξ <= -c_L
            return (; H = hT, u = zero(T), c = c_L, region = :left)
        elseif ξ < 2 * c_L
            r_c = (2 - ξ / c_L) / 3
            c = c_L * r_c
            return (; H = hT * (r_c * r_c), u = T(2) / 3 * (c_L + ξ), c, region = :rarefaction)
        else
            return (; H = zero(T), u = zero(T), c = zero(T), region = :dry)
        end
    end
    shore(t) = (t >= zero(T) || throw(DomainError(t, "dam-break solution requires t ⩾ 0"));
                (; x_tail = xT - c_L * t, x_front = xT + 2 * c_L * t))
    conserved() = (; c_left = c_L, front_speed = 2 * c_L, depth_at_dam = T(4) / 9 * hT,
                     velocity_at_dam = T(2) / 3 * c_L)
    return AnalyticalBenchmark(
        :ritter_dambreak,
        "dry-bed shallow-water dam-break rarefaction wave",
        DAMBREAK_EQ,
        "Stoker (1957), §10.5, pp. 312–313, Eqs. (10.5.7)–(10.5.9), and §10.8, p. 334, crediting Ritter (1892).",
        dom,
        (; h_L = hT, g = gT, x0 = xT, L = LT, c_L),
        bath, eval_fn, shore, conserved,
    )
end

# Solve Stoker's exact Rankine-Hugoniot shock-speed equation (10.8.7) for q = S / c_R > 1.
function stoker_shock_ratio(c_L::T, c_R::T) where {T<:AbstractFloat}
    target = 2 * c_L / c_R
    function F_and_dF(q::T)
        r = sqrt(one(T) + 8 * q * q)
        u_r = q - (one(T) + r) / (4 * q)
        c_r = sqrt((r - one(T)) / 2)
        du_r = one(T) + (one(T) + r) / (4 * q * q) - 2 / r
        dc_r = 2 * q / (r * c_r)
        return u_r + 2 * c_r - target, du_r + 2 * dc_r
    end
    lo = one(T)
    hi = max(T(2), target + one(T))
    while first(F_and_dF(hi)) <= zero(T)
        hi *= 2
    end
    q = (lo + hi) / 2
    tol = 16 * eps(T)
    for _ in 1:80
        f, df = F_and_dF(q)
        if f < zero(T)
            lo = q
        else
            hi = q
        end
        step = f / df
        q_new = q - step
        abs(step) <= tol * q && return q_new
        if !(lo <= q_new <= hi)
            q_new = (lo + hi) / 2
        end
        q = q_new
    end
    return q
end

function stoker_dambreak(::Type{T}; h_L = T(2), h_R = one(T) / 2, g = T(981) / 100,
                         x0 = zero(T), L = T(20)) where {T<:AbstractFloat}
    hLT, hRT, gT, xT, LT = T(h_L), T(h_R), T(g), T(x0), T(L)
    all(isfinite, (hLT, hRT, gT, xT, LT)) && hLT > hRT > zero(T) && gT > 0 && LT > 0 ||
        throw(ArgumentError("give finite positive L, g, finite x0 and depths h_L > h_R > 0"))
    c_L, c_R = sqrt(gT) * sqrt(hLT), sqrt(gT) * sqrt(hRT)
    isfinite(c_L) && isfinite(c_R) || throw(ArgumentError("dam-break wave speeds √(g h) overflow $T"))
    q = stoker_shock_ratio(c_L, c_R)
    S = q * c_R
    r = sqrt(one(T) + 8 * q * q)
    c_m = c_R * sqrt((r - one(T)) / 2)
    h_m = hRT * ((r - one(T)) / 2)
    u_m = c_R * (q - (one(T) + r) / (4 * q))
    dom = CoastalGridDomain(((xT - LT, xT + LT),); gravity = gT)
    bath(x) = zero(T)
    function eval_fn(x_in::Real, t_in::Real)
        x, t = T(x_in), T(t_in)
        t >= zero(T) || throw(DomainError(t, "dam-break solution requires t ⩾ 0"))
        if iszero(t)
            return x < xT ? (; H = hLT, u = zero(T), c = c_L, region = :left) :
                            (; H = hRT, u = zero(T), c = c_R, region = :right)
        end
        ξ = (x - xT) / t
        if ξ <= -c_L
            return (; H = hLT, u = zero(T), c = c_L, region = :left)
        elseif ξ < u_m - c_m
            r_c = (2 - ξ / c_L) / 3
            c = c_L * r_c
            return (; H = hLT * (r_c * r_c), u = T(2) / 3 * (c_L + ξ), c, region = :rarefaction)
        elseif ξ < S
            return (; H = h_m, u = u_m, c = c_m, region = :plateau)
        else
            return (; H = hRT, u = zero(T), c = c_R, region = :right)
        end
    end
    shore(t) = (t >= zero(T) || throw(DomainError(t, "dam-break solution requires t ⩾ 0"));
                (; x_tail = xT - c_L * t, x_head = xT + (u_m - c_m) * t, x_shock = xT + S * t))
    conserved() = (; shock_speed = S, plateau_depth = h_m, plateau_velocity = u_m,
                     c_left = c_L, c_right = c_R, c_plateau = c_m)
    return AnalyticalBenchmark(
        :stoker_dambreak,
        "wet-bed shallow-water dam-break with rarefaction and Rankine–Hugoniot bore",
        DAMBREAK_EQ,
        "Stoker (1957), §10.8, pp. 334–337, Eqs. (10.8.1)–(10.8.9).",
        dom,
        (; h_L = hLT, h_R = hRT, g = gT, x0 = xT, L = LT, shock_speed = S, h_m, u_m),
        bath, eval_fn, shore, conserved,
    )
end

# ------------------------------------------------------------------------------
# 11. Clamond-Dutykh MSV exact steep-bed steady flow over a bump (Dutykh2013)
# ------------------------------------------------------------------------------
const MSV_EQ = "H_t + (H u)_x = 0, (u (1 + d_x²))_t + (g (H − d) + u² (1 + d_x²) / 2)_x = 0"

# Solve Z³ − α Z² + β = 0 with α > 0, β > 0 and 27 β < 4 α³ for Z⁻ < Z⁺ (supercritical / subcritical).
function msv_cubic_root(α::T, β::T, branch::Symbol) where {T<:AbstractFloat}
    disc = 4 * α^3 - 27 * β
    disc > zero(T) || throw(DomainError((α, β), "no smooth steady MSV branch exists at this steepness (4 α³ ⩽ 27 β)"))
    A = α / β
    arg = clamp(-sqrt(T(27)) / (2 * β) * A^(-T(3) / 2), -one(T), one(T))
    θ = acos(arg) / 3
    W = 2 * sqrt(A / 3) * (branch === :supercritical ? cos(θ) : cos(θ - 2 * T(π) / 3))
    Z = inv(W)
    # Polish once with Newton's method for full machine precision across all AbstractFloat types.
    for _ in 1:4
        f = ((Z - α) * Z) * Z + β
        df = (3 * Z - 2 * α) * Z
        Z -= f / df
    end
    return Z
end

function msv_steady_flow(::Type{T}; d0 = one(T), g = one(T), u0 = T(2),
                         a = one(T) / 2, b_half = T(5) / 2,
                         branch::Symbol = :supercritical, L = T(5)) where {T<:AbstractFloat}
    branch in (:supercritical, :subcritical) ||
        throw(ArgumentError("branch must be :supercritical or :subcritical (got :$branch)"))
    dT, gT, uT, aT, bT, LT = T(d0), T(g), T(u0), T(a), T(b_half), T(L)
    all(isfinite, (dT, gT, uT, aT, bT, LT)) && dT > 0 && gT > 0 && uT > 0 && bT > 0 && LT > 0 && aT < dT ||
        throw(ArgumentError("give finite positive d0, g, u0, b_half, L with finite a < d0"))
    Fr = uT / sqrt(gT * dT)
    dom = CoastalGridDomain(((-LT, LT),); gravity = gT)
    bed(x) = abs(x) < bT ? dT - aT * ((x / bT)^2 - one(T))^2 : dT
    bed_x(x) = abs(x) < bT ? -4 * aT * x * (x * x - bT * bT) / bT^4 : zero(T)
    function eval_fn(x_in::Real, t_in::Real = zero(T))
        x = T(x_in)
        dx_val = bed_x(x)
        d_val = bed(x)
        s2 = one(T) + dx_val * dx_val
        α = d_val / dT + Fr * Fr / 2
        β = Fr * Fr * s2 / 2
        Z = msv_cubic_root(α, β, branch)
        H = dT * Z
        η = H - d_val
        u = dT * uT / H
        w_bed = -u * dx_val
        U = u * s2
        return (; H, η, u, w_bed, U, d = d_val, d_x = dx_val)
    end
    # Check existence at the crest and steepest point of the bump.
    for x_chk in (zero(T), bT / sqrt(T(3)))
        eval_fn(x_chk, zero(T))
    end
    conserved() = (; discharge = dT * uT, bernoulli = uT * uT / 2, froude = Fr)
    return AnalyticalBenchmark(
        :msv_steady_flow,
        "exact steep-bed steady flow of the modified Saint-Venant equations over a bump",
        MSV_EQ,
        "Dutykh and Clamond (2016), pp. 9770–9772, Eqs. (2.12)–(2.13) and §2.3, and Clamond, Dutykh and Mitsotakis (2024), §4.7.3 (with the exact depth term d(x)/d0 restored in the Bernoulli cubic).",
        dom,
        (; d0 = dT, g = gT, u0 = uT, a = aT, b_half = bT, froude = Fr, branch, L = LT),
        bed, eval_fn, nothing, conserved,
    )
end

# ------------------------------------------------------------------------------
# 12. Clamond-Dutykh-Mitsotakis iSGN(β) exact solitary wave (Clamond2015c)
# ------------------------------------------------------------------------------
const ISGN_EQ = "H_t + (H u)_x = 0, q_t + (u q − u²/2 + g H − (1/2 + 3β/4) H² u_x² − (β/2) g (H² H_xx + H H_x²))_x = 0"

struct ISGNSolitaryEval{T<:AbstractFloat}
    d::T
    a::T
    α::T
    F::T
    β::T
    c::T
    κ::T
    c_crest::T
    denom::T
    crest_scale::T
    gl_x::Vector{T}
    gl_w::Vector{T}
end

@inline function isgn_dx_dξ(e::ISGNSolitaryEval{T}, ξ::T) where {T}
    u = e.κ * ξ / 2
    s = sech(u)
    th = tanh(u)
    r = one(T) + e.α * (s * s)
    num = e.c_crest + e.β * e.α * (th * th) * (e.F * e.F + e.F * r + r * r)
    return sqrt(num / e.denom)
end

@inline function isgn_gl_panel(e::ISGNSolitaryEval{T}, a::T, b::T) where {T}
    half = (b - a) / 2
    mid = (a + b) / 2
    s = zero(T)
    @inbounds for j in eachindex(e.gl_x)
        s += e.gl_w[j] * isgn_dx_dξ(e, mid + half * e.gl_x[j])
    end
    return half * s
end

function isgn_gl_adaptive(e::ISGNSolitaryEval{T}, a::T, b::T, q_ab::T, tol::T, depth::Int) where {T}
    mid = (a + b) / 2
    if depth <= 0 || mid == a || mid == b
        return q_ab
    end
    q_l = isgn_gl_panel(e, a, mid)
    q_r = isgn_gl_panel(e, mid, b)
    q_2 = q_l + q_r
    if abs(q_2 - q_ab) <= max(tol, 16 * eps(T) * abs(q_2))
        return q_2
    end
    return isgn_gl_adaptive(e, a, mid, q_l, tol / 2, depth - 1) +
           isgn_gl_adaptive(e, mid, b, q_r, tol / 2, depth - 1)
end

function isgn_x_of_ξ(e::ISGNSolitaryEval{T}, ξ::T) where {T}
    iszero(ξ) && return zero(T)
    iszero(e.β) && return ξ
    sgn = ξ < zero(T) ? -one(T) : one(T)
    A = abs(ξ)
    tol_total = 4 * eps(T) * (one(T) + A)
    total = zero(T)
    start = zero(T)
    # Pre-split the narrow crest boundary layer when close to the smooth-crest limit.
    if e.crest_scale > zero(T) && e.crest_scale < A
        q0 = isgn_gl_panel(e, zero(T), e.crest_scale)
        total += isgn_gl_adaptive(e, zero(T), e.crest_scale, q0, tol_total / 2, 24)
        start = e.crest_scale
    end
    rem = A - start
    if rem > zero(T)
        npanels = max(1, ceil(Int, Float64(rem * e.κ / 2)))
        h = rem / npanels
        panel_tol = tol_total / npanels
        for p in 0:npanels-1
            pa = start + p * h
            pb = p == npanels - 1 ? A : start + (p + 1) * h
            q0 = isgn_gl_panel(e, pa, pb)
            total += isgn_gl_adaptive(e, pa, pb, q0, panel_tol, 24)
        end
    end
    return sgn * total
end

function isgn_invert_x(e::ISGNSolitaryEval{T}, X::T) where {T}
    iszero(e.β) && return X
    iszero(X) && return zero(T)
    sgn = X < zero(T) ? -one(T) : one(T)
    target = abs(X)
    # Because 0 < dx/dξ ⩽ 1 everywhere, x(ξ) ⩽ ξ, so the root satisfies ξ ⩾ target.
    lo = target
    f_lo = isgn_x_of_ξ(e, lo) - target
    tol_f = 64 * eps(T) * (one(T) + target)
    abs(f_lo) <= tol_f && return sgn * lo
    step_hi = max(target / 4, inv(e.κ))
    hi = lo + step_hi
    f_hi = isgn_x_of_ξ(e, hi) - target
    for _ in 1:64
        f_hi >= zero(T) && break
        lo, f_lo = hi, f_hi
        step_hi *= 2
        hi = lo + step_hi
        f_hi = isgn_x_of_ξ(e, hi) - target
    end
    f_hi >= zero(T) || error("iSGN solitary-wave coordinate bracket failed at X = $X")
    ξ = lo + (hi - lo) * (-f_lo / (f_hi - f_lo))
    tol_ξ = 64 * eps(T)
    for _ in 1:80
        f = isgn_x_of_ξ(e, ξ) - target
        if f < zero(T)
            lo = ξ
        else
            hi = ξ
        end
        df = isgn_dx_dξ(e, ξ)
        dξ = f / df
        if abs(f) <= tol_f && abs(dξ) <= tol_ξ * (one(T) + abs(ξ))
            return sgn * (ξ - dξ)
        end
        ξ_new = ξ - dξ
        if !(lo < ξ_new < hi)
            ξ_new = (lo + hi) / 2
        end
        if abs(hi - lo) <= tol_ξ * (one(T) + abs(ξ_new)) && abs(isgn_x_of_ξ(e, ξ_new) - target) <= 8 * tol_f
            return sgn * ξ_new
        end
        ξ = ξ_new
    end
    error("iSGN solitary-wave coordinate inversion did not converge at X = $X")
end

function (e::ISGNSolitaryEval{T})(x_in::Real, t_in::Real) where {T}
    x, t = T(x_in), T(t_in)
    X = x - e.c * t
    ξ = isgn_invert_x(e, X)
    s = sech(e.κ * ξ / 2)
    η = e.a * (s * s)
    H = e.d + η
    u = e.c * η / H
    return (; η, H, u, ξ)
end

function isgn_solitary(::Type{T}; d = one(T), g = one(T), a = one(T) / 4,
                       β = T(2) / 15, L = T(48)) where {T<:AbstractFloat}
    dT, gT, aT, βT, LT = T(d), T(g), T(a), T(β), T(L)
    all(isfinite, (dT, gT, aT, βT, LT)) && dT > 0 && gT > 0 && aT > 0 && βT >= zero(T) && LT > 0 ||
        throw(ArgumentError("give finite positive d, g, a, L and finite β ⩾ 0"))
    α = aT / dT
    F = one(T) + α
    if βT > zero(T)
        F_max = sqrt(one(T) + 2 / (3 * βT))
        α * (2 + α) < 2 / (3 * βT) || throw(ArgumentError(
            "smooth iSGN solitary wave requires a/d < √(1 + 2/(3β)) − 1 ≈ $(round(Float64(F_max - 1); digits = 5)) (got $α)"))
    end
    c = sqrt(gT) * sqrt(dT) * sqrt(F)
    κ = sqrt(6 * α / (2 * F + 3 * βT * α)) / dT
    c_crest = F * (T(2) / 3 - βT * α * (2 + α))
    denom = (T(2) / 3) * F + βT * α
    crest_scale = zero(T)
    if βT > zero(T) && c_crest < denom / 8
        c1 = βT * α * 3 * F * F * (κ / 2)^2
        crest_scale = c1 > zero(T) ? 2 * sqrt(c_crest / c1) : zero(T)
    end
    ngl = Base.precision(T) <= 24 ? 8 : Base.precision(T) <= 53 ? 12 : 24
    gl_x, gl_w = gauss_legendre(T, ngl)
    dom = CoastalGridDomain(((-LT, LT),); gravity = gT)
    bath(x) = dT
    eval_fn = ISGNSolitaryEval(dT, aT, α, F, βT, c, κ, c_crest, denom, crest_scale, gl_x, gl_w)
    conserved() = (; amplitude = aT, speed = c, froude_squared = F, inverse_width = κ, beta = βT)
    return AnalyticalBenchmark(
        :isgn_solitary,
        "exact solitary wave of the improved Serre–Green–Naghdi equations",
        ISGN_EQ,
        "Clamond, Dutykh and Mitsotakis (2017), p. 251, Eqs. (47)–(50).",
        dom,
        (; d = dT, g = gT, a = aT, β = βT, c, κ, L = LT),
        bath, eval_fn, nothing, conserved,
    )
end

# ------------------------------------------------------------------------------
# 13. BBM / Peregrine (1966) exact solitary wave
# ------------------------------------------------------------------------------
const BBM_EQ = "η_t + c₀ η_x + (3 c₀ / (2 d)) η η_x − (d² / 6) η_xxt = 0"

function bbm_solitary(::Type{T}; d = T(2), g = standard_gravity(T), ρ = fresh_water_density(T),
                      a = T(2) / 5, x0 = zero(T), L = T(120)) where {T<:AbstractFloat}
    dT, gT, ρT, aT, xT, LT = T(d), T(g), T(ρ), T(a), T(x0), T(L)
    all(isfinite, (dT, gT, ρT, aT, xT, LT)) && dT > 0 && gT > 0 && ρT > 0 && aT > 0 && LT > 0 ||
        throw(ArgumentError("give finite positive d, g, ρ, a, L and finite x0"))
    c0 = sqrt(gT * dT)
    c = c0 * (one(T) + aT / (2 * dT))
    κ = sqrt(3 * aT / (2 * dT^2 * (2 * dT + aT)))
    dom = CoastalGridDomain(((-LT, LT),); gravity = gT, density = ρT)
    bath(x) = dT
    function eval_fn(x_in::Real, t_in::Real)
        x, t = T(x_in), T(t_in)
        s = sech(κ * (x - xT - c * t))
        η = aT * s * s
        return (; η, H = dT + η, u = c0 * η / dT)
    end
    conserved() = (; excess_volume = 2 * aT / κ,
                     momentum = ρT * sqrt(gT / dT) * (4 * aT^2 / (3 * κ) + 8 * aT^2 * dT^2 * κ / 45),
                     energy = ρT * gT * (4 * aT^2 / (3 * κ) + 8 * aT^3 / (15 * dT * κ)),
                     speed = c, inverse_width = κ)
    return AnalyticalBenchmark(
        :bbm_solitary,
        "exact solitary wave of the Benjamin–Bona–Mahony equation",
        BBM_EQ,
        "Peregrine (1966), pp. 322–323, Eq. (3); Benjamin, Bona and Mahony (1972), pp. 48–50; Cheviakov and Dutykh (2023), §2.2, p. 3, Eqs. (2.8)–(2.11).",
        dom,
        (; d = dT, g = gT, ρ = ρT, a = aT, x0 = xT, L = LT, c0, c, κ),
        bath, eval_fn, nothing, conserved,
    )
end

# ------------------------------------------------------------------------------
# 14. Two-dimensional oblique periodic linear gravity wave
# ------------------------------------------------------------------------------
const LINEAR_2D_EQ = "η_t = |k| tanh(|k| d) ψ, ψ_t = −g η on (0, L_x) × (0, L_y)"

struct Linear2DEval{T<:AbstractFloat}
    d::T
    g::T
    a::T
    kx::T
    ky::T
    κ::T
    ω::T
end
function (e::Linear2DEval{T})(x_in::Real, y_in::Real, t_in::Real) where {T}
    x, y, t = T(x_in), T(y_in), T(t_in)
    s, c = sincos(e.kx * x + e.ky * y - e.ω * t)
    η = e.a * c
    ψ = (e.a * e.g / e.ω) * s
    u = (e.a * e.g * e.kx / e.ω) * c
    v = (e.a * e.g * e.ky / e.ω) * c
    w = e.a * e.ω * s
    return (; η, ψ, u, v, w)
end
function (e::Linear2DEval{T})(x_in::Real, y_in::Real, z_in::Real, t_in::Real) where {T}
    x, y, z, t = T(x_in), T(y_in), T(z_in), T(t_in)
    -e.d <= z <= zero(T) || throw(DomainError(z, "interior depth z must satisfy −d ⩽ z ⩽ 0"))
    s, c = sincos(e.kx * x + e.ky * y - e.ω * t)
    C, S = vertical_ratios(e.κ, e.d, z)
    η = e.a * c
    φ = (e.a * e.g / e.ω) * C * s
    u = (e.a * e.g * e.kx / e.ω) * C * c
    v = (e.a * e.g * e.ky / e.ω) * C * c
    w = (e.a * e.g * e.κ / e.ω) * S * s
    return (; η, φ, u, v, w)
end

function linear_2d(::Type{T}; L = (2T(π), 2T(π)), sizes = (17, 17), d = T(2),
                   g = T(981) / 100, a = one(T) / 10, modes = (1, 2)) where {T<:AbstractFloat}
    Lx, Ly = T(L[1]), T(L[2])
    dT, gT, aT = T(d), T(g), T(a)
    mx, my = Int(modes[1]), Int(modes[2])
    (mx != 0 || my != 0) || throw(ArgumentError("give at least one nonzero mode index"))
    all(isfinite, (Lx, Ly, dT, gT, aT)) && Lx > 0 && Ly > 0 && dT > 0 && gT > 0 ||
        throw(ArgumentError("give finite positive lengths, depth, gravity and finite amplitude"))
    kx = 2 * T(π) * T(mx) / Lx
    ky = 2 * T(π) * T(my) / Ly
    κ = hypot(kx, ky)
    ω = sqrt(gT * κ * tanh(κ * dT))
    dom = PeriodicBoxDomain((Lx, Ly), (Int(sizes[1]), Int(sizes[2])); depth = dT, gravity = gT)
    bath(x, y) = dT
    eval_fn = Linear2DEval(dT, gT, aT, kx, ky, κ, ω)
    area = Lx * Ly
    conserved() = (; excess_volume = zero(T), volume = area * dT,
                     energy = area * gT * aT^2 / 2, mean_energy = gT * aT^2 / 2,
                     frequency = ω, period = 2T(π) / ω)
    return AnalyticalBenchmark(
        :linear_2d,
        "oblique linear gravity wave on a two-dimensional periodic rectangle",
        LINEAR_2D_EQ,
        "Craik (2004), pp. 5–6; Dean and Dalrymple (1991), p. 62, Eqs. (3.42)–(3.43), generalized to two horizontal dimensions.",
        dom,
        (; L = (Lx, Ly), d = dT, g = gT, a = aT, modes = (mx, my), kx, ky, κ, ω),
        bath, eval_fn, nothing, conserved,
    )
end

const ANALYTICAL_BENCHMARKS = (;
    rectangular_sloshing,
    v_basin_rocking,
    v_basin_symmetric,
    carrier_greenspan_periodic,
    carrier_greenspan_bay,
    carrier_greenspan_packet,
    thacker_planar,
    thacker_bowl,
    ritter_dambreak,
    stoker_dambreak,
    msv_steady_flow,
    isgn_solitary,
    bbm_solitary,
    linear_2d,
)

"""
    benchmark_names()

Return a tuple of symbols naming the solver-agnostic exact analytical
benchmarks accepted by [`benchmark`](@ref).

```jldoctest
julia> using WaterWaveBenchmarks

julia> :carrier_greenspan_periodic in benchmark_names()
true
```
"""
benchmark_names() = keys(ANALYTICAL_BENCHMARKS)

"""
    benchmark(name::Symbol; T = Float64, kwargs...)

Return the solver-agnostic [`AnalyticalBenchmark`](@ref) called `name` in the
floating-point type `T`, forwarding any benchmark-specific keyword parameters.

| name | benchmark | equation |
| --- | --- | --- |
| `:rectangular_sloshing` | linear standing mode in a rectangular tank | linear potential flow ([Dean and Dalrymple (1991)](@cite:Dean1991); [Lamb (1916)](@cite:Lamb1916), §257) |
| `:v_basin_rocking` | antisymmetric rocking mode in a 45° V-basin | linear potential flow ([Lamb (1916)](@cite:Lamb1916), §258, Eqs. (11)–(13)) |
| `:v_basin_symmetric` | even two-node mode in a 45° V-basin | linear potential flow ([Lamb (1916)](@cite:Lamb1916), §258, Eqs. (2)–(5)) |
| `:carrier_greenspan_periodic` | periodic nonlinear run-up on a plane beach | nonlinear shallow water ([Carrier and Greenspan (1958)](@cite:Carrier1958); [Synolakis (1987)](@cite:Synolakis1987)) |
| `:carrier_greenspan_bay` | periodic nonlinear run-up in a power-law bay | bay shallow water ([Carrier and Greenspan (1958)](@cite:Carrier1958); [Rybkin et al. (2014)](@cite:Rybkin2014)) |
| `:carrier_greenspan_packet` | three-harmonic nonlinear Bessel run-up packet | nonlinear shallow water ([Carrier and Greenspan (1958)](@cite:Carrier1958)) |
| `:thacker_planar` | planar surface oscillation in a parabolic canal | nonlinear shallow water ([Thacker (1981)](@cite:Thacker1981), pp. 503–504) |
| `:thacker_bowl` | axisymmetric curved oscillation in a circular parabolic bowl | 2D shallow water ([Thacker (1981)](@cite:Thacker1981), pp. 504–505) |
| `:ritter_dambreak` | dry-bed dam-break rarefaction wave | nonlinear shallow water ([Stoker (1957)](@cite:Stoker1957), §10.5) |
| `:stoker_dambreak` | wet-bed dam-break with rarefaction and bore | nonlinear shallow water ([Stoker (1957)](@cite:Stoker1957), §10.8) |
| `:msv_steady_flow` | steep-bed steady flow over a smooth bump | modified Saint-Venant ([Dutykh and Clamond (2016)](@cite:Dutykh2013); [Clamond et al. (2024)](@cite:Clamond2024), §4.7.3) |
| `:isgn_solitary` | solitary wave of the improved Serre equations | improved Serre–Green–Naghdi ([Clamond et al. (2017)](@cite:Clamond2015c), p. 251) |
| `:bbm_solitary` | solitary wave of the BBM equation | Benjamin–Bona–Mahony ([Peregrine (1966)](@cite:Peregrine1966); [Benjamin et al. (1972)](@cite:Benjamin1972a); [Cheviakov and Dutykh (2023)](@cite:Cheviakov2023)) |
| `:linear_2d` | oblique linear gravity wave on a 2D periodic rectangle | 2D linear potential flow ([Craik (2004)](@cite:Craik2004); [Dean and Dalrymple (1991)](@cite:Dean1991); [Lannes (2013)](@cite:Lannes2013)) |

```jldoctest
julia> using WaterWaveBenchmarks

julia> b = benchmark(:stoker_dambreak; h_L = 2.0, h_R = 0.5);

julia> round(conserved_quantities(b).shock_speed; digits = 4)
4.1663
```
"""
function benchmark(name::Symbol; T::Type{<:AbstractFloat} = Float64, kwargs...)
    haskey(ANALYTICAL_BENCHMARKS, name) ||
        throw(ArgumentError("no analytical benchmark is called :$name; the names are $(join(repr.(benchmark_names()), ", "))"))
    eps(T) <= eps(Float32) ||
        throw(ArgumentError("benchmarks require at least single precision (got T = $T)"))
    return ANALYTICAL_BENCHMARKS[name](T; kwargs...)
end
