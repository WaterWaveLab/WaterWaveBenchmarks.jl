# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

mutable struct Evaluations
    count::Int
    limit::Int
    exhausted::Bool
end
Evaluations() = Evaluations(0, typemax(Int), false)
Base.getindex(e::Evaluations) = e.count
const BUDGET = "evaluation budget exhausted"
function Base.setindex!(e::Evaluations, n)
    (e.limit == typemax(Int) || e.count <= n) || error("increase w.evaluations[] after each evaluation, never reset it")
    if n > e.limit
        e.exhausted = true
        error(BUDGET)
    end
    e.count = n
end

"""
    BenchmarkWave
    BenchmarkWave(; problem, initial, duration, x, k,
                  name = :custom, description = "a user wave",
                  equation = "", source = "", parameters = (;),
                  profile = nothing, conserved = nothing)

A wave on which methods are compared, made by [`wave`](@ref) or built with the
keyword constructor above for a wave of your own. Give an ordinary
`SemilinearProblem` whose force knows nothing of counting, the initial state,
the `duration`, the grid points `x` and the wavenumbers `k` (ranges are
accepted). The constructor wraps `problem` so that calls to `problem.nonlinear!`
count automatically in `evaluations[]`.

Its fields are

- `name`, `description`, `equation` and `source`, the work where the solution or the equation is published;
- `parameters`, the numbers of the equation and of the solution, by their names, with `envelope = true` when the
  wave is the complex envelope of a wave packet and `false` when it is a real elevation or velocity;
- `x`, the points of the grid, and `k`, the wavenumbers in the order of `fft`, or the pairs `(x, y)` and
  `(kx, ky)` in two horizontal directions, along the first and second axis of each array;
- `problem`, the equation as a `SemilinearProblem` for the methods of `WaveTimeSteppers`;
- `initial`, the state at time zero, never changed: work on a copy;
- `duration`, the time over which methods are compared;
- `profile`, an optional function `(x, t) -> value` (or pair of values) at one grid point `x`, used by
  [`exact_solution`](@ref), with the arguments `(x, y, t)` in two directions;
- `conserved`, an optional function `state -> NamedTuple` used by [`conserved_quantities`](@ref);
- `evaluations[]`, the number of times that `problem.nonlinear!` was called.

When `envelope` is omitted from `parameters`, the kind is inferred from
`profile` or from complex grid values of the state when certain, and asked for
by [`on_grid`](@ref) otherwise. When `conserved` is omitted,
[`conserved_quantities`](@ref) returns an empty named tuple.

The state holds all Fourier coefficients `û = fft(u) ./ length(u)` in one array, or in a
tuple of arrays for several fields. The first entry is the mean of the wave.
The half spectrum of `rfft` is refused, since the norm of the error needs the
other half as well. Nonlinear products are evaluated without aliasing by
zero-padding to a power of two ([Canuto et al. (2006)](@cite:Canuto2006),
§3.4.2; [Gottlieb and Orszag (1977)](@cite:Gottlieb1977), §10). A wave owns the
memory in which its equation is computed, so that tasks running side by side
need one wave each. The linear fields are elevation and surface potential
(η, ψ) ([Lannes (2013)](@cite:Lannes2013), §1.3.2;
[Craig and Sulem (1993)](@cite:Craig1993), §2). The Serre fields are (η, G),
with `G = H u − (H³ u_x)_x/3` ([Le Métayer et al. (2010)](@cite:LeMetayer2010),
p. 2038; [Zoppou et al. (2017)](@cite:Zoppou2017), p. 74).

```jldoctest
julia> using WaterWaveBenchmarks, WaveTimeSteppers, FFTW

julia> n, L, A, k0 = 33, 2π, 0.5, 2.0;

julia> x, k = (0:n-1) .* (L / n), fftfreq(n, n) .* (2π / L);

julia> profile(x, t) = A * cis(k0 * x - (k0^2 / 2 - A^2) * t);

julia> problem = SemilinearProblem(DiagonalLinear(-0.5im .* k .^ 2)) do rate, u, t
           ψ = bfft(u)
           rate .= fft(@. im * abs2(ψ) * ψ) ./ n
       end;

julia> w = BenchmarkWave(; name = :nls_plane, problem,
           initial = fft(profile.(x, 0.0)) ./ n, duration = 2.0, x, k, profile);

julia> cost_at(compare(w, LawsonDP54(); repeats = 0), 1e-6)[1].smallest_error < 1e-6
true
```
"""
struct BenchmarkWave{T<:AbstractFloat,G,P<:SemilinearProblem,S,F,C}
    name::Symbol
    description::String
    equation::String
    source::String
    parameters::NamedTuple
    x::G                                   # a Vector{T}, or two of them for two horizontal directions
    k::G
    problem::P
    initial::S
    duration::T
    profile::F                             # (x, t) -> the exact values, or nothing
    conserved::C                           # state -> the conserved quantities, by their names
    evaluations::Evaluations
end

directions(x) = x isa Tuple ? x : (x,)
grid_size(w) = length.(directions(w.x))

function has_imaginary(u, ::Type{T}) where {T}
    for a in components(on_host(u))
        values = bfft(a)
        scale = max(one(T), maximum(abs, values))
        maximum(abs ∘ imag, values) > 100 * eps(T) * scale && return true
    end
    return false
end

function infer_envelope(profile, x, initial, duration::T) where {T}
    if profile !== nothing
        # A complex profile may well return a real number at some points.
        points = Iterators.product(directions(x)...)
        return any(v -> v isa Complex, Iterators.flatten(profile(p..., t) for p in points, t in (zero(T), duration)))
    end
    return has_imaginary(initial, T) ? true : nothing
end

function BenchmarkWave(; problem::SemilinearProblem, initial, duration::Real,
                       x::Union{AbstractVector,NTuple{2,AbstractVector}}, k::Union{AbstractVector,NTuple{2,AbstractVector}},
                       name::Union{Symbol,AbstractString} = :custom,
                       description::AbstractString = "a user wave",
                       equation::AbstractString = "",
                       source::AbstractString = "",
                       parameters::NamedTuple = (;),
                       profile = nothing, conserved = nothing)
    initial isa Union{AbstractArray,Tuple} || throw(ArgumentError("give initial as one array of coefficients or a tuple of such arrays"))
    n, modes = length.(directions(x)), length.(directions(k))
    half = (n[1] ÷ 2 + 1, n[2:end]...)
    n[1] > 2 && half in (modes, size.(components(initial))...) && throw(ArgumentError(
        "give the full spectrum fft(u) ./ length(u) and the wavenumbers fftfreq(n, n) (got the half spectrum of rfft)"))
    modes == n && minimum(n) >= 2 ||
        throw(ArgumentError("give grid points x and wavenumbers k of the same length, at least 2 in each direction"))
    isfinite(duration) && duration > 0 ||
        throw(ArgumentError("give a positive finite duration (got $duration)"))
    T = float(promote_type(map(a -> real(eltype(a)), components(initial))...))      # not that of a duration written as 2.0
    vectors(v) = v isa Tuple ? map(vectors, v) : collect(T, v)
    xv, kv, dur = vectors(x), vectors(k), T(duration)
    count = Evaluations()
    force = problem.nonlinear!
    counted = SemilinearProblem(problem.linear; energy = problem.energy, noise = problem.noise) do rate, u, t
        count[] += 1
        force(rate, u, t)
    end
    state = deepcopy(initial)
    params = parameters
    if !haskey(params, :envelope)
        env = infer_envelope(profile, xv, state, dur)
        env === nothing || (params = (; params..., envelope = env))
    end
    w = BenchmarkWave(Symbol(name), String(description), String(equation), String(source),
                      params, xv, kv, counted, state, dur, profile, conserved, count)
    check_state(w, w.initial)
    return w
end

function Base.show(io::IO, ::MIME"text/plain", w::BenchmarkWave)
    println(io, "BenchmarkWave :", w.name, ", ", w.description)
    eq = isempty(w.equation) ? "" : w.equation * " "
    lengths = map(x -> round(Float64(length(x) * (x[2] - x[1])); sigdigits = 3), directions(w.x))
    print(io, "  ", eq, length(lengths) == 1 ? "on a period of length " : "on a rectangle of ", join(lengths, " × "), ", with ",
          points_text(w), ", for a duration of ", round(Float64(w.duration); sigdigits = 3))
end
Base.show(io::IO, w::BenchmarkWave) = print(io, "BenchmarkWave :", w.name, " with ", points_text(w), " of ", typeof(w.duration))
points_text(w) = join(grid_size(w), " × ") * " points"

"""
    wave(name; n = nothing, T = Float64, largest = nothing)
    wave(name, n; T = Float64, largest = nothing)

Return the [`BenchmarkWave`](@ref) called `name`, on `n` points (an odd number,
chosen for each wave by default) and in the number type `T`. For a type such as
`BigFloat`, load the package `GenericFFT` first.

The seas `:turbulence` and `:damped_turbulence` evolve the wave-turbulence model
of [Majda et al. (1997)](@cite:Majda1997), p. 11, Eq. (2.1), starting with modes
0 < |k| < J, where J = `largest` or two thirds of the cutoff rounded down, and
deterministic random phases from generator C1 of
[Press et al. (2007)](@cite:Press2007), p. 348. Fix J across grids to keep the
same waves and viscosity. For `:damped_turbulence` the rate is
1/(20|k|) + (k/J)⁸ for nonzero k. Both damping and negative powers of |∂ₓ|
vanish on the mean.

The two developed seas start from stored Fourier coefficients on 511 points,
adapting the forced and damped model of
[Zakharov et al. (2001)](@cite:Zakharov2001), pp. 575 and 591 to 592. The
forcing acts on 6 ⩽ |k| ⩽ 9. The mean stays zero. The small-scale sink is tied
to the cutoff at 255, so both waves require this grid. Each number type receives
the same Float64 data converted to `T`.

The wave `:disturbed_train` starts from `:cnoidal`. On the 65-point grid add
`0.1 abs(û₁) 2^(1−j) cis(j²)` to each harmonic j from 1 to 5 and the conjugate
to −j. On other grids multiply those same increments by `cis(π j (1/n − 1/65))`
to account for the change of origin. This requires at least 11 points.

| name | wave | equation |
| --- | --- | --- |
| `:linear` | a gravity wave of small amplitude | linear water waves on depth `d` ([Craik (2004)](@cite:Craik2004); [Dean and Dalrymple (1991)](@cite:Dean1991); [Craig and Sulem (1993)](@cite:Craig1993); [Lannes (2013)](@cite:Lannes2013)) |
| `:soliton` | a solitary wave packet that travels | cubic Schrödinger ([Zakharov (1968)](@cite:Zakharov1968); [Zakharov and Shabat (1972)](@cite:Zakharov1972); [Agrawal (2007)](@cite:Agrawal2007a)) |
| `:bound_state` | two solitons bound together, which narrow and widen in turn | cubic Schrödinger ([Agrawal (2007)](@cite:Agrawal2007a), p. 135) |
| `:breather` | a periodic breather that returns to a uniform wave | cubic Schrödinger ([Akhmediev et al. (1985)](@cite:Akhmediev1985); [Akhmediev and Korneev (1986)](@cite:Akhmediev1986); [Akhmediev et al. (1987)](@cite:Akhmediev1987)) |
| `:plane_wave` | a uniform wave with its nonlinear frequency | Majda–McLaughlin–Tabak ([Majda et al. (1997)](@cite:Majda1997); [Cousins and Sapsis (2014)](@cite:Cousins2014); [Dù and Bühler (2023)](@cite:Du2023)) |
| `:turbulence` | a sea of many waves with random phases | Majda–McLaughlin–Tabak ([Majda et al. (1997)](@cite:Majda1997); [Press et al. (2007)](@cite:Press2007)) |
| `:damped_turbulence` | the same sea with drag and viscosity | Majda–McLaughlin–Tabak ([Majda et al. (1997)](@cite:Majda1997)) |
| `:focusing_sea` | a developed sea with strong peaks | forced and damped MMT ([Zakharov et al. (2001)](@cite:Zakharov2001)) |
| `:defocusing_sea` | a developed sea with weaker peaks | forced and damped MMT ([Zakharov et al. (2001)](@cite:Zakharov2001)) |
| `:falling_film` | waves on a film flowing down a plane | Kuramoto–Sivashinsky ([Oron et al. (1997)](@cite:Oron1997); [Saprykin et al. (2005)](@cite:Saprykin2005); [Kassam and Trefethen (2005)](@cite:Kassam2005)) |
| `:viscous_bore` | a steep front smoothed by viscosity | viscous Burgers ([Hopf (1950)](@cite:Hopf1950); [Cole (1951)](@cite:Cole1951); [Whitham (1974)](@cite:Whitham1974)) |
| `:carried_bore` | the same front carried by a unit current | viscous Burgers ([Hopf (1950)](@cite:Hopf1950); [Cole (1951)](@cite:Cole1951)) |
| `:cnoidal` | a periodic wave train | Korteweg–de Vries ([Boussinesq (1877)](@cite:Boussinesq1877); [Korteweg and de Vries (1895)](@cite:Korteweg1895); [Whitham (1974)](@cite:Whitham1974); [Drazin and Johnson (1989)](@cite:Drazin1989); [Ablowitz (2011)](@cite:Ablowitz2011)) |
| `:disturbed_train` | a travelling train with five harmonics disturbed | Korteweg–de Vries ([Korteweg and de Vries (1895)](@cite:Korteweg1895)) |
| `:steady_train` | a stationary train in an opposing current | Korteweg–de Vries ([Korteweg and de Vries (1895)](@cite:Korteweg1895); [Whitham (1974)](@cite:Whitham1974)) |
| `:overtaking` | a tall solitary wave overtakes a small one | Korteweg–de Vries ([Hirota (2004)](@cite:Hirota2004); [Ablowitz (2011)](@cite:Ablowitz2011)) |
| `:serre_solitary` | a solitary wave | Serre–Green–Naghdi ([Serre (1953)](@cite:Serre1953a); [Su and Gardner (1969)](@cite:Su1969); [Green and Naghdi (1976)](@cite:Green1976); [Le Métayer et al. (2010)](@cite:LeMetayer2010); [Carter and Cienfuegos (2011)](@cite:Carter2011); [Dutykh et al. (2013)](@cite:Dutykh2011a); [Zoppou et al. (2017)](@cite:Zoppou2017)) |
| `:serre_cnoidal` | a periodic wave train | Serre–Green–Naghdi ([Serre (1953)](@cite:Serre1953a); [El et al. (2006)](@cite:El2006); [Carter and Cienfuegos (2011)](@cite:Carter2011)) |

Cnoidal wave profiles evaluate the quarter period by Gauss's
arithmetic–geometric mean ([Borwein and Borwein (1984)](@cite:Borwein1984), §3)
and `cn²` by its Jacobi nome Fourier series
([Whittaker and Watson (1996)](@cite:Whittaker1996), §§22.6 and 22.735). The
Serre velocity operator is inverted by preconditioned conjugate gradients
([Hestenes and Stiefel (1952)](@cite:Hestenes1952);
[Trefethen and Bau (1997)](@cite:Trefethen1997), Lecture 38).

# Example

```jldoctest
julia> using WaterWaveBenchmarks, WaveTimeSteppers

julia> length(wave(:cnoidal, 129).x)
129

julia> w = wave(:cnoidal)
BenchmarkWave :cnoidal, a periodic wave train that travels without change
  u_t + 6 u u_x + u_xxx = 0 on a period of length 3.71, with 65 points, for a duration of 5.0

julia> u = deepcopy(w.initial);

julia> evolve!(u, w.problem, w.duration; rtol = 1e-10);

julia> relative_error(u, exact_solution(w, w.duration)) < 1e-8
true
```
"""
function wave(name::Symbol; T::Type{<:AbstractFloat} = Float64, n::Union{Nothing,Integer} = nothing, largest = nothing)
    haskey(WAVES, name) || throw(ArgumentError("no wave is called :$name; the names are $(join(repr.(wave_names()), ", "))"))
    eps(T) <= eps(Float32) || throw(ArgumentError("the waves need at least single precision (got T = $T)"))
    if largest !== nothing
        name in (:turbulence, :damped_turbulence) || throw(ArgumentError("give largest only for :turbulence or :damped_turbulence"))
        return turbulence(T, something(n, 1023); damped = name === :damped_turbulence, largest)
    end
    return n === nothing ? WAVES[name](T) : WAVES[name](T, Int(n))
end

wave(name::Symbol, n::Integer; T = Float64, largest = nothing) = wave(name; n, T, largest)

"""
    wave_names()

Return a tuple of symbols naming the built-in waves accepted by [`wave`](@ref).

```jldoctest
julia> using WaterWaveBenchmarks

julia> :soliton in wave_names()
true
```
"""
wave_names() = keys(WAVES)

"""
    exact_solution(w, t)

Return the exact state of the wave `w` at time `t`, in the form of
`w.initial`. The seas, disturbed train and falling film have none, see [`reference`](@ref).

A numerical solution on `n` points differs from it by the error in time and by
that of the grid ([Roache (1997)](@cite:Roache1997), p. 123). The rounding
error of the formula grows with the phase `ωt`. Periodic cnoidal profiles rely
on the arithmetic–geometric mean ([Borwein and Borwein (1984)](@cite:Borwein1984))
and Jacobi nome series ([Whittaker and Watson (1996)](@cite:Whittaker1996)).

```jldoctest
julia> using WaterWaveBenchmarks

julia> w = wave(:soliton);

julia> exact_solution(w, 0) == w.initial
true
```
"""
function exact_solution(w::BenchmarkWave{T}, t) where {T}
    w.profile === nothing && throw(ArgumentError("no exact solution is known for :$(w.name); use reference(w)"))
    return check_state(w, coefficients(w.profile, w.x, T(t)))
end

function coefficients(profile, x, t)
    values = [profile(point..., t) for point in Iterators.product(directions(x)...)]
    transform(v) = fft(isconcretetype(eltype(v)) ? v : complex.(v)) ./ length(v)
    return eltype(values) <: Tuple ? ntuple(i -> transform(getindex.(values, i)), fieldcount(eltype(values))) : transform(values)
end

function check_state(w, u; result = false)
    if w.initial isa Tuple
        u isa Tuple && length(u) == length(w.initial) || throw(ArgumentError("return $(length(w.initial)) fields as in w.initial"))
    else
        u isa AbstractArray || throw(ArgumentError("return one array as in w.initial"))
    end
    for (a, b) in zip(u isa Tuple ? u : (u,), components(w.initial))
        a isa AbstractArray && axes(a) == map(only ∘ axes, directions(w.x)) ||
            throw(ArgumentError("return $(join(grid_size(w), " × ")) coefficients for each field, all those of fft(u) ./ length(u)"))
        all(x -> x isa Number && isfinite(x), a) || throw(ArgumentError("return only finite numbers"))
        if result && eltype(a) !== eltype(b)
            throw(ArgumentError("got $(eltype(a)), return coefficients of type $(eltype(b)) as in w.initial"))
        end
    end
    return u
end

# The Fourier transforms and the measurements of individual modes use host arrays.
on_host(a::Array) = a
on_host(a::AbstractArray) = Array(a)
on_host(u::Tuple) = map(on_host, u)

"""
    on_grid(w, u)

Return the values at the points `w.x` of the state `u`: one array, or a tuple
of arrays. They are complex for the envelope of a wave packet and real for
an elevation or a velocity.

```jldoctest
julia> using WaterWaveBenchmarks

julia> w = wave(:soliton);

julia> maximum(abs, on_grid(w, w.initial)) ≈ 1
true
```
"""
function on_grid(w::BenchmarkWave{T}, u) where {T}
    u = on_host(check_state(w, u))
    env = get(w.parameters, :envelope, nothing)
    if env === nothing
        has_imaginary(u, T) || throw(ArgumentError(
            "cannot tell whether :$(w.name) is a complex envelope or a real field from real grid values alone; " *
            "pass parameters = (; envelope = true) or parameters = (; envelope = false)"))
        env = true
    end
    values(a) = env ? bfft(a) : real.(bfft(a))
    return u isa Tuple ? map(values, u) : values(u)
end

"""
    conserved_quantities(w, u)

Return the conserved quantities of the continuous equation of `w`, by name,
evaluated on the state `u`. For a custom wave without `conserved`, return
an empty named tuple. For the linear and Serre waves, `volume` integrates total depth over one period
and `excess_volume` integrates elevation. Both are per unit width. The
Hamiltonian `energy` is the integral for unit density
([Lannes (2013)](@cite:Lannes2013), p. 5;
[Zoppou et al. (2017)](@cite:Zoppou2017), p. 75, Eq. (23)) and `mean_energy` is
its average over the period. Other quantities are period averages. For Serre,
`momentum` is the mean of `G` ([Le Métayer et al. (2010)](@cite:LeMetayer2010),
p. 2038). The finite Fourier band keeps this mean and the volume. The energy can
drift in either direction even with exact integration in time. Check it again on
a finer grid.

```jldoctest
julia> using WaterWaveBenchmarks, WaveTimeSteppers

julia> w = wave(:overtaking);

julia> u = deepcopy(w.initial);

julia> before = conserved_quantities(w, u);

julia> evolve!(u, w.problem, w.duration; rtol = 1e-8);

julia> after = conserved_quantities(w, u);

julia> isapprox(before.momentum, after.momentum; rtol = 1e-6)
true
```
"""
function conserved_quantities(w::BenchmarkWave, u)
    checked = on_host(check_state(w, u))
    return isnothing(w.conserved) ? (;) : w.conserved(checked)
end

# The points of a period of length L, zero in the middle, and the wavenumbers.
function periodic_grid(L, n)
    isodd(n) && n >= 5 || throw(ArgumentError("a wave needs an odd number of points, at least 5 (got n = $n)"))
    K = n ÷ 2
    return [L * j / n for j in -K:K], [2oftype(L, π) / L * j for j in [0:K; -K:-1]]
end

# The place within the period, zero in the middle.
centred(x, L) = x - L * round(x / L)

# ------------------------------------------------------------------------------------------------ linear waves

# The first Fourier coefficient of elevation is its mean. The Hamiltonian
# and the volumes refer to the same length L and unit transverse width.
function water_integrals(u, L, d, energy)
    mean_elevation = real(u[1][1])
    return (; excess_volume = L * mean_elevation, volume = L * (d + mean_elevation),
            energy, mean_energy = energy / L)
end

const LINEAR = "η_t = k tanh(kd) ψ, ψ_t = −g η"

function linear_wave(T, n = 17)
    d, g, a = T(2), T(981) / 100, T(1) / 10
    L = 2T(π)
    x, k = periodic_grid(L, n)
    κ, count = k[3], Evaluations()
    ω = sqrt(g * κ * tanh(κ * d))
    profile(x, t) = (a * cos(κ * x - ω * t), a * g / ω * sin(κ * x - ω * t))
    problem = linear_water_waves(k, L, d, g, zero(T), count)
    return BenchmarkWave(:linear, "a gravity wave of small amplitude",
        LINEAR, "Craik (2004), pp. 5–6, for the formula of Laplace (1776) and Poisson (1818). " *
        "Lannes (2013), (1.18) and (1.22), and Craig and Sulem (1993), §2, for the surface system. " *
        "Dean and Dalrymple (1991), p. 62, (3.42)–(3.43), with ψ = −φ at z = 0.",
        (; envelope = false, d, g, a, k = κ, ω), x, k, problem, coefficients(profile, x, zero(T)), T(10), profile,
        u -> water_integrals(u, L, d, problem.energy(u)), count)
end

# ------------------------------------------------------------------------------------------ the cubic equation

const SCHROEDINGER = "i ψ_t + ½ ψ_xx + |ψ|² ψ = 0"

function schroedinger_wave(name, description, source, L::T, n, duration, profile; parameters...) where {T}
    x, k = periodic_grid(L, n)
    count = Evaluations()
    problem = cubic_equation(k .^ 2 ./ 2, -one(T), ones(T, n), zeros(T, n), count)
    return BenchmarkWave(name, description, SCHROEDINGER, source, (; envelope = true, L, parameters...), x, k, problem,
        coefficients(profile, x, zero(T)), duration, profile, u -> action_and_momentum(k, u), count)
end
action_and_momentum(k, u) = (; action = sum(abs2, u), momentum = sum(k .* abs2.(u)))

function soliton(T, n = 511)
    a, v, L = one(T), one(T) / 2, 24T(π)     # vL is a multiple of 2π, so that the phase is periodic
    function profile(x, t)
        ξ = centred(x - v * t, L)
        return a * sech(a * ξ) * cis(v * ξ + (a^2 + v^2) * t / 2)
    end
    return schroedinger_wave(:soliton, "a solitary wave packet that travels without change",
        "Agrawal (2007), pp. 130, 132, (5.2.13), credits Zakharov and Shabat for the scattering solution.",
        L, n, T(10), profile; a, v)
end

function bound_state(T, n = 1023)
    # Scaled by exp(−4|x|), so that the hyperbolic functions stay finite.
    function profile(x, t)
        e = exp(-abs(x))
        return 4cis(t / 2) * (e + e^7 + 3cis(4t) * (e^3 + e^5)) / (1 + e^8 + 4 * (e^2 + e^6) + 6e^4 * cos(4t))
    end
    return schroedinger_wave(:bound_state, "two solitons bound together, which narrow and widen in turn",
        "Agrawal (2007), pp. 135, 172, (5.2.23), credits Satsuma and Yajima for the bound pair.",
        T(64), n, T(π) / 2, profile; periodic = false)
end

function breather(T, n = 63)
    κ = sqrt(T(2))
    profile(x, t) = (c = cos(κ * x) * sech(t) / κ; cis(t) * (c + im * tanh(t)) / (1 - c))
    return schroedinger_wave(:breather, "a periodic breather that returns to a uniform wave",
        "Akhmediev and Korneev (1986), p. 1090, (11). Akhmediev, Eleonskii and Kulagin (1987), " *
        "pp. 814, 818, trace the periodic solution to their 1985 paper.",
        2T(π) / κ, n, T(5), profile; k = κ)
end

const MMT = "i ψ_t = |∂ₓ|^½ ψ + |∂ₓ|^(−¼)(|φ|² φ), φ = |∂ₓ|^(−¼) ψ"
const DAMPED_MMT = "i ψ_t = |∂ₓ|^½ ψ − iγ(k) ψ + |∂ₓ|^(−¼)(|φ|² φ), φ = |∂ₓ|^(−¼) ψ"
const MMT_SOURCE = "Majda, McLaughlin and Tabak (1997), p. 11, (2.1), with α = 1/2 and β = 1"

mmt_equation(k::Vector{T}, γ, count) where {T} =
    cubic_equation(sqrt.(abs.(k)), one(T), [q == 0 ? zero(T) : abs(q)^(-T(1) / 4) for q in k], γ, count)

function plane_wave(T, n = 15)
    x, k = periodic_grid(2T(π), n)
    κ, A, count = k[3], T(3) / 4, Evaluations()
    ω = sqrt(κ) + A^2 / κ
    profile(x, t) = A * cis(κ * x - ω * t)
    return BenchmarkWave(:plane_wave, "a uniform wave with its nonlinear frequency", MMT,
        MMT_SOURCE * ". Cousins and Sapsis (2014), (1), for the sign. Dù and Bühler (2023), after (4), with β = −1 for the plane wave.",
        (; envelope = true, A, k = κ, ω), x, k, mmt_equation(k, zeros(T, n), count), coefficients(profile, x, zero(T)),
        T(10), profile, u -> action_and_momentum(k, u), count)
end

# Many waves with |ψ̂| = 0.35 |k|^(−0.8) on the lower two thirds of the wavenumbers, and random phases. These come from
# the recurrence s → a s + c modulo 2⁶⁴ of Press et al. (2007), Numerical Recipes, 3rd edition, p. 348, generator C1:
# they are the same on every machine and for every number type.
function turbulence(T, n = 1023; damped = false, largest = 2 * (n ÷ 2) ÷ 3)
    x, k = periodic_grid(2T(π), n)
    largest isa Integer && 2 <= largest <= n ÷ 2 + 1 ||
        throw(ArgumentError("no valid sea with n = $n and largest = $largest; use n ⩾ 7 or choose 2 ⩽ largest ⩽ $(n ÷ 2 + 1)"))
    x .= (2T(π) / n) .* (0:n-1)             # same physical phase origin on every grid
    count, initial, s = Evaluations(), zeros(Complex{T}, n), UInt64(1)
    for m in 1:largest-1, q in (m, -m)
        s = 0x369dea0f31a53f85 * s + 0x255992d382208b61
        initial[mod(q, n)+1] = T(35) / 100 * T(m)^(-T(4) / 5) * cispi(T(s >> 32) / T(2)^31)
    end
    γ = damped ? [q == 0 ? zero(T) : 1 / (20abs(q)) + (q / largest)^8 for q in k] : zeros(T, n)
    return BenchmarkWave(damped ? :damped_turbulence : :turbulence,
        "a sea of many waves with random phases" * (damped ? ", damped by drag at large scales and by viscosity at small ones" : ""),
        damped ? DAMPED_MMT : MMT,
        MMT_SOURCE, (; envelope = true, damped, largest), x, k, mmt_equation(k, γ, count), initial, T(5),
        nothing, damped ? (u -> (;)) : (u -> action_and_momentum(k, u)), count)
end
damped_turbulence(T, n = 1023) = turbulence(T, n; damped = true)

# Zakharov et al. (2001), sections 12 and 13, with the high-frequency sink
# moved from the cutoff 1024 to 255. Scale before raising to the sixteenth
# power so that neither the coefficient nor the power is lost in Float32.
function developed_sea(T, n, name, λ)
    n == 511 || throw(ArgumentError("the sink of :$name requires 511 points (got $n), use wave(:$name)"))
    x, k = periodic_grid(2T(π), n)
    x .= (2T(π) / n) .* (0:n-1)
    lines = readlines(joinpath(@__DIR__, "..", "data", "$name.txt"))
    initial = Complex{T}[complex(parse.(Float64, split(line))...) for line in lines if !startswith(line, '#')]
    edge = T((λ < 0 ? 2.1e-47 : 5.39e-48) * 1024.0^16)
    scale = one(T) / 255
    drag(q) = T(19661) / 100 / q^8 + edge * (q * scale)^16 - (6 <= q <= 9 ? one(T)/5 : zero(T))
    γ = [iszero(q) ? zero(T) : drag(abs(q)) for q in k]
    # Remove the mean from the cubic and its argument at every stage.
    w = ones(T, n)
    w[1] = 0
    count = Evaluations()
    problem = cubic_equation(sqrt.(abs.(k)), T(λ), w, γ, count)
    return BenchmarkWave(name, λ < 0 ? "a developed focusing sea" : "a developed defocusing sea",
        "i ψ_t = |∂ₓ|^½ ψ + λ |ψ|² ψ − iγ(k) ψ for k ≠ 0, with zero mean",
        "Zakharov, Guyenne, Pushkarev and Dias (2001), pp. 591–592, adapted to force both signs of k and move the sink to 255",
        (; envelope = true, damped = true, λ, edge), x, k, problem, initial, T(2), nothing, u -> (;), count)
end
focusing_sea(T, n = 511) = developed_sea(T, n, :focusing_sea, -1)
defocusing_sea(T, n = 511) = developed_sea(T, n, :defocusing_sea, 1)

# --------------------------------------------------------------------------------------------- long waves

const FILM = "u_t + u u_x + u_xx + u_xxxx = 0"

function falling_film(T, n = 193)
    L = 32T(π)
    x, k = periodic_grid(L, n)
    x .-= first(x)
    count = Evaluations()
    problem = quadratic_flux(k, k .^ 2 .- k .^ 4, one(T)/2, count)
    u = @. cos(x/16) * (1 + sin(x/16))
    return BenchmarkWave(:falling_film, "waves on a film flowing down a plane", FILM,
        "Kassam and Trefethen (2005), p. 1222, (3.3), for the initial value problem. " *
        "Saprykin, Demekhin and Kalliadasis (2005), p. 117105-1, credit Homsy for the film equation (u = 4H). " *
        "Oron, Davis and Bankoff (1997), p. 971, (6.7), cite Nepomnyashchy, Kuramoto and Tsuzuki, and Sivashinsky.",
        (; envelope = false, damped = true, L), x, k, problem, fft(u) ./ n, T(30),
        nothing, u -> (; mass = real(u[1])), count)
end

const BURGERS = "u_t + u u_x = ν u_xx"

# Apply the Cole–Hopf transformation to φ = 1 + A exp(−νκ²t) cos(κx).
# With q = A/(1 + √(1 − A²)), the initial relative Fourier tail beyond K
# is q^K. It decreases with time and is below 2·10⁻¹⁸ for K = 288.
viscous_bore(T, n = 577) = bore(T, n, zero(T))
carried_bore(T, n = 577) = bore(T, n, one(T))

function bore(T, n, U)
    ν, A, κ = one(T)/20, T(99)/100, one(T)
    x, k = periodic_grid(2T(π)/κ, n)
    count = Evaluations()
    function profile(x, t)
        b = A * exp(-ν * κ^2 * t)
        b < 1 || throw(DomainError(t, "the heat solution has zeros at this time, use t ⩾ 0"))
        s, c = sincos(κ * (x - U*t))
        return U + 2ν * κ * b * s / (1 + b*c)
    end
    name, description = iszero(U) ? (:viscous_bore, "a steep front smoothed by viscosity") :
        (:carried_bore, "a front in a unit current, testing whether evaluation counts stay bounded as the grid is refined")
    return BenchmarkWave(name, description, BURGERS,
        "Cole (1951), p. 225, traces the equation to Bateman and its turbulence model to Burgers. " *
        "Hopf (1950), pp. 203–204, (3)–(5), and Cole (1951), p. 230, (20)–(21), for the heat transformation. " *
        "See also Whitham (1974), pp. 97–98, (4.6)–(4.7).",
        (; envelope = false, damped = true, A, ν, κ, U), x, k, burgers(k, ν, count),
        coefficients(profile, x, zero(T)), T(5), profile, u -> (; mass = real(u[1])), count)
end

const KDV = "u_t + 6 u u_x + u_xxx = 0"
mass_and_momentum(u) = (; mass = real(u[1]), momentum = sum(abs2, u))

cnoidal(T, n = 65) = train(T, n, one(T))
steady_train(T, n = 65) = train(T, n, zero(T))

function train(T, n, c)
    K = quarter_period(T)
    x, k = periodic_grid(2K, n)
    count = Evaluations()
    profile(x, t) = c / 6 + cn²(x - c * t, K)[1]
    name, description = iszero(c) ? (:steady_train, "a stationary train testing the balance of dispersion and nonlinear flux") :
        (:cnoidal, "a periodic wave train that travels without change")
    return BenchmarkWave(name, description, KDV,
        "Boussinesq (1877), p. 360, (283 bis), for the equation. " *
        "Ablowitz (2011), pp. 190–191, (8.5)–(8.6), credits Korteweg and de Vries for the cnoidal waves. " *
        "Drazin and Johnson (1989), p. 28, (2.14), with u replaced by −u.",
        (; envelope = false, c, m = T(1) / 2), x, k,
        korteweg_de_vries(k, count), coefficients(profile, x, zero(T)), T(5), profile, mass_and_momentum, count)
end

function disturbed_train(T, n = 65)
    n >= 11 || throw(ArgumentError("five pairs of harmonics need at least 11 points (got $n), use wave(:disturbed_train)"))
    w = cnoidal(T, n)
    u = w.initial
    # The same physical perturbation on every grid. The first sample is at −L/2 + L/(2n).
    base = n == 65 ? u : cnoidal(T).initial
    amplitude = abs(base[2]) / 10
    shift = T(π) * (inv(T(n)) - inv(T(65)))
    for j in 1:5
        δ = (amplitude / 2^(j-1)) * cis(T(j^2))
        n == 65 || (δ *= cis(j * shift))
        u[j+1] += δ
        u[n+1-j] += conj(δ)
    end
    parameters = n == 65 ? (; w.parameters..., amplitude) : (; w.parameters..., amplitude, phase_shift = shift)
    return BenchmarkWave(:disturbed_train, "a travelling train with five disturbed harmonics", KDV,
        w.source, parameters, w.x, w.k, w.problem, u, w.duration, nothing,
        mass_and_momentum, w.evaluations)
end

function overtaking(T, n = 513)
    κ₁, κ₂, meeting = one(T), one(T) / 2, T(2)         # heights 2κ², speeds 4κ²
    shift = log((κ₁ + κ₂) / (κ₁ - κ₂))
    x, k = periodic_grid(T(80), n)
    count = Evaluations()
    # u = 2 (log τ)_xx with τ = 1 + e^l + e^r + ((κ₁ − κ₂)/(κ₁ + κ₂))² e^(l + r): twice the variance of the four slopes
    # 0, 2κ₁, 2κ₂, 2(κ₁ + κ₂) with these terms as weights, scaled so that they stay finite.
    # For |t − meeting| ⩽ 5 the fast peak is within 20 + shift/2 of
    # the centre and the slow one within 5 + shift. Both tails at ±40 are below 1e-14.
    function profile(x, t)
        s = t - meeting
        abs(s) <= 5 || throw(DomainError(t, "the tall wave comes near the end of the period; the exact solution holds for −3 ⩽ t ⩽ 7"))
        l, r = 2κ₁ * (x - 4κ₁^2 * s) + shift, 2κ₂ * (x - 4κ₂^2 * s) + shift
        m = max(l, 0) + max(r, 0)
        A, B, C, D = exp(-m), exp(l - m), exp(r - m), ((κ₁ - κ₂) / (κ₁ + κ₂))^2 * exp(l + r - m)
        return 8 * (κ₁^2 * (A * B + C * D) + κ₂^2 * (A * C + B * D) + (κ₁ + κ₂)^2 * A * D + (κ₁ - κ₂)^2 * B * C) /
               (A + B + C + D)^2
    end
    return BenchmarkWave(:overtaking, "a tall solitary wave overtakes a small one", KDV,
        "Hirota (2004), pp. 43, 49, 195, gives the two waves in (1.222)–(1.223) and cites the paper of 1971 for the bilinear form. " *
        "Ablowitz (2011), pp. 194, 198, credits Gardner, Greene, Kruskal and Miura for inverse scattering " *
        "and Lax for the operator formulation.",
        (; envelope = false, κ₁, κ₂, meeting, periodic = false), x, k, korteweg_de_vries(k, count), coefficients(profile, x, zero(T)), T(4), profile,
        mass_and_momentum, count)
end

const SERRE = "H_t + (H u)_x = 0, G_t + (u G + g H²/2 − 2 H³ u_x²/3)_x = 0, G = H u − (H³ u_x)_x/3"

# A wave that travels without change has u = c (1 − d/H), so that G = c η − c d (η_x² + H η_xx)/3.
serre_state(c, d, η, η_x, η_xx) = (η, c * η - c * d * (η_x^2 + (d + η) * η_xx) / 3)

function serre_wave(name, description, L::T, n, d, g, profile; parameters...) where {T}
    x, k = periodic_grid(L, n)
    count = Evaluations()
    problem, mean_energy = serre_equations(k, d, g, count)
    return BenchmarkWave(name, description, SERRE,
        "Serre (1953), pp. 862–864, (27)–(29) and the solitary limit. El, Grimshaw and Smyth (2006), " *
        "p. 027104-4, (9)–(10), for the periodic profile. Carter and Cienfuegos (2011), (4c), (6)–(7), " *
        "(9) and (11), for the waves and energy. Le Métayer et al. (2010), p. 2038, (10)–(13), " *
        "Dutykh et al. (2013), p. 766, (2.13)–(2.20) with β = 1/3, Zoppou et al. (2016), §2.1, p. 5, " *
        "(6)–(7), and Zoppou et al. (2017), p. 74, (12)–(13), for (H, G).",
        (; envelope = false, d, g, parameters...), x, k, problem, coefficients(profile, x, zero(T)), T(10), profile,
        u -> (; water_integrals(u, L, d, L * mean_energy(u))..., momentum = real(u[2][1])), count)
end

function serre_solitary(T, n = 341)
    d, g, a, L = one(T), one(T), T(1) / 4, T(96)
    c, κ = sqrt(g * (d + a)), sqrt(3a / (d + a)) / d
    function profile(x, t)
        ξ = κ * centred(x - c * t, L) / 2
        η = a * sech(ξ)^2
        return serre_state(c, d, η, -κ * η * tanh(ξ), κ^2 * η * (1 - 3η / 2a))
    end
    return serre_wave(:serre_solitary, "a solitary wave that travels without change", L, n, d, g, profile; a, c)
end

function serre_cnoidal(T, n = 65)
    d, g, H_w, K = one(T), one(T), T(1) / 8, quarter_period(T)
    # The total depth is h + H_w (1 + cn²), whose mean is d; H_w is the height of the wave from trough to crest.
    h = d - H_w * (1 + T(π) / 2K^2)
    P = h * (h + H_w) * (h + 2H_w)
    c, κ = sqrt(g * P) / d, sqrt(3H_w / 2P)
    function profile(x, t)
        y, y_z, y_zz = cn²(κ * (x - c * t), K)
        return serre_state(c, d, h + H_w * (1 + y) - d, H_w * κ * y_z, H_w * κ^2 * y_zz)
    end
    return serre_wave(:serre_cnoidal, "a periodic wave train that travels without change", 2K / κ, n, d, g, profile; H_w, c)
end

# The quarter period K of the elliptic functions of parameter m = ½, by the arithmetic-geometric mean.
function quarter_period(::Type{T}) where {T}
    a, b = one(T), sqrt(T(1) / 2)
    while a - b > 2eps(T)
        a, b = (a + b) / 2, sqrt(a * b)
    end
    return T(π) / (a + b)
end

# The function y = cn²(z) of parameter m = ½ and its first two derivatives. The nome is exp(−π), and
# y = π/(2K²) + (4π²/K²) Σ j qʲ/(1 − q²ʲ) cos(jπz/K) over j ⩾ 1.
function cn²(z::T, K) where {T}
    q, h = exp(-T(π)), T(π) / K
    y, y_z = h / 2K, zero(T)
    j, power = 1, q
    while j^2 * power > eps(T) / 100
        s, c = sincos(j * h * z)
        amplitude = 4h^2 * j * power / (1 - power^2)
        y += amplitude * c
        y_z -= j * h * amplitude * s
        j, power = j + 1, power * q
    end
    return y, y_z, 1 - 3y^2
end

const WAVES = (; linear = linear_wave, soliton, bound_state, breather, plane_wave, turbulence, damped_turbulence,
               viscous_bore, carried_bore, falling_film, cnoidal, steady_train, overtaking, serre_solitary, serre_cnoidal,
               focusing_sea, defocusing_sea, disturbed_train)
