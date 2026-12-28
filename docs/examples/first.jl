# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using FFTW, WaterWaveBase, WaveTimeSteppers

struct LongWaves{E} <: AbstractWaveProblem{1,Float64}
    box::PeriodicBoxDomain{1,Float64}
    k::Vector{Float64}
    keep::BitVector
    equation::E
end

function LongWaves(box; sign = 1)
    n, L, d = box.sizes[1], box.lengths[1], box.depth
    j, c₀ = fftfreq(n, n), √(box.gravity * d)
    k, keep = j .* (2π/L), 3 .* abs.(j) .< n          # the two-thirds rule
    G = @. -im * k / (1 + (d*k)^2 / 6)
    F = @. sign * 3c₀/4d * G * keep
    equation = SemilinearProblem(DiagonalLinear(c₀ .* G)) do rate, û, t
        η = real.(bfft(keep .* û))
        rate .= F .* fft(η.^2) ./ n
    end
    LongWaves(box, collect(k), keep, equation)
end
coefficients(p, η) = p.keep .* fft(η) ./ length(η)

g, d, ρ = standard_gravity(), 2.0, fresh_water_density()
c(a) = √(g*d) * (1 + a/2d)
κ(a) = √(3a / (2d^2 * (2d + a)))
solitary(x, t; a = 0.4, x₀ = 96, L = 240) =
    a * sech(κ(a) * rem(x - x₀ - c(a)*t, L, RoundNearest))^2

L, n = 240, 385
p = LongWaves(PeriodicBoxDomain(L, n; depth = d, gravity = g, density = ρ))
x = (0:n-1) .* (L/n)
û = coefficients(p, solitary.(x, 0))
println("speed ", round(c(0.4); digits = 3), " m/s")
println("width ", round(1/κ(0.4); digits = 2), " m")
println("phase ratio ", round(phase_ratio(û, p.equation); digits = 2))
##
struct Sea <: AbstractWaveState{1,Float64}
    û::Vector{ComplexF64}
end

WaterWaveBase.domain(p::LongWaves) = p.box
WaterWaveBase.surface_elevation(::LongWaves, s::Sea) = real.(bfft(s.û))
WaterWaveBase.reverse_flow!(s::Sea, ::LongWaves) = (conj!(s.û); s)
function WaterWaveBase.evolve!(s::Sea, p::LongWaves, t)
    evolve!(s.û, p.equation, t; method = LawsonDP54(), rtol = 1e-11)
    return s
end
function WaterWaveBase.conserved_quantities(p::LongWaves, s::Sea)
    L, d, g, ρ = p.box.lengths[1], p.box.depth, p.box.gravity, p.box.density
    η = surface_elevation(p, s)
    volume = L * real(s.û[1])
    momentum = ρ*√(g/d) * L * sum(@. (1 + (d*p.k)^2 / 6) * abs2(s.û))
    energy = ρ*g * L * sum(@. η^2 + η^3/2d) / length(η)
    return (; excess_volume = volume, momentum, energy)
end
WaterWaveBase.capabilities(::LongWaves) = SolverCapabilities(
    horizontal_dimension = 1, domain_type = PeriodicBoxDomain,
    conserves_energy = true, conserves_momentum = true, time_reversible = true)

s = evolve!(Sea(copy(û)), p, 10)
gap = maximum(abs, surface_elevation(p, s) .- solitary.(x, 10))
println("largest error after ten seconds ", round(gap; sigdigits = 2), " m")
##
using WaterWaveTestSuite

a, w = 0.4, κ(0.4)
known = (excess_volume = 2a/w,
         momentum = ρ*√(g/d) * (4a^2/3w + 8a^2*d^2*w/45),
         energy = ρ*g * (4a^2/3w + 8a^3/(15d*w)))
check(p) = check_solver(T -> (p, Sea(copy(û))); times = (4, 10), known,
                        exact = (T, t) -> solitary.(x, t), atol = 1e-9,
                        budgets = (momentum = 1e-6, energy = 1e-5))
report = check(p)
println("passed: ", passed(report))
for r in report
    value = round(r.value; sigdigits = 1)
    println(rpad(r.name, 28), rpad(r.verdict, 6), value, " of ", r.bound)
end
##
for r in check(LongWaves(p.box; sign = -1))
    value = passed(r) ? "" : round(r.value; sigdigits = 3)
    println(rpad(r.name, 28), rpad(r.verdict, 6), value)
end
##
using WaterWaveBenchmarks

case = BenchmarkWave(; name = :solitary_wave, problem = p.equation, initial = û,
                     duration = 10, x, k = p.k, profile = solitary)
table = compare(case, ETDRK43(), LawsonDP54(), GeneralizedLawson(LawsonDP54(), 1);
                errors = (1e-6,), target = exact_solution(case, 10), repeats = 0)
for row in cost_at(table, 1e-6)
    println(rpad(row.method, 36), round(Int, row[3]), " calls")
end
##
L, n = 900, 1501
q = LongWaves(PeriodicBoxDomain(L, n; depth = d, gravity = g, density = ρ))
y = (0:n-1) .* (L/n)
two = solitary.(y, 0; a = 1.0, x₀ = 100, L) .+ solitary.(y, 0; a = 0.2, x₀ = 180, L)
s = evolve!(Sea(coefficients(q, two)), q, 235)
η = surface_elevation(q, s)
println("highest point ", round(maximum(η); digits = 3), " m")
println("lowest point ", round(1000minimum(η); digits = 4), " mm")
