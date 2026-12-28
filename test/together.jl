# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module Together

using Test, GenericFFT, WaterWaveBenchmarks, WaterWaveTestSuite, WaveTimeSteppers
import WaterWaveBase as W

# A reader's fixed-step integrator for the undamped MMT equation.
struct Sea{T,F} <: W.AbstractWaveProblem{1,T}
    wave::F
    steps::Int
end
Sea(w, n) = Sea{eltype(w.x),typeof(w)}(w, n)
struct State{T} <: W.AbstractWaveState{1,T}
    ψ::Vector{Complex{T}}
end
W.domain(p::Sea{T}) where T = W.PeriodicBoxDomain(2T(π), length(p.wave.x))
W.capabilities(::Sea) = W.SolverCapabilities(horizontal_dimension = 1, domain_type = W.PeriodicBoxDomain,
    surface = W.EnvelopeSurface(), time_reversible = true, conserves_energy = true, arbitrary_precision = true)
function W.evolve!(s::State, p::Sea, duration)
    evolve!(s.ψ, p.wave.problem, duration; method = LawsonRK4(), step = duration / p.steps)
    return s
end
# Conjugation in coefficient space reverses time and reflects space.
W.reverse_flow!(s::State, ::Sea) = (s.ψ .= conj.(s.ψ); s)

function W.energy(p::Sea{T}, s::State) where T
    k = abs.(p.wave.k)
    φ = [q == 0 ? zero(a) : a / sqrt(sqrt(q)) for (q,a) in zip(k,s.ψ)]
    # The quartic mean is the squared norm of the coefficients of φ².
    modes = -(length(k) ÷ 2):(length(k) ÷ 2)
    square = zeros(Complex{T}, 2length(k)-1)
    for i in modes, j in modes
        square[length(k)+i+j] += φ[mod(i,length(k))+1] * φ[mod(j,length(k))+1]
    end
    mean_energy = sum(sqrt.(k) .* abs2.(s.ψ)) + sum(abs2, square)/2
    return 2T(π) * mean_energy
end
W.conserved_quantities(p::Sea, s::State) = (; energy = W.energy(p, s))

start(w, n) = (Sea(w, n), State(deepcopy(w.initial)))
function integrate(w, n)
    p, s = start(w, n)
    return W.evolve!(s, p, w.duration).ψ
end

@testset "A plane wave of amplitude 3/4 and wavenumber 2" begin
    w = wave(:plane_wave; n = 9)
    steps = [32, 64, 128, 256]
    table = compare(w, "MMT" => integrate; settings = steps, target = exact_solution(w, w.duration))
    @test [r.evaluations for r in table] == 4 .* steps
    order = check_order(steps, [r.error for r in table], 4)
    # The phase error scales as (9/64)^5/n^4. Over half a time unit
    # 128 steps first meet the 2e-13 field budget among powers of two.
    # More rotations accumulate roundoff in the integral over 2π.
    # BigFloat needs 512 steps for the tighter 1e-16 budget.
    make(T) = start(wave(:plane_wave; T, n = 9), T === BigFloat ? 512 : 128)
    exact(T, t) = exact_solution(wave(:plane_wave; T, n = 9), t)
    A = 3/4
    report = check_solver(make; times = (1//4, 1//2), exact, observe = (_, s) -> s.ψ,
        known = (energy = 2π * (sqrt(2)*A^2 + A^4/4),), atol = T -> T === BigFloat ? big"1e-16" : 2e-13,
        extra = (; order), required = (:order, :reversal, :precision, Symbol("conservation.energy")))
    passed(report) || display(report)
    @test passed(report)

    # Also compare precisions at a common step and check the spatial mean
    # with the same absolute budget as the integral on the coarser grid.
    function solve(T)
        p, s = start(wave(:plane_wave; T, n = 9), 512)
        return W.evolve!(s, p, T(1)/2).ψ
    end
    @test passed(check_precision(solve, exact(BigFloat, big"0.5"); atol = big"1e-16"))
    p, s = start(w, 512)
    initial = W.energy(p, s) / (2π)
    W.evolve!(s, p, 1/2)
    @test passed(check_conservation(initial, W.energy(p, s) / (2π);
                                    known = sqrt(2)*A^2 + A^4/4, atol = 2e-13))
end

end
