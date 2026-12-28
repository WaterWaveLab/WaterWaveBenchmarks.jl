# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBenchmarks, WaveTimeSteppers
function midpoint(w, n)
    p, h = w.problem, w.duration / n
    u = copy(w.initial)
    f, v = similar(u), similar(u)
    half = exp.(only(p.linear.rates) .* (h/2))
    for j in 0:n-1
        p.nonlinear!(f, u, j*h)
        @. v = half * (u + h*f/2)
        p.nonlinear!(f, v, j*h+h/2)
        @. u = half * (half*u + h*f)
    end
    u
end
w = wave(:soliton)
r = reference(w)
t = compare(w, "midpoint" => midpoint, equal_steps(LawsonRK4());
            target=r.state, settings=[128,256,512,1024,2048], repeats=0)
@assert all(row -> isempty(row.failure), t)
@assert all(row -> row.evaluations == 2 * row.setting, t[1:5])
p = cost_at(t, 1e-3)
@assert all(row -> !ismissing(row[3]), p)
println("Both solvers have a price at the requested error.")
