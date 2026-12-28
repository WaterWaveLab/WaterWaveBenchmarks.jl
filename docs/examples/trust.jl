# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBenchmarks
w = wave(:soliton)
r = reference(w)
q = exact_solution(w, w.duration)
@assert relative_error(r.state,q) == r.distance_to_exact
u = on_grid(w, r.state)
@assert length(u) == length(w.x)
println("Reference diagnostics: ", keys(r))
