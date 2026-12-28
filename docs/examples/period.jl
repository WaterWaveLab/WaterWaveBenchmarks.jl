# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBenchmarks
w = wave(:linear)
q = conserved_quantities(w, w.initial)
L = 2π / w.k[2]
@assert q.volume ≈ L * w.parameters.d + q.excess_volume
@assert q.mean_energy ≈ w.parameters.g * w.parameters.a^2 / 2
@assert q.energy ≈ L * q.mean_energy
println("Mean energy ", q.mean_energy)
