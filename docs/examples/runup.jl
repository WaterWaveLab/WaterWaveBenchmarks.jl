# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBenchmarks
beach = benchmark(:carrier_greenspan_periodic; A = 0.5, k = 1.0)
hod = evaluate(beach, 2.0, 0.5; chart = :hodograph)
phys = evaluate(beach, hod.x, hod.t; chart = :physical)
@assert abs(phys.H - hod.H) < 1e-13 && abs(phys.u - hod.u) < 1e-13
bowl = benchmark(:thacker_bowl; f = 0.0)
dam = benchmark(:stoker_dambreak; h_L = 2.0, h_R = 0.5)
println("Beach depth H = ", round(phys.H; digits = 4),
        ", J_c = ", round(phys.J_c; digits = 4))
println("Bowl volume = ", round(conserved_quantities(bowl).volume; digits = 2),
        " m^3, bore speed S = ",
        round(conserved_quantities(dam).shock_speed; digits = 4), " m/s")
