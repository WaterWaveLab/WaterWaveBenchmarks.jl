# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBenchmarks
rock = benchmark(:v_basin_rocking)
sym = benchmark(:v_basin_symmetric)
q_rock = conserved_quantities(rock)
q_sym = conserved_quantities(sym)
s_wall = evaluate(sym, 0.5, -0.5, 0.4)
@assert abs(s_wall.u - s_wall.w) < 1e-14
println("Rocking ω = ", round(q_rock.frequency; digits = 4), " rad/s")
println("Symmetric ω = ", round(q_sym.frequency; digits = 4),
        " rad/s, node x = ", round(q_sym.node_x; digits = 4), " m")
