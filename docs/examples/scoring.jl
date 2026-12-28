# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBenchmarks
score_input = Table([
    (case = :basin, method = "Spec", error = 1e-6, cost = 5.0),
    (case = :basin, method = "SolverA", error = 1e-6, cost = 10.0),
    (case = :basin, method = "SolverB", error = 1e-6, cost = 20.0),
    (case = :beach, method = "SolverA", error = 1e-6, cost = 30.0),
    (case = :beach, method = "SolverB", error = 1e-6, cost = 10.0),
])
scored = score_methods(score_input, 1e-6;
    families = ["Basins" => [:basin], "Coasts" => [:beach]],
    cost = :cost, candidates = ["SolverA", "SolverB"])
loo_res = leave_one_out(score_input, 1e-6;
    families = ["Basins" => [:basin], "Coasts" => [:beach]],
    cost = :cost, candidates = ["SolverA", "SolverB"])
atlas_dam = reference_atlas(:stoker_dambreak;
    points = [0, 2], times = [1], digits = 50, fields = (:H, :u, :region))
println("Leader: ", scored.leader, ", leave-one-out leaders: ",
        join([r.leader for r in loo_res], ", "))
println("50-digit plateau depth H(2, 1) = ", atlas_dam[2].H[1:24], "...")
