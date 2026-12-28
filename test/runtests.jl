# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Follow the README to install the libraries and run all checks.
# To run two groups, replace `Pkg.test()` with `Pkg.test(test_args = ["solutions", "tables"])`.

using Test

const GROUPS = ["solutions", "methods", "equations", "analytical", "tables", "solvers", "together", "guide", "readers"]
const chosen = isempty(ARGS) ? GROUPS : ARGS
issubset(chosen, GROUPS) || error("the groups of checks are $(join(GROUPS, ", ")) (got $(join(ARGS, ", ")))")

@testset "WaterWaveBenchmarks" begin
    for group in chosen
        @testset "$group" begin
            include("$group.jl")
        end
    end
end
