# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Save the two solitary waves of the first solver before and after one overtakes the other.
include("examples/first.jl")
open(joinpath(@__DIR__, "data", "overtaking.csv"), "w") do io
    println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
    println(io, "x,start,finish")
    for row in zip(y, two, η)
        println(io, join(round.(row; digits = 9), ","))
    end
end
