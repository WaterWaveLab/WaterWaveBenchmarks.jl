# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Also run this file with the comparison project. The test project can
# supply imports which a reader of the README does not have.
using Test

for file in ("README.md", "llms.txt")
    path = joinpath(@__DIR__, "..", file)
    blocks = collect(eachmatch(r"```julia\n(.*?)```"s, read(path, String)))
    @test !isempty(blocks)
    for block in blocks
        @test (include_string(Module(), block[1], file); true)
    end
end

for (name, page) in (("plane", "visitor"), ("period", "waves"))
    docs = joinpath(@__DIR__, "..", "docs")
    @test occursin("[$name](@example)", read(joinpath(docs, "src", "$page.md"), String))
    path = joinpath(docs, "examples", "$name.jl")
    @test all(line -> textwidth(line) <= 80, eachline(path))
    @test (include_string(Module(), read(path, String), path); true)
end
