# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# The library explains itself: every public name has a help text, every example runs as printed.

module ReaderTests

using Test, Aqua, Documenter, ExplicitImports, WaterWaveBenchmarks, WaterWaveTestSuite

@testset "imports name a public interface" begin
    @test isnothing(check_no_implicit_imports(WaterWaveBenchmarks))
    @test isnothing(check_all_explicit_imports_are_public(WaterWaveBenchmarks))
end

@testset "every public name has a help text" begin
    @test passed(check_help(WaterWaveBenchmarks))
    for name in names(WaterWaveBenchmarks)
        text = string(Base.Docs.doc(getfield(WaterWaveBenchmarks, name)))
        @test !occursin("No documentation found", text)
        name === :WaterWaveBenchmarks || @test occursin(string(name), text)
    end
end

@testset "examples in help, README and llms.txt run as printed" begin
    @test mktempdir() do root
        mkdir(joinpath(root, "src"))
        format = Documenter.HTML(edit_link = nothing, disable_git = true)
        Documenter.makedocs(; root, format, sitename = "WaterWaveBenchmarks", remotes = nothing,
                            doctest = :only, modules = [WaterWaveBenchmarks])
        true
    end
    include("examples.jl")
end

@testset "a wave prints for its reader" begin
    w = wave(:serre_solitary)
    @test string(w) == "BenchmarkWave :serre_solitary with 341 points of Float64"
    @test startswith(sprint(show, MIME("text/plain"), w), "BenchmarkWave :serre_solitary, a solitary wave that travels without change\n  H_t + (H u)_x = 0")
end

@testset "the introduction and examples fit on GitHub" begin
    readme = read(joinpath(@__DIR__, "..", "README.md"), String)
    @test length(split(readme)) <= 900
    for name in wave_names()
        @test occursin("`:$name`", readme)
    end
    pages = joinpath(@__DIR__, "..", "docs", "src")
    repeat_page = read(joinpath(pages, "repeat.md"), String)
    in_code = false
    for line in eachline(IOBuffer(readme * "\n" * repeat_page))
        if startswith(line, "```")
            in_code = !in_code
            continue
        end
        in_code && @test textwidth(line) <= 80
    end
    @test !in_code
    waves = read(joinpath(pages, "waves.md"), String)
    @test occursin("`G = H u − (H³ u_x)_x/3`", waves)
    @test occursin("`G = H u − (H³ u_x)_x/3`", string(Base.Docs.doc(BenchmarkWave)))
end

Aqua.test_all(WaterWaveBenchmarks)

end
