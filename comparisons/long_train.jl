# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Run with julia --threads=1 --project=comparisons comparisons/long_train.jl.
include("methods.jl")

# Maximise the real Fourier correlation over all translations. If the first
# harmonic has amplitude A and the rest sum to B in modulus, every maximum
# has A cos(φ − centre) ⩾ A − 2B. Check strict concavity on that arc.
function best_shift(u, x)
    K = (length(x)-1) ÷ 2
    c = conj.(u) .* x
    a = c[2:K+1] .+ conj.(c[end:-1:K+2])
    A = abs(a[1])
    A > sum((2+j^2)*abs(a[j]) for j in 2:K) ||
        error("the first harmonic no longer determines a unique peak, inspect the train")
    centre = -angle(a[1])
    left, right = centre - π/2, centre + π/2
    for _ in 1:60
        φ = (left + right)/2
        slope = -sum(j * imag(a[j] * cis(j*φ)) for j in 1:K)
        if slope > 0
            left = φ
        else
            right = φ
        end
    end
    return x .* cis.([0:K; -K:-1] .* ((left + right)/2))
end

function follow(method, rtol)
    w = wave(:cnoidal, 65)
    u = copy(w.initial)
    restart = nothing
    return map(512:512:2048) do t
        before = w.evaluations[]
        run = isnothing(restart) ? evolve!(u, w.problem, t; method, rtol) :
                                   evolve!(u, w.problem, restart; until = t)
        restart = run.restart
        calls = w.evaluations[] - before
        x = exact_solution(w, t)
        shifted = best_shift(u, x)
        (; method = string(method), rtol, time = t, calls, error = relative_error(u, x),
           shape = relative_error(u, shifted), disturbance = maximum(abs, (u - shifted)[7:33]),
           harmonic = maximum(abs, u[7:33]), run.smallest, run.largest)
    end
end

# The main process follows the loosest ETD run and then LawsonDP54.
# The other processes each follow one pair at one tolerance.
function long_train()
    command = `$(Base.julia_cmd()) --startup-file=no --threads=1 --project=$(@__DIR__) $(@__FILE__)`
    workers = [@async read(`$command $i`, String) for i in 2:length(LONG_JOBS)]
    yield()  # Start the workers before the main process begins to integrate.
    first_run = follow(first(LONG_JOBS)...)
    lawson = follow(DP54, 1e-6)
    blocks = fetch.(workers)
    mkpath(RESULTS)
    open(LONG_FILE, "w") do io
        println(io, join(keys(first(first_run)), ','))
        write_rows(io, first_run)
        foreach(block -> print(io, block), blocks)
        write_rows(io, lawson)
    end
    println("Saved four slices for each of ten runs in ", LONG_FILE)
end

write_rows(io, rows) = foreach(r -> println(io, join(values(r), ',')), rows)

if abspath(PROGRAM_FILE) == @__FILE__
    if isempty(ARGS)
        long_train()
    else
        write_rows(stdout, follow(LONG_JOBS[parse(Int, only(ARGS))]...))
    end
end
