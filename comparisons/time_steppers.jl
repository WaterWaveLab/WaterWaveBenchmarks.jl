# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Repeat the comparison safely into a fresh folder using two worker processes:
#     nice -n 15 julia --threads=1 --project=comparisons comparisons/time_steppers.jl
# Options: --processes=N (default 2), --out=FOLDER, --replace (overwrite comparisons/results),
# --train (only the three travelling-train grids), or specific wave names.

include("methods.jl")

function save_runs(name, table; out = RESULTS)
    mkpath(out)
    open(io -> show(io, MIME("text/csv"), table), result_file(name, out), "w")
end

function fresh_folder(root = joinpath(@__DIR__, "runs"))
    mkpath(root)
    return mktempdir(root; prefix = "comparison_", cleanup = false)
end

function parse_options(args)
    processes, out, replace, train, heun, rest, worker = 2, nothing, false, false, false, false, false
    waves = Symbol[]
    for arg in args
        if startswith(arg, "--processes=")
            val = tryparse(Int, arg[13:end])
            (isnothing(val) || val < 1) &&
                throw(ArgumentError("give a positive whole number for --processes=N (got $arg)"))
            processes = val
        elseif startswith(arg, "--out=")
            dir = arg[7:end]
            isempty(dir) && throw(ArgumentError("give a non-empty folder for --out=FOLDER"))
            out = abspath(dir)
        elseif arg == "--replace"
            replace = true
        elseif arg == "--train"
            train = true
        elseif arg == "--heun"
            heun = true
        elseif arg == "--rest"
            rest = true
        elseif arg == "--worker"
            worker = true
        elseif startswith(arg, "-")
            throw(ArgumentError("unknown option $arg; use --processes=N, --out=FOLDER, --replace or --train"))
        else
            push!(waves, Symbol(arg))
        end
    end
    replace && !isnothing(out) &&
        throw(ArgumentError("give either --out=FOLDER or --replace, not both"))
    !isnothing(out) && samefile(out, RESULTS) &&
        throw(ArgumentError("use --replace to overwrite the saved tables in $RESULTS"))
    train && !isempty(waves) && throw(ArgumentError("give either --train or the names of waves, not both"))
    return (; processes, out, replace, train, heun, rest, worker, waves)
end

# Compute a common numerical target once. Save the two reference checks
# on each row so a subset of the file can still be interpreted on its own.
budget(name, n) = name == :disturbed_train || (name == :cnoidal && !isnothing(n)) ? 5_000_000 : 200_000

function trials(name, keep; n = nothing)
    w = wave(name; n)
    return trials(w, reference(w), filter(keep, methods_for(w)), budget(name, n))
end

function trials(w, r, methods, max_evaluations)
    tables = Table[]
    for method in methods
        push!(tables, compare(w, method; target = r.state, repeats = 0, max_evaluations))
    end
    rows = Table([(; row..., difference = r.difference, distance_to_exact = something(r.distance_to_exact, missing))
                  for row in vcat(tables...)])
    return rows
end

function sweep(name; out = RESULTS)
    rows = trials(name, m -> true)
    save_runs(name, rows; out)
    if name == :carried_bore
        fine = trials(name, m -> m in (DP54, GeneralizedLawson(), DingKang43(), EXPONENTIAL_PAIRS...); n = 1153)
        save_runs(:carried_bore_1153, fine; out)
    elseif name == :disturbed_train
        for n in Base.tail(TRAIN_GRIDS)
            fine = trials(name, m -> m in DISTURBED_METHODS; n)
            save_runs("$(name)_$n", fine; out)
        end
    end
    println(name, " on ", first(rows).points, " points. The two integrations differ by ", first(rows).difference)
    flush(stdout)
end

# Refine just the travelling train. The known solution lets us test all
# three grids against the same physical wave without a reference integrator.
function train_trials(n, methods = TRAIN_METHODS)
    w = wave(:cnoidal, n)
    return compare(w, methods...; target = exact_solution(w, w.duration),
                   errors = (1e-6,), max_evaluations = budget(:cnoidal, n), repeats = 0)
end

function refine_train(n; out = RESULTS)
    table = train_trials(n)
    # Neither of the two numerical reference diagnostics applies here.
    save_runs("cnoidal_$n", Table([(; r..., difference = missing, distance_to_exact = missing) for r in table]); out)
    println("Cnoidal train on ", n, " points")
    flush(stdout)
end

# Use exactly the neighbours chosen from the error sweep, even if the
# faster setting turns out to have the smaller error.
# The refinement files use the same settings as the corresponding sweeps.
# Only the extra travelling train runs use an exact target.
function time_wave(name, methods = nothing; n = nothing, out = RESULTS)
    w = wave(name; n)
    train = name == :cnoidal && !isnothing(n)
    target = train ? exact_solution(w, w.duration) : reference(w).state
    file = isnothing(n) ? name : "$(name)_$n"
    rows = read_runs(name, result_file(file, out); n)
    times = Dict{Int,Float64}()
    id = WaterWaveBenchmarks.identity_of(w, target, true)
    all(k -> first(rows)[k] == id[k], keys(id)) || error("reference changed for $name, repeat the sweep")
    for method in something(methods, methods_for(w))
        ids = findall(r -> r.method == string(method), rows)
        i, j = WaterWaveBenchmarks.bracket(view(rows, ids), 1e-6)
        isnothing(j) && continue
        work = deepcopy(w)
        for k in (j, i)
            isnothing(k) && continue
            r = rows[ids[k]]
            isempty(r.failure) || continue
            trial = WaterWaveBenchmarks.measure(work, r.method, WaterWaveBenchmarks.solver(method),
                r.setting, target, w, 2, budget(name, n))
            (trial.error, trial.evaluations) == (r.error, r.evaluations) ||
                error("repeats disagree on $name for $method at $(r.setting), check the solver and regenerate")
            times[ids[k]] = trial.seconds
        end
    end
    save_runs(file, Table([(; r..., seconds = get(times, i, r.seconds)) for (i,r) in pairs(rows)]); out)
    println("Timed ", length(times), " settings on ", file)
    flush(stdout)
end

function read_csv_rows(file)
    data = readdlm(file, ','; skipstart = 1)
    return Dict((String(c[2]), string(c[3])) => (Int(c[5]), Float64(c[4]), String(c[7])) for c in eachrow(data))
end

function compare_with_saved(out, saved_dir = RESULTS; io::IO = stdout)
    files = sort(filter(f -> startswith(basename(f), "time_steppers_") && endswith(f, ".csv"), readdir(out; join = true)))
    compared, rows, eval_diffs, max_eval_diff, err_diffs, max_err_rel, fail_diffs, missing_rows, extra_rows =
        0, 0, 0, 0, 0, 0.0, 0, 0, 0
    for file in files
        saved_file = joinpath(saved_dir, basename(file))
        isfile(saved_file) || continue
        compared += 1
        got, saved = read_csv_rows(file), read_csv_rows(saved_file)
        common = intersect(keys(saved), keys(got))
        miss_n, extra_n = length(setdiff(keys(saved), keys(got))), length(setdiff(keys(got), keys(saved)))
        missing_rows += miss_n
        extra_rows += extra_n
        rows += length(common)
        f_eval, f_err, f_fail = 0, 0, 0
        for k in common
            (se, sr, sf), (ge, gr, gf) = saved[k], got[k]
            if se != ge
                f_eval += 1
                max_eval_diff = max(max_eval_diff, abs(se - ge))
            end
            if sf != gf
                f_fail += 1
            end
            if !(isnan(sr) && isnan(gr)) && sr != gr
                f_err += 1
                max_err_rel = max(max_err_rel, abs(sr - gr) / max(abs(sr), 1e-300))
            end
        end
        eval_diffs += f_eval
        err_diffs += f_err
        fail_diffs += f_fail
        if f_eval > 0 || f_err > 0 || f_fail > 0 || miss_n > 0 || extra_n > 0
            println(io, "  ", basename(file), ": ", f_eval, " evaluation diffs, ", f_err,
                    " error diffs, ", f_fail, " failure diffs, ", miss_n, " missing, ", extra_n, " extra")
        end
    end
    println(io, "Saved results written to ", out)
    println(io, "Compared ", compared, " files (", rows, " rows) against saved tables: ",
            eval_diffs, " evaluation differences (max ", max_eval_diff, "), ",
            err_diffs, " error differences (max relative ", round(max_err_rel; sigdigits = 3), "), ",
            fail_diffs, " failure differences, ", missing_rows, " missing rows, ", extra_rows, " extra rows.")
    flush(io)
    return (; files = compared, rows, eval_diffs, max_eval_diff, err_diffs, max_err_rel, fail_diffs, missing_rows, extra_rows)
end

function compare_all(; processes::Int = 2, out::AbstractString = fresh_folder(), replace::Bool = false)
    mkpath(out)
    target_flag = replace ? "--replace" : "--out=$out"
    other_waves = filter(!=(:serre_solitary), ALL_WAVES)
    if processes == 1
        foreach(n -> refine_train(n; out), TRAIN_GRIDS)
        foreach(w -> sweep(w; out), ALL_WAVES)
    else
        command = `$(Base.julia_cmd()) --startup-file=no --threads=1 --project=$(@__DIR__) $(@__FILE__)`
        worker_cmd(args) = addenv(`nice -n 15 $command --worker $target_flag $args`,
            "JULIA_NUM_THREADS" => "1", "OMP_NUM_THREADS" => "1", "OPENBLAS_NUM_THREADS" => "1")
        mktempdir(out) do dir
            heun_file, rest_file = joinpath(dir, "heun.csv"), joinpath(dir, "rest.csv")
            queue = Channel{Tuple{Vector{String},Union{Nothing,String}}}(Inf)
            put!(queue, (["--heun"], heun_file))
            put!(queue, (["--rest"], rest_file))
            put!(queue, (["--train"], nothing))
            for w in other_waves
                put!(queue, ([string(w)], nothing))
            end
            close(queue)
            @sync for _ in 1:processes
                @async for (args, outfile) in queue
                    cmd = worker_cmd(args)
                    isnothing(outfile) ? run(cmd) : run(pipeline(cmd, stdout = outfile))
                end
            end
            heun = read_runs(:serre_solitary, heun_file)
            rest = read_runs(:serre_solitary, rest_file)
            save_runs(:serre_solitary, vcat(rest, heun); out)
        end
    end
    println("All sweeps finished. Timing one solver at a time.")
    foreach(w -> time_wave(w; out), ALL_WAVES)
    time_wave(:carried_bore, (EXPONENTIAL_PAIRS..., DingKang43()); n = 1153, out)
    for n in TRAIN_GRIDS
        time_wave(:cnoidal, (EXPONENTIAL_PAIRS..., DingKang43()); n, out)
        n == first(TRAIN_GRIDS) || time_wave(:disturbed_train, (EXPONENTIAL_PAIRS..., DingKang43()); n, out)
    end
    if replace
        include("summary.jl")
    else
        compare_with_saved(out)
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    opts = parse_options(ARGS)
    if opts.heun
        show(stdout, MIME("text/csv"), trials(:serre_solitary, m -> m isa ETDHeun21))
    elseif opts.rest
        show(stdout, MIME("text/csv"), trials(:serre_solitary, m -> !(m isa ETDHeun21)))
    else
        out = opts.replace ? RESULTS : @something(opts.out, fresh_folder())
        if opts.train
            foreach(n -> refine_train(n; out), TRAIN_GRIDS)
            opts.replace || opts.worker || compare_with_saved(out)
        elseif isempty(opts.waves)
            compare_all(; processes = opts.processes, out, replace = opts.replace)
        else
            foreach(w -> sweep(w; out), opts.waves)
            opts.replace || opts.worker || compare_with_saved(out)
        end
    end
end
