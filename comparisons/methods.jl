# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Keep refinement grids outside FAMILIES so each wave has just one vote.
using WaterWaveBenchmarks, WaveTimeSteppers

const DP54, V8 = LawsonDP54(), LawsonVerner(8)
const EXPONENTIAL_PAIRS = (ETDRK43(), Krogstad43())
const TRAIN_METHODS = (EXPONENTIAL_PAIRS..., DP54, LawsonRK43(), DingKang43())
const DISTURBED_METHODS = (TRAIN_METHODS..., GeneralizedLawson(DP54, 1))
const TRAIN_GRIDS = (65, 129, 257)

# The stages of some methods go back in time, where a damped wave grows: they are left out for a damped wave.
const ANY_WAVE = (LawsonBS32(), LawsonRK43(), DP54, LawsonTsit54(), LawsonVerner(6), ETDHeun21(), Krogstad43(), ETDRK43(), DingKang43(),
    ModifiedLawson(DP54, 0), ModifiedLawson(DP54, 1), ModifiedLawson(DP54, 2), GeneralizedLawson(DP54, 1), GeneralizedLawson(),
    OptimizedLawson(DP54), LawsonRK4(), LawsonAdamsBashforth(3), LawsonAdamsBashforth(4), ETDRK4(), Krogstad4(), HochbruckOstermann4(),
    ClassicalRK4(), equal_steps(DP54))
const UNDAMPED_WAVE = (LawsonCashKarp54(), LawsonVerner(7), V8, LawsonVerner(9), ModifiedLawson(V8, 1), GeneralizedLawson(V8, 1),
    OptimizedLawson(V8), Relaxation(DP54), equal_steps(V8))

# The optimised frame serves one complex field. The energy of the Serre equations holds to the accuracy of
# the grid only, so that it cannot be imposed.
serves(solver, w) = true
serves(::OptimizedLawson, w) = w.problem.linear isa DiagonalLinear
serves(::Relaxation, w) = w.problem.energy !== nothing

const FAMILIES = ((:soliton, :bound_state, :breather), (:turbulence, :damped_turbulence, :focusing_sea, :defocusing_sea),
                  (:cnoidal, :disturbed_train, :steady_train, :overtaking), (:serre_solitary, :serre_cnoidal), (:viscous_bore, :carried_bore, :falling_film))
const FAMILY_NAMES = ("Schrödinger packets", "Random seas", "Korteweg–de Vries", "Serre", "Viscous fronts and falling film")
const ALL_WAVES = collect(Iterators.flatten(FAMILIES))
const METHODS = (ANY_WAVE..., UNDAMPED_WAVE...)
const RESULTS = joinpath(@__DIR__, "results")
const TRAIN_TOLERANCES = (1e-4, 1e-5, 1e-6)
const LONG_FILE = joinpath(RESULTS, "long_train.csv")
const LONG_JOBS = [(m, tol) for m in (EXPONENTIAL_PAIRS..., DingKang43()) for tol in TRAIN_TOLERANCES]
result_file(name, dir = RESULTS) = joinpath(dir, "time_steppers_$name.csv")
methods_for(w) = filter(s -> serves(s, w), get(w.parameters, :damped, false) ? ANY_WAVE : METHODS)

using DelimitedFiles: readdlm
const GOALS = (1e-3, 1e-6, 1e-9)

# Read the CSV written by save_runs. The first seven columns describe
# a trial. The rest identify the wave, target and reference checks.
# A missing file permits a partial report, a mixed grid would corrupt it.
function read_runs(name, file = result_file(name); n = nothing)
    isfile(file) && filesize(file) > 0 || return nothing
    data = readdlm(file, ','; skipstart = 1)
    isempty(data) && return nothing
    size(data, 2) == 14 && all(j -> allequal(data[:,j]), 9:14) && all(==(string(name)), data[:,1]) && all(==(length(wave(name; n).x)), data[:,8]) ||
        error("regenerate $file with time_steppers.jl")
    return Table([(; wave = name, method = String(c[2]), setting = c[3], error = Float64(c[4]),
                    evaluations = Int(c[5]), seconds = c[6] == "" ? missing : Float64(c[6]), failure = String(c[7]),
                    points = Int(c[8]), reference = String(c[9]), precision = String(c[10]),
                    parameters = String(c[11]), automatic = parse(Bool, string(c[12])),
                    difference = c[13], distance_to_exact = c[14] == "" ? missing : c[14]) for c in eachrow(data)])
end
