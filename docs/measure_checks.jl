# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Repeat the comparisons of the equations and of the reference tolerances separately from the drawings.
using WaterWaveBenchmarks, WaveTimeSteppers, FFTW

function without_padding(w)
    k = w.k
    if w.name == :cnoidal
        return SemilinearProblem(w.problem.linear) do f,u,t
            f .= -3im .* k .* fft(bfft(u).^2) ./ length(u)
        end
    end
    a = [iszero(x) ? 0.0 : abs(x)^(-1/4) for x in k]
    SemilinearProblem(w.problem.linear) do f,u,t
        v = bfft(a .* u)
        f .= -im .* a .* fft(abs2.(v) .* v) ./ length(u)
    end
end

function aliasing(name, n, t, method, rtol)
    w = wave(name,n)
    u, v = copy(w.initial), copy(w.initial)
    evolve!(u,w.problem,t; method,rtol)
    evolve!(v,without_padding(w),t; method,rtol)
    relative_error(u,v)
end

function train_check()
    w = wave(:disturbed_train,257)
    r = reference(w)
    v = copy(w.initial)
    tol = 5000eps()
    evolve!(v,w.problem,w.duration; method=LawsonVerner(7),rtol=tol,atol=tol*maximum(abs,v))
    return relative_error(v,r.state), r.difference
end

sea = aliasing(:turbulence,63,1.,LawsonDP54(),1e-10)
train = aliasing(:cnoidal,11,5.,ETDRK43(),1e-11)
loose, tight = train_check()
open(joinpath(@__DIR__,"data","probes.csv"),"w") do io
    println(io,"# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
    show(io,MIME("text/csv"),Table([(;sea,train,loose,tight)]))
end
