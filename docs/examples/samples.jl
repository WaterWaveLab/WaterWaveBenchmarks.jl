# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using WaterWaveBenchmarks, WaveTimeSteppers, FFTW
function mine(w, n)
    m, h = length(w.x), w.duration / n
    u = m .* real.(ifft(w.initial))     # samples on the grid w.x
    k = w.k[1:m÷2+1]
    E = cis.(k.^3 .* (h/2))
    function rate(v)
        w.evaluations[] += 1
        -3im .* k .* rfft(irfft(v, m).^2)
    end
    v = rfft(u)
    for _ in 1:n
        a = h .* rate(v)
        b = h .* rate(E .* (v .+ a./2))
        c = h .* rate(E .* v .+ b./2)
        d = h .* rate(E.^2 .* v .+ E .* c)
        v = E.^2 .* v .+ (E.^2 .* a .+ 2 .* E .* (b .+ c) .+ d) ./ 6
    end
    fft(irfft(v, m)) ./ m               # coefficients again
end
w = wave(:overtaking)
target = exact_solution(w, w.duration)
steps = [500, 1000, 2000, 4000]
t = [compare(w, "mine" => mine; settings=steps, target, repeats=0);
     compare(w, ETDRK43(), LawsonDP54(); target, repeats=0)]
for row in cost_at(t, 1e-6)
    println(rpad(row.method, 14), round(Int, row[3]), " calls")
end
