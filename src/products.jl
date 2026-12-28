# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Products of waves without aliasing. A wave has 2K + 1 Fourier coefficients, in the order of `fft`, and
# a product of p waves has wavenumbers up to pK. On m points a wavenumber q is seen as q ± m, so that
# the wavenumbers up to K of the product are exact as soon as m > (p + 1)K.

struct FineGrid{V,F,B}
    values::V
    modes::Int
    forward::F
    backward::B
end

function FineGrid(::Type{T}, modes, factors) where {T}
    values = zeros(Complex{T}, nextpow(2, (factors + 1) * (modes ÷ 2) + 1))
    return FineGrid(values, modes, plan_fft!(values), plan_bfft!(values))
end

# The place on the fine grid of the coefficient j of a wave.
place(grid, j) = j <= grid.modes ÷ 2 + 1 ? j : j + length(grid.values) - grid.modes

# The values on the fine grid of the wave whose coefficients are c(1), c(2), …
function to_grid!(c, grid::FineGrid)
    v = grid.values
    fill!(v, 0)
    for j in 1:grid.modes
        v[place(grid, j)] = c(j)
    end
    mul!(v, grid.backward, v)
    return v
end

# Call f(j, c) for each coefficient c of the values on the fine grid.
function from_grid!(f, grid::FineGrid)
    v = grid.values
    mul!(v, grid.forward, v)
    for j in 1:grid.modes
        f(j, v[place(grid, j)] / length(v))
    end
    return nothing
end

# A copied solver needs its own plans for its own work arrays.
function Base.deepcopy_internal(grid::FineGrid, copies::IdDict)
    v = Base.deepcopy_internal(grid.values, copies)
    return FineGrid(v, grid.modes, plan_fft!(v), plan_bfft!(v))
end
