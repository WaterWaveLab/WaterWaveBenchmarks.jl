# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Generic-precision normalized Bessel eigenfunctions
#   calJ(ν, z) = ₀F₁(; ν + 1; −z²/4) = 2^ν Γ(ν + 1) z^(−ν) J_ν(z)
# for any real order ν > −1, any real argument z and any AbstractFloat precision T.
#
# For ν ⩾ 0 and |z| ⩽ 2 the alternating hypergeometric power series has strictly positive
# sum (bounded below by J_0(2) ≈ 0.224) and suffers no cancellation; for −1 < ν < 0 the
# series still converges rapidly (for instance calJ(−1/2, z) = cos(z)) and can cross zero.
# For |z| > 2 we start at ν + m with m = ceil(Int, z² / 2), where the ratio of successive
# terms is at most 1/2, evaluate two consecutive orders by the non-cancelling series and
# recur downwards using
#   calJ(n − 1, z) = calJ(n, z) − (z² / (4 n (n + 1))) calJ(n + 1, z),
# which is stable in the downward direction (Miller's algorithm for Bessel functions).

function calJ_series(ν::T, z::T) where {T<:AbstractFloat}
    q = -(z * z) / 4
    term = one(T)
    s = term
    tol = eps(T) / 16
    k = 1
    while true
        term = term * q / (k * (ν + k))
        s_new = s + term
        abs(term) <= tol * abs(s_new) && return s_new
        s = s_new
        k += 1
    end
end

"""
    calJ(ν, z)

Evaluate the normalized Bessel eigenfunction
`calJ(ν, z) = ₀F₁(; ν + 1; −z²/4) = 2^ν Γ(ν + 1) z^(−ν) J_ν(z)` in generic
floating-point precision for real order `ν > −1` and real argument `z`, used in
the sloping-beach and power-law bay run-up solutions of
[Carrier and Greenspan (1958)](@cite:Carrier1958) and
[Rybkin et al. (2014)](@cite:Rybkin2014). Uses the direct hypergeometric series
for `|z| ⩽ 2` and Miller's stable downward recurrence for `|z| > 2`
([Press et al. (2007)](@cite:Press2007), §5.4.1, pp. 220 to 221).
"""
function calJ(ν::T, z::T) where {T<:AbstractFloat}
    ν > -one(T) || throw(DomainError(ν, "order ν must satisfy ν > −1"))
    isfinite(z) || throw(DomainError(z, "argument z must be finite"))
    az = abs(z)
    iszero(az) && return one(T)
    az <= 2 && return calJ_series(ν, az)
    m = max(1, ceil(Int, Float64(az)^2 / 2))
    c_next = calJ_series(ν + m + 1, az)
    c_curr = calJ_series(ν + m, az)
    z2_4 = (az * az) / 4
    for j in m:-1:1
        n = ν + j
        c_prev = c_curr - (z2_4 / (n * (n + 1))) * c_next
        c_next = c_curr
        c_curr = c_prev
    end
    return c_curr
end

"""
    calJ_triple(ν, z)

Evaluate `(calJ(ν, z), calJ(ν + 1, z), calJ(ν + 2, z))` in a single downward
Miller recurrence sweep ([Press et al. (2007)](@cite:Press2007), §5.4.1,
pp. 220 to 221) for the potential and velocity derivatives in
[Carrier and Greenspan (1958)](@cite:Carrier1958) and
[Rybkin et al. (2014)](@cite:Rybkin2014).
"""
function calJ_triple(ν::T, z::T) where {T<:AbstractFloat}
    ν > -one(T) || throw(DomainError(ν, "order ν must satisfy ν > −1"))
    isfinite(z) || throw(DomainError(z, "argument z must be finite"))
    az = abs(z)
    iszero(az) && return (one(T), one(T), one(T))
    if az <= 2
        return (calJ_series(ν, az), calJ_series(ν + 1, az), calJ_series(ν + 2, az))
    end
    m = max(2, ceil(Int, Float64(az)^2 / 2))
    c_next = calJ_series(ν + m + 1, az)
    c_curr = calJ_series(ν + m, az)
    z2_4 = (az * az) / 4
    c2 = c_curr
    c1 = zero(T)
    for j in m:-1:1
        n = ν + j
        c_prev = c_curr - (z2_4 / (n * (n + 1))) * c_next
        c_next = c_curr
        c_curr = c_prev
        if j == 3
            c2 = c_curr
        elseif j == 2
            c1 = c_curr
        end
    end
    return (c_curr, c1, c2)
end

"""
    gauss_legendre(T, N)

Compute the `N`-point Gauss–Legendre nodes and weights on `[−1, 1]` in generic
floating-point precision `T` by Newton iteration on the Legendre polynomial
recurrence ([Press et al. (2007)](@cite:Press2007), §4.6.1, pp. 183 to 184,
Eqs. (4.6.10) and (4.6.16)).
"""
function gauss_legendre(::Type{T}, N::Int) where {T<:AbstractFloat}
    m = (N + 1) ÷ 2
    nodes = Vector{T}(undef, N)
    weights = Vector{T}(undef, N)
    πT = T(π)
    tol = 8 * eps(T)
    for i in 1:m
        x = cos(πT * (T(i) - T(1) / 4) / (T(N) + T(1) / 2))
        p_prev = zero(T)
        p_curr = zero(T)
        dp = zero(T)
        for _ in 1:64
            p_prev = zero(T)
            p_curr = one(T)
            for k in 1:N
                p_next = ((2k - 1) * x * p_curr - (k - 1) * p_prev) / k
                p_prev = p_curr
                p_curr = p_next
            end
            dp = N * (x * p_curr - p_prev) / (x * x - one(T))
            dx = p_curr / dp
            x -= dx
            abs(dx) <= tol && break
        end
        w = 2 / ((one(T) - x * x) * dp * dp)
        nodes[i] = -x
        nodes[N + 1 - i] = x
        weights[i] = w
        weights[N + 1 - i] = w
    end
    return nodes, weights
end
