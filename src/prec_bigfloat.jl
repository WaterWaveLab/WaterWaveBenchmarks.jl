# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#
# Thread-safe fixed-precision MPFR float used by reference_atlas on Julia 1.10,
# where Base.setprecision(BigFloat, bits) mutates a process-wide default.
# Every operation allocates its output with explicit precision P and calls MPFR
# directly without reading or changing Base.MPFR.DEFAULT_PRECISION.

const MPFR_RNDN = Base.MPFR.MPFRRoundingMode(0)

struct FixedBigFloat{P} <: AbstractFloat
    val::BigFloat
    FixedBigFloat{P}(val::BigFloat, ::Val{:raw}) where {P} = new{P}(val)
end

@inline _wrap(::Val{P}, z::BigFloat) where {P} = FixedBigFloat{P}(z, Val(:raw))
@inline _new_bf(::Val{P}) where {P} = BigFloat(; precision = P)

function FixedBigFloat{P}(x::FixedBigFloat{P}) where {P}
    return x
end
function FixedBigFloat{P}(x::FixedBigFloat) where {P}
    return FixedBigFloat{P}(x.val)
end
function FixedBigFloat{P}(x::BigFloat) where {P}
    z = _new_bf(Val(P))
    ccall((:mpfr_set, Base.MPFR.libmpfr), Int32,
          (Ref{BigFloat}, Ref{BigFloat}, Base.MPFR.MPFRRoundingMode), z, x, MPFR_RNDN)
    return _wrap(Val(P), z)
end
function FixedBigFloat{P}(x::Float64) where {P}
    z = _new_bf(Val(P))
    ccall((:mpfr_set_d, Base.MPFR.libmpfr), Int32,
          (Ref{BigFloat}, Float64, Base.MPFR.MPFRRoundingMode), z, x, MPFR_RNDN)
    return _wrap(Val(P), z)
end
FixedBigFloat{P}(x::Union{Float16,Float32}) where {P} = FixedBigFloat{P}(Float64(x))
function FixedBigFloat{P}(x::Integer) where {P}
    z = _new_bf(Val(P))
    if typemin(Clong) <= x <= typemax(Clong)
        ccall((:mpfr_set_si, Base.MPFR.libmpfr), Int32,
              (Ref{BigFloat}, Clong, Base.MPFR.MPFRRoundingMode), z, Clong(x), MPFR_RNDN)
    else
        ccall((:mpfr_set_z, Base.MPFR.libmpfr), Int32,
              (Ref{BigFloat}, Ref{BigInt}, Base.MPFR.MPFRRoundingMode), z, Ref(BigInt(x)), MPFR_RNDN)
    end
    return _wrap(Val(P), z)
end
FixedBigFloat{P}(x::Rational{S}) where {S,P} = FixedBigFloat{P}(numerator(x)) / FixedBigFloat{P}(denominator(x))
function FixedBigFloat{P}(::Irrational{:π}) where {P}
    z = _new_bf(Val(P))
    ccall((:mpfr_const_pi, Base.MPFR.libmpfr), Int32,
          (Ref{BigFloat}, Base.MPFR.MPFRRoundingMode), z, MPFR_RNDN)
    return _wrap(Val(P), z)
end
FixedBigFloat{P}(x::Real) where {P} = FixedBigFloat{P}(Float64(x))

Base.convert(::Type{FixedBigFloat{P}}, x::FixedBigFloat{P}) where {P} = x
Base.convert(::Type{FixedBigFloat{P}}, x::Real) where {P} = FixedBigFloat{P}(x)
Base.promote_rule(::Type{FixedBigFloat{P}}, ::Type{<:Real}) where {P} = FixedBigFloat{P}
Base.promote_rule(::Type{FixedBigFloat{P}}, ::Type{BigFloat}) where {P} = FixedBigFloat{P}
Base.float(::Type{FixedBigFloat{P}}) where {P} = FixedBigFloat{P}
Base.AbstractFloat(x::FixedBigFloat) = x
Base.Float64(x::FixedBigFloat) = Float64(x.val)
Base.Float32(x::FixedBigFloat) = Float32(x.val)
Base.BigFloat(x::FixedBigFloat) = x.val

Base.precision(::Type{FixedBigFloat{P}}) where {P} = P
Base.precision(::FixedBigFloat{P}) where {P} = P
Base.zero(::Type{FixedBigFloat{P}}) where {P} = FixedBigFloat{P}(0)
Base.one(::Type{FixedBigFloat{P}}) where {P} = FixedBigFloat{P}(1)
Base.eps(::Type{FixedBigFloat{P}}) where {P} = ldexp(FixedBigFloat{P}(1), 1 - P)
Base.eps(x::FixedBigFloat{P}) where {P} = eps(FixedBigFloat{P}) * max(one(FixedBigFloat{P}), abs(x))
Base.floatmax(::Type{FixedBigFloat{P}}) where {P} = FixedBigFloat{P}(floatmax(BigFloat))
Base.floatmin(::Type{FixedBigFloat{P}}) where {P} = FixedBigFloat{P}(floatmin(BigFloat))

Base.isfinite(x::FixedBigFloat) = isfinite(x.val)
Base.isnan(x::FixedBigFloat) = isnan(x.val)
Base.isinf(x::FixedBigFloat) = isinf(x.val)
Base.iszero(x::FixedBigFloat) = iszero(x.val)
Base.signbit(x::FixedBigFloat) = signbit(x.val)
Base.isinteger(x::FixedBigFloat) = isinteger(x.val)
Base.isequal(x::FixedBigFloat, y::FixedBigFloat) = isequal(x.val, y.val)
Base.hash(x::FixedBigFloat, h::UInt) = hash(x.val, h)
Base.:(==)(x::FixedBigFloat{P}, y::FixedBigFloat{P}) where {P} = x.val == y.val
Base.:(<)(x::FixedBigFloat{P}, y::FixedBigFloat{P}) where {P} = x.val < y.val
Base.:(<=)(x::FixedBigFloat{P}, y::FixedBigFloat{P}) where {P} = x.val <= y.val
Base.show(io::IO, x::FixedBigFloat) = show(io, x.val)

for (op, sym) in ((:+, :mpfr_add), (:-, :mpfr_sub), (:*, :mpfr_mul), (:/, :mpfr_div),
                  (:^, :mpfr_pow), (:hypot, :mpfr_hypot))
    @eval function Base.$op(x::FixedBigFloat{P}, y::FixedBigFloat{P}) where {P}
        z = _new_bf(Val(P))
        ccall(($(QuoteNode(sym)), Base.MPFR.libmpfr), Int32,
              (Ref{BigFloat}, Ref{BigFloat}, Ref{BigFloat}, Base.MPFR.MPFRRoundingMode),
              z, x.val, y.val, MPFR_RNDN)
        return _wrap(Val(P), z)
    end
end

for (op, sym) in ((:-, :mpfr_neg), (:abs, :mpfr_abs), (:sqrt, :mpfr_sqrt),
                  (:exp, :mpfr_exp), (:log, :mpfr_log),
                  (:sin, :mpfr_sin), (:cos, :mpfr_cos), (:tan, :mpfr_tan), (:acos, :mpfr_acos),
                  (:sinh, :mpfr_sinh), (:cosh, :mpfr_cosh), (:tanh, :mpfr_tanh), (:sech, :mpfr_sech))
    @eval function Base.$op(x::FixedBigFloat{P}) where {P}
        z = _new_bf(Val(P))
        ccall(($(QuoteNode(sym)), Base.MPFR.libmpfr), Int32,
              (Ref{BigFloat}, Ref{BigFloat}, Base.MPFR.MPFRRoundingMode),
              z, x.val, MPFR_RNDN)
        return _wrap(Val(P), z)
    end
end

function Base.sincos(x::FixedBigFloat{P}) where {P}
    s = _new_bf(Val(P))
    c = _new_bf(Val(P))
    ccall((:mpfr_sin_cos, Base.MPFR.libmpfr), Int32,
          (Ref{BigFloat}, Ref{BigFloat}, Ref{BigFloat}, Base.MPFR.MPFRRoundingMode),
          s, c, x.val, MPFR_RNDN)
    return _wrap(Val(P), s), _wrap(Val(P), c)
end

Base.inv(x::FixedBigFloat{P}) where {P} = one(FixedBigFloat{P}) / x

function Base.:^(x::FixedBigFloat{P}, n::Integer) where {P}
    if typemin(Clong) <= n <= typemax(Clong)
        z = _new_bf(Val(P))
        ccall((:mpfr_pow_si, Base.MPFR.libmpfr), Int32,
              (Ref{BigFloat}, Ref{BigFloat}, Clong, Base.MPFR.MPFRRoundingMode),
              z, x.val, Clong(n), MPFR_RNDN)
        return _wrap(Val(P), z)
    end
    return x^FixedBigFloat{P}(n)
end

function Base.ldexp(x::FixedBigFloat{P}, n::Integer) where {P}
    z = _new_bf(Val(P))
    if typemin(Clong) <= n <= typemax(Clong)
        ccall((:mpfr_mul_2si, Base.MPFR.libmpfr), Int32,
              (Ref{BigFloat}, Ref{BigFloat}, Clong, Base.MPFR.MPFRRoundingMode),
              z, x.val, Clong(n), MPFR_RNDN)
        return _wrap(Val(P), z)
    end
    return n > 0 ? FixedBigFloat{P}(Inf) : zero(FixedBigFloat{P})
end

function Base.frexp(x::FixedBigFloat{P}) where {P}
    z = _new_bf(Val(P))
    c = Ref{Clong}()
    ccall((:mpfr_frexp, Base.MPFR.libmpfr), Int32,
          (Ptr{Clong}, Ref{BigFloat}, Ref{BigFloat}, Base.MPFR.MPFRRoundingMode),
          c, z, x.val, MPFR_RNDN)
    return _wrap(Val(P), z), Int(c[])
end

function Base.copysign(x::FixedBigFloat{P}, y::FixedBigFloat{P}) where {P}
    z = _new_bf(Val(P))
    ccall((:mpfr_copysign, Base.MPFR.libmpfr), Int32,
          (Ref{BigFloat}, Ref{BigFloat}, Ref{BigFloat}, Base.MPFR.MPFRRoundingMode),
          z, x.val, y.val, MPFR_RNDN)
    return _wrap(Val(P), z)
end

for (op, sym) in ((:floor, :mpfr_floor), (:ceil, :mpfr_ceil), (:trunc, :mpfr_trunc))
    @eval function Base.$op(x::FixedBigFloat{P}) where {P}
        z = _new_bf(Val(P))
        ccall(($(QuoteNode(sym)), Base.MPFR.libmpfr), Int32,
              (Ref{BigFloat}, Ref{BigFloat}), z, x.val)
        return _wrap(Val(P), z)
    end
end
