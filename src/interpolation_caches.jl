"""
    LinearInterpolation(u, t; extrapolation_left::ExtrapolationType.T = ExtrapolationType.None, 
    extrapolation::ExtrapolationType.T = ExtrapolationType.None, extrapolation_right::ExtrapolationType.T = ExtrapolationType.None, 
    cache_parameters = false)

It is the method of interpolating between the data points using a linear polynomial. For any point, two data points one each side are chosen and connected with a line.
Extrapolation extends the last linear polynomial on each side.

`t` may contain repeated time points: a pair of equal knots encodes a jump (a
discontinuity), e.g. `u = [1.0, 2.0, 1.0], t = [0.0, 1.0, 1.0]` ramps up to `2.0`
on `(0, 1)` and steps down to `1.0` at `t = 1`. At a repeated knot the value is
right-continuous — `A(t)` returns the post-jump value, matching
`ConstantInterpolation` with the default `dir = :left`.

# Arguments

  - `u`: data points.
  - `t`: time points.

# Keywords

  - `extrapolation`: The extrapolation type applied left and right of the data. Possible options
    are `ExtrapolationType.None` (default), `ExtrapolationType.Constant`, `ExtrapolationType.Linear`
    `ExtrapolationType.Extension`, `ExtrapolationType.Periodic` and `ExtrapolationType.Reflective`.
  - `extrapolation_left`: The extrapolation type applied left of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `extrapolation_right`: The extrapolation type applied right of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `cache_parameters`: precompute parameters at initialization for faster interpolation
    computations. Note: if activated, `u` and `t` should not be modified. Defaults to `false`.
  - `search_properties`: a pre-built `FindFirstFunctions.SearchProperties` for `t`, used
    to skip the construction-time knot probe or override its result (e.g. built with
    `is_uniform = true`). Defaults to `nothing`, which probes `t` automatically.
  - `cache_search`: start each lookup from the interval found by the previous one. This
    speeds up correlated (e.g. increasing) queries, but every evaluation then writes to the
    interpolation. Set to `false` so that evaluation writes nothing, e.g. to share one
    interpolation across threads; lookups on irregular knots then use a binary search.
    Defaults to `true`.

# Examples

```julia
using DataInterpolations

A = LinearInterpolation([1.0, 3.0], [0.0, 1.0])
A(0.5)
```
"""
struct LinearInterpolation{
        uType, tType, IType, pType, T, propsType,
    } <:
    AbstractInterpolation{T}
    u::uType
    t::tType
    I::IType
    p::LinearParameterCache{pType}
    extrapolation_left::ExtrapolationType.T
    extrapolation_right::ExtrapolationType.T
    iguesser::Guesser{tType}
    t_props::propsType
    # A field, not a type parameter, so the constructor stays inferred.
    kind::FindFirstFunctions.StrategyKind
    cache_parameters::Bool
    cache_search::Bool
    @inline function LinearInterpolation(
            u, t, I, p, extrapolation_left, extrapolation_right,
            cache_parameters, t_props, cache_search = true
        )
        kind = _resolve_strategy_kind(t, t_props)
        return new{
            typeof(u), typeof(t), typeof(I), typeof(p.slope),
            eltype(u), typeof(t_props),
        }(
            u, t, I, p, extrapolation_left, extrapolation_right,
            Guesser(t), t_props, kind, cache_parameters, cache_search,
        )
    end
end

# A fixed cache_parameters setting determines the lengths and types of static caches.
Base.@constprop :aggressive function LinearInterpolation(
        u, t; extrapolation::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None,
        cache_parameters = false,
        search_properties::Union{Nothing, FindFirstFunctions.SearchProperties} = nothing,
        cache_search::Bool = true
    )
    @inline
    extrapolation_left,
        extrapolation_right = munge_extrapolation(
        extrapolation, extrapolation_left, extrapolation_right
    )
    u, t = munge_data(u, t)
    check_min_length(LinearInterpolation, t)
    t_props = something(search_properties, FindFirstFunctions.SearchProperties(t))
    p = LinearParameterCache(u, t, cache_parameters)
    A = LinearInterpolation(
        u, t, nothing, p, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
    I = cumulative_integral(A, Val(cache_parameters))
    return LinearInterpolation(
        u, t, I, p, extrapolation_left, extrapolation_right,
        cache_parameters, t_props, cache_search
    )
end

"""
    QuadraticInterpolation(u, t, mode = :Forward; extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation::ExtrapolationType.T = ExtrapolationType.None, extrapolation_right::ExtrapolationType.T = ExtrapolationType.None, 
        cache_parameters = false)

It is the method of interpolating between the data points using quadratic polynomials. For any point, three data points nearby are taken to fit a quadratic polynomial.
Extrapolation extends the last quadratic polynomial on each side.

# Arguments

  - `u`: data points.
  - `t`: time points.
  - `mode`: `:Forward` or `:Backward`. If `:Forward`, two data points ahead of the point and one data point behind is taken for interpolation. If `:Backward`, two data points behind and one ahead is taken for interpolation.

# Keywords

  - `extrapolation`: The extrapolation type applied left and right of the data. Possible options
    are `ExtrapolationType.None` (default), `ExtrapolationType.Constant`, `ExtrapolationType.Linear`
    `ExtrapolationType.Extension`, `ExtrapolationType.Periodic` and `ExtrapolationType.Reflective`.
  - `extrapolation_left`: The extrapolation type applied left of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `extrapolation_right`: The extrapolation type applied right of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `cache_parameters`: precompute parameters at initialization for faster interpolation computations. Note: if activated, `u` and `t` should not be modified. Defaults to `false`.
  - `search_properties`: a pre-built `FindFirstFunctions.SearchProperties` for `t`, used
    to skip the construction-time knot probe or override its result (e.g. built with
    `is_uniform = true`). Defaults to `nothing`, which probes `t` automatically.
  - `cache_search`: start each lookup from the interval found by the previous one. This
    speeds up correlated (e.g. increasing) queries, but every evaluation then writes to the
    interpolation. Set to `false` so that evaluation writes nothing, e.g. to share one
    interpolation across threads; lookups on irregular knots then use a binary search.
    Defaults to `true`.

# Examples

```julia
using DataInterpolations

A = QuadraticInterpolation([1.0, 4.0, 9.0], [1.0, 2.0, 3.0])
A(2.5)
```
"""
struct QuadraticInterpolation{uType, tType, IType, pCacheType, T, propsType} <:
    AbstractInterpolation{T}
    u::uType
    t::tType
    I::IType
    p::pCacheType
    mode::Symbol
    extrapolation_left::ExtrapolationType.T
    extrapolation_right::ExtrapolationType.T
    iguesser::Guesser{tType}
    t_props::propsType
    kind::FindFirstFunctions.StrategyKind
    cache_parameters::Bool
    cache_search::Bool
    function QuadraticInterpolation(
            u, t, I, p, mode, extrapolation_left,
            extrapolation_right, cache_parameters, t_props, cache_search = true
        )
        mode ∈ (:Forward, :Backward) ||
            error("mode should be :Forward or :Backward for QuadraticInterpolation")
        kind = _resolve_strategy_kind(t, t_props)
        return new{
            typeof(u), typeof(t), typeof(I), typeof(p),
            eltype(u), typeof(t_props),
        }(
            u, t, I, p, mode, extrapolation_left, extrapolation_right,
            Guesser(t), t_props, kind, cache_parameters, cache_search
        )
    end
end

Base.@constprop :aggressive function QuadraticInterpolation(
        u, t, mode; extrapolation::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None,
        cache_parameters = false,
        search_properties::Union{Nothing, FindFirstFunctions.SearchProperties} = nothing,
        cache_search::Bool = true
    )
    @inline
    extrapolation_left,
        extrapolation_right = munge_extrapolation(
        extrapolation, extrapolation_left, extrapolation_right
    )
    u, t = munge_data(u, t)
    check_no_duplicate_t(QuadraticInterpolation, t)
    check_min_length(QuadraticInterpolation, t)
    t_props = something(search_properties, FindFirstFunctions.SearchProperties(t))
    p = @inline QuadraticParameterCache(u, t, cache_parameters, mode)
    A = QuadraticInterpolation(
        u, t, nothing, p, mode, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
    I = cumulative_integral(A, Val(cache_parameters))
    return QuadraticInterpolation(
        u, t, I, p, mode, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
end

Base.@constprop :aggressive function QuadraticInterpolation(u, t; kwargs...)
    @inline
    return @inline QuadraticInterpolation(u, t, :Forward; kwargs...)
end

"""
    LagrangeInterpolation(u, t, n = length(t) - 1; extrapolation::ExtrapolationType.T = ExtrapolationType.None, 
    extrapolation_left::ExtrapolationType.T = ExtrapolationType.None, extrapolation_right::ExtrapolationType.T = ExtrapolationType.None)

It is the method of interpolation using Lagrange polynomials of (k-1)th order passing through all the data points where k is the number of data points.

# Arguments

  - `u`: data points.
  - `t`: time points.
  - `n`: order of the polynomial. Currently only (k-1)th order where k is the number of data points.

# Keywords

  - `extrapolation`: The extrapolation type applied left and right of the data. Possible options
    are `ExtrapolationType.None` (default), `ExtrapolationType.Constant`, `ExtrapolationType.Linear`
    `ExtrapolationType.Extension`, `ExtrapolationType.Periodic` and `ExtrapolationType.Reflective`.
  - `extrapolation_left`: The extrapolation type applied left of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `extrapolation_right`: The extrapolation type applied right of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `search_properties`: a pre-built `FindFirstFunctions.SearchProperties` for `t`, used
    to skip the construction-time knot probe or override its result (e.g. built with
    `is_uniform = true`). Defaults to `nothing`, which probes `t` automatically.
  - `cache_search`: accepted for consistency with the other interpolation types.
    `LagrangeInterpolation` evaluation keeps no search state, so it has no effect. Defaults to `true`.

# Examples

```julia
using DataInterpolations

A = LagrangeInterpolation([1.0, 4.0, 9.0], [1.0, 2.0, 3.0])
A(2.5)
```
"""
struct LagrangeInterpolation{uType, tType, T, pType, propsType} <:
    AbstractInterpolation{T}
    u::uType
    t::tType
    n::Int
    p::pType
    extrapolation_left::ExtrapolationType.T
    extrapolation_right::ExtrapolationType.T
    iguesser::Guesser{tType}
    t_props::propsType
    kind::FindFirstFunctions.StrategyKind
    cache_search::Bool
    function LagrangeInterpolation(
            u, t, n, extrapolation_left, extrapolation_right, t_props, cache_search = true
        )
        p = LagrangeParameterCache(u, t)
        kind = _resolve_strategy_kind(t, t_props)
        return new{
            typeof(u), typeof(t), eltype(u), typeof(p),
            typeof(t_props),
        }(
            u,
            t,
            n,
            p,
            extrapolation_left,
            extrapolation_right,
            Guesser(t),
            t_props,
            kind,
            cache_search
        )
    end
end

function LagrangeInterpolation(
        u, t, n = length(t) - 1;
        extrapolation::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None,
        search_properties::Union{Nothing, FindFirstFunctions.SearchProperties} = nothing,
        cache_search::Bool = true
    )
    extrapolation_left,
        extrapolation_right = munge_extrapolation(
        extrapolation, extrapolation_left, extrapolation_right
    )
    u, t = munge_data(u, t)
    check_no_duplicate_t(LagrangeInterpolation, t)
    if n != length(t) - 1
        error("Currently only n=length(t) - 1 is supported")
    end
    t_props = something(search_properties, FindFirstFunctions.SearchProperties(t))
    return LagrangeInterpolation(
        u, t, n, extrapolation_left, extrapolation_right, t_props, cache_search
    )
end

"""
    AkimaInterpolation(u, t; modified = false, tol = 1.0e-9, extrapolation::ExtrapolationType.T = ExtrapolationType.None, extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None, cache_parameters = false)

It is a spline interpolation built from cubic polynomials. It forms a continuously differentiable function. For more details, refer: [https://en.wikipedia.org/wiki/Akima_spline](https://en.wikipedia.org/wiki/Akima_spline).
Extrapolation extends the last cubic polynomial on each side.

# Arguments

  - `u`: data points.
  - `t`: time points.

# Keywords

  - `modified`: if `true`, use the modified Akima (makima) formula for the slopes at the knots,
    which adds an extra term `|m_{i+1} + m_i| / 2` to each weight. Tends to reduce overshoot
    and oscillation on data with flat regions or repeated values. See
    [https://blogs.mathworks.com/cleve/2019/04/29/makima-piecewise-cubic-interpolation/](https://blogs.mathworks.com/cleve/2019/04/29/makima-piecewise-cubic-interpolation/).
    Defaults to `false`.
  - `tol`: non-negative relative cutoff for the knot weights (default `1e-9`).
    The cutoff is `tol` times the largest sum of weights over all knots.
    Below half the cutoff the slope uses the mean of the outer secants (classic
    Akima) or the adjacent secants (makima);
    between half and the full cutoff it blends continuously into the weighted slope.
    `tol = 0` disables the cutoff. At zero weights the same secant mean is used,
    preserving affine perturbations under automatic differentiation (the general
    zero-weight stencil need not be differentiable).
  - `extrapolation`: The extrapolation type applied left and right of the data. Possible options
    are `ExtrapolationType.None` (default), `ExtrapolationType.Constant`, `ExtrapolationType.Linear`
    `ExtrapolationType.Extension`, `ExtrapolationType.Periodic` and `ExtrapolationType.Reflective`.
  - `extrapolation_left`: The extrapolation type applied left of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `extrapolation_right`: The extrapolation type applied right of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `cache_parameters`: precompute parameters at initialization for faster interpolation computations. Note: if activated, `u` and `t` should not be modified. Defaults to `false`.
  - `search_properties`: a pre-built `FindFirstFunctions.SearchProperties` for `t`, used
    to skip the construction-time knot probe or override its result (e.g. built with
    `is_uniform = true`). Defaults to `nothing`, which probes `t` automatically.
  - `cache_search`: start each lookup from the interval found by the previous one. This
    speeds up correlated (e.g. increasing) queries, but every evaluation then writes to the
    interpolation. Set to `false` so that evaluation writes nothing, e.g. to share one
    interpolation across threads; lookups on irregular knots then use a binary search.
    Defaults to `true`.

# Examples

```julia
using DataInterpolations

A = AkimaInterpolation([1.0, 4.0, 9.0, 16.0], [1.0, 2.0, 3.0, 4.0])
A(2.5)
```
"""
struct AkimaInterpolation{
        uType, tType, IType, bType, cType, dType, T, propsType,
    } <:
    AbstractInterpolation{T}
    u::uType
    t::tType
    I::IType
    b::bType
    c::cType
    d::dType
    extrapolation_left::ExtrapolationType.T
    extrapolation_right::ExtrapolationType.T
    iguesser::Guesser{tType}
    t_props::propsType
    kind::FindFirstFunctions.StrategyKind
    cache_parameters::Bool
    cache_search::Bool
    function AkimaInterpolation(
            u, t, I, b, c, d, extrapolation_left,
            extrapolation_right, cache_parameters, t_props, cache_search = true
        )
        kind = _resolve_strategy_kind(t, t_props)
        return new{
            typeof(u), typeof(t), typeof(I), typeof(b), typeof(c),
            typeof(d), eltype(u), typeof(t_props),
        }(
            u,
            t,
            I,
            b,
            c,
            d,
            extrapolation_left,
            extrapolation_right,
            Guesser(t),
            t_props,
            kind,
            cache_parameters,
            cache_search,
        )
    end
end

# Abstractly declared samples may contain wider values than their first entry.
function _akima_slope_type(u, t)
    U = isconcretetype(eltype(u)) ? eltype(u) : mapreduce(typeof, promote_type, u)
    V = isconcretetype(eltype(t)) ? eltype(t) : mapreduce(typeof, promote_type, t)
    return typeof(_wide_diff(oneunit(U), zero(U)) / _wide_diff(oneunit(V), zero(V)))
end

# Concrete noninteger samples retain Akima's original coefficient precision.
function _akima_coefficient_type(u, t)
    U = eltype(u)
    T = isconcretetype(U) && !(U <: Integer) ? U : _akima_slope_type(u, t)
    if length(t) == 2 && T <: Union{Float16, Complex{Float16}}
        values = collect(u)
        dim = length(values) ÷ 2
        for i in 1:dim
            slope = _akima_secant(values[i], values[i + dim], t[1], t[2])
            stored = convert(T, slope)
            if (isfinite(slope) && !isfinite(stored)) || (!iszero(slope) && iszero(stored))
                return promote_type(T, typeof(slope))
            end
        end
    end
    return T
end

# Widen before subtraction and division on the two-point path.
_akima_secant(a, b, l, r) =
    _wide_diff(_akima_weight_value(b), _akima_weight_value(a)) /
    _wide_diff(_akima_weight_value(r), _akima_weight_value(l))

# Float16 needs room for both subnormal weights and large sums.
_akima_weight_value(x) = x
_akima_weight_value(x::Float16) = Float32(x)
_akima_weight_value(x::Complex{Float16}) = ComplexF32(x)

# Compare values rather than Dual partials at zero weights, including nested AD.
_akima_primal(x) = x
_akima_primal(x::ForwardDiff.Dual) = _akima_primal(ForwardDiff.value(x))
# Round the tolerance to the weight type before multiplying, as the fixed default
# cutoff always did. Only a nonzero tolerance that rounds to zero is instead applied
# in its own precision, so that a tiny tolerance can give a representable cutoff.
function _akima_cutoff(tol, w)
    r = oftype(one(w), tol)
    return iszero(r) & !iszero(tol) ? oftype(w, tol * w) : r * w
end
# Exact weights first approximate the tolerance in `I`: `Rational{Int64}(1.0e-9)` has
# a denominator near `typemax(Int64)`. So a tolerance below about `1 / typemax(I)`
# gives a zero cutoff, and one of at least `typemax(I)` gives `1 // 0`, which like an
# infinite floating cutoff selects the secant mean everywhere (`iszero` avoids
# `(1 // 0) * 0`). Given that approximation, the cutoff and its comparisons are exact:
# both factors fit `I`, so their product and its half fit the widened type.
function _akima_cutoff(tol, w::Rational{I}) where {I}
    iszero(w) && return zero(widen(w))
    return widen(rationalize(I, tol)) * widen(w)
end
_akima_sum_overflows(x) = false
_akima_sum_overflows(x::AbstractFloat) = isinf(x)
_akima_sum_overflows(x::ForwardDiff.Dual) = _akima_sum_overflows(ForwardDiff.value(x))

# In-place scalar kernel for the Akima / makima knot slopes `b` (length n).
# `m` is a length-(n+3) buffer that is filled with the padded divided differences:
# `m[k + 2]` is the secant of segment `k` (k = 1, ..., n - 1), and `m[1:2]`,
# `m[n + 2:n + 3]` are the linearly extrapolated ghost secants. Every other intermediate
# (dm, f1, f2, f12, w1, w2, ind, b-default) of the original vectorized formulation is
# fused into a scalar pass.
# `tol = 0` needs no maximum weight, as its cutoff is zero; specialize on it so that
# older Julia versions also drop the first pass.
@inline function _akima_slopes!(b, m, u, t, modified, tol::Real = 1.0e-9)
    if iszero(tol)
        return _akima_slopes!(b, m, u, t, modified, tol, Val(true))
    end
    return _akima_slopes!(b, m, u, t, modified, tol, Val(false))
end

function _akima_slopes!(
        b::AbstractVector{T}, m::AbstractVector{T},
        u::AbstractVector, t::AbstractVector, ::Val{modified}, tol::Real, ::Val{exact}
    ) where {T, modified, exact}
    n = length(u)
    @inbounds begin
        for i in 1:(n - 1)
            m[i + 2] = n == 2 ? _akima_secant(u[i], u[i + 1], t[i], t[i + 1]) :
                _wide_diff(u[i + 1], u[i]) / _wide_diff(t[i + 1], t[i])
        end
        if n == 2
            # A single secant: its linear extrapolation is the secant itself, which
            # makes both knot slopes equal to it (a straight line).
            m[1] = m[2] = m[4] = m[5] = m[3]
            b[1] = b[2] = m[3]
            return nothing
        end
        m[2] = 2 * m[3] - m[4]
        m[1] = 2 * m[2] - m[3]
        m[n + 2] = 2 * m[n + 1] - m[n]
        m[n + 3] = 2 * m[n + 2] - m[n + 1]

        # First pass: maximum weight, used as the small-weight cutoff
        wmax = abs(_akima_weight_value(zero(T)))
        wmax_half = zero(wmax)
        for i in 1:(exact ? 0 : n)
            mll, ml, mr, mrr = _akima_weight_value.(
                (
                    m[i], m[i + 1], m[i + 2], m[i + 3],
                )
            )
            if modified
                w1 = abs(mrr - mr) + abs(mrr / 2 + mr / 2)
                w2 = abs(ml - mll) + abs(ml / 2 + mll / 2)
            else
                w1 = abs(mrr - mr)
                w2 = abs(ml - mll)
            end
            w12 = w1 + w2
            wmax = ifelse(w12 > wmax, w12, wmax)
            w12_half = T <: Rational ? w12 : w1 / 2 + w2 / 2
            wmax_half = ifelse(w12_half > wmax_half, w12_half, wmax_half)
        end
        half = _akima_sum_overflows(wmax)
        cutoff = _akima_cutoff(tol, half ? wmax_half : wmax)

        # Second pass: coefficients
        for i in 1:n
            mll, ml, mr, mrr = _akima_weight_value.(
                (
                    m[i], m[i + 1], m[i + 2], m[i + 3],
                )
            )
            if modified
                w1 = abs(mrr - mr) + abs(mrr / 2 + mr / 2)
                w2 = abs(ml - mll) + abs(ml / 2 + mll / 2)
                p, q = m[i + 1], m[i + 2]
            else
                w1 = abs(mrr - mr)
                w2 = abs(ml - mll)
                p, q = m[i + 3], m[i]
            end
            w12 = half ? w1 / 2 + w2 / 2 : w1 + w2
            b[i] = _akima_knot_slope(w1, w2, w12, cutoff, m[i + 1], m[i + 2], p, q)
        end
    end
    return nothing
end

# Knot slope from the weights `w1`, `w2` (sum `w12`) of the secants `ml`, `mr`.
# Weights up to `cutoff / 2` are rounding noise and give `bdefault = (p + q) / 2`,
# weights above `cutoff` the weighted slope; the band between blends the two linearly
# so the slope is continuous in `u`. Scaling by `s = max(w1, w2)` keeps `w * m` finite.
# A zero cutoff (`tol = 0`) leaves the band empty: only zero weights give `bdefault`.
# `ifelse`, not `?:`, so `u` may hold symbolic (e.g. Symbolics.Num) entries. The
# decisions compare primal values, so zero Dual weights keep the partials of
# `bdefault`, also under nested AD. Outside the band the blend's divisor is guarded,
# so that the discarded blend cannot produce NaN partials.
@inline function _akima_knot_slope(w1, w2, w12, cutoff, ml, mr, p, q)
    bdefault = (p + q) / 2
    full = _akima_primal(w12) > _akima_primal(cutoff)
    part = _akima_primal(w12) > _akima_primal(cutoff) / 2
    s = ifelse(part, ifelse(w1 > w2, w1, w2), oneunit(w12))
    denom = ifelse(part, w1 / s + w2 / s, one(w12))
    bw = (w1 / s / denom) * ml + (w2 / s / denom) * mr
    blend = part & !full
    λ = 2 * (ifelse(blend, w12, zero(w12)) / ifelse(blend, cutoff, oneunit(cutoff))) - 1
    return ifelse(full, bw, ifelse(part, bdefault + λ * (bw - bdefault), bdefault))
end

# Rational arithmetic throws on overflow and on `0 * (1 // 0)`, so it only evaluates
# the selected branch. A zero cutoff (`rationalize(Int16, 1.0e-9) == 0`) then leaves
# the band empty instead of dividing by it, and a `1 // 0` cutoff selects `bdefault`.
function _akima_knot_slope(w1, w2, w12::Rational, cutoff, ml, mr, p, q)
    w12 > cutoff / 2 || return (p + q) / 2
    s = ifelse(w1 > w2, w1, w2)
    denom = w1 / s + w2 / s
    bw = (w1 / s / denom) * ml + (w2 / s / denom) * mr
    w12 > cutoff && return bw
    bdefault = (p + q) / 2
    λ = 2 * (w12 / cutoff) - 1
    return bdefault + λ * (bw - bdefault)
end

# Branch before constructing Val flags so a runtime `modified` does not box `tol`.
@inline function _akima_init!(b, c, d, u, t, modified::Bool, tol::Real)
    if modified
        return _akima_init!(b, c, d, u, t, Val(true), tol)
    end
    return _akima_init!(b, c, d, u, t, Val(false), tol)
end

# In-place scalar kernel for computing the Akima / makima coefficients.
function _akima_init!(
        b::AbstractVector{T}, c::AbstractVector{T}, d::AbstractVector{T},
        u::AbstractVector, t::AbstractVector, ::Val{modified}, tol::Real
    ) where {T, modified}
    n = length(u)
    m = Vector{T}(undef, n + 3)
    _akima_slopes!(b, m, u, t, Val(modified), tol)
    if n == 2
        fill!(c, zero(T))
        fill!(d, zero(T))
        return nothing
    end
    @inbounds begin
        for i in 1:(n - 1)
            dt = _wide_diff(t[i + 1], t[i])
            # Rational coefficients need exact integer intervals. Other coefficients
            # retain floating interval arithmetic for large fixed-width knots.
            dt = dt isa Integer && !(T <: Rational) ? float(dt) : dt
            l = m[i + 2] - b[i]
            r = m[i + 2] - b[i + 1]
            c[i] = (2 * l + r) / dt
            # Divide twice so an exact integer interval need not be squared.
            d[i] = -(l + r) / dt / dt
        end
    end
    return nothing
end

function check_akima_tol(tol::Real)
    tol >= 0 || throw(ArgumentError("`tol` must be non-negative, but `tol = $tol` was given."))
    return nothing
end

Base.@constprop :aggressive function AkimaInterpolation(
        u::AbstractVector{<:Number}, t; modified::Bool = false, tol::Real = 1.0e-9,
        extrapolation::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None,
        cache_parameters = false,
        search_properties::Union{Nothing, FindFirstFunctions.SearchProperties} = nothing,
        cache_search::Bool = true
    )
    extrapolation_left,
        extrapolation_right = munge_extrapolation(
        extrapolation, extrapolation_left, extrapolation_right
    )
    u, t = munge_data(u, t)
    check_no_duplicate_t(AkimaInterpolation, t)
    check_min_length(AkimaInterpolation, t)
    check_akima_tol(tol)
    t_props = something(search_properties, FindFirstFunctions.SearchProperties(t))
    n = length(t)
    T = _akima_coefficient_type(u, t)
    b = Vector{T}(undef, n)
    c = Vector{T}(undef, n - 1)
    d = Vector{T}(undef, n - 1)
    _akima_init!(b, c, d, u, t, modified, tol)

    A = AkimaInterpolation(
        u, t, nothing, b, c, d, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
    I = cumulative_integral(A, Val(cache_parameters))
    return AkimaInterpolation(
        u, t, I, b, c, d, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
end

# Builds each dimension's Akima coefficients independently, by reusing the scalar
# `_akima_init!` kernel on a length-`n` scalar slice per leading index (row of a Matrix,
# component of a Vector{Vector}, ...). Akima's weights are defined per-dimension, so this
# is not simply a broadcast of the scalar formula, unlike e.g. QuadraticInterpolation.
Base.@constprop :aggressive function AkimaInterpolation(
        u::AbstractArray{T, N}, t; modified::Bool = false, tol::Real = 1.0e-9,
        extrapolation::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None,
        cache_parameters = false,
        search_properties::Union{Nothing, FindFirstFunctions.SearchProperties} = nothing,
        cache_search::Bool = true
    ) where {T, N}
    extrapolation_left,
        extrapolation_right = munge_extrapolation(
        extrapolation, extrapolation_left, extrapolation_right
    )
    u, t = munge_data(u, t)
    check_no_duplicate_t(AkimaInterpolation, t)
    check_min_length(AkimaInterpolation, t)
    check_akima_tol(tol)
    t_props = something(search_properties, FindFirstFunctions.SearchProperties(t))
    n = length(t)
    dims = size(u)[1:(end - 1)]
    S = _akima_coefficient_type(u, t)
    b = Array{S}(undef, dims..., n)
    c = Array{S}(undef, dims..., n - 1)
    d = Array{S}(undef, dims..., n - 1)
    u_flat = reshape(u, :, n)
    b_flat = reshape(b, :, n)
    c_flat = reshape(c, :, n - 1)
    d_flat = reshape(d, :, n - 1)
    for i in axes(u_flat, 1)
        _akima_init!(
            view(b_flat, i, :), view(c_flat, i, :), view(d_flat, i, :),
            view(u_flat, i, :), t, modified, tol
        )
    end

    A = AkimaInterpolation(
        u, t, nothing, b, c, d, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
    I = cumulative_integral(A, Val(cache_parameters))
    return AkimaInterpolation(
        u, t, I, b, c, d, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
end

Base.@constprop :aggressive function AkimaInterpolation(
        u::AbstractVector{<:AbstractVector{T}}, t; modified::Bool = false, tol::Real = 1.0e-9,
        extrapolation::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None,
        cache_parameters = false,
        search_properties::Union{Nothing, FindFirstFunctions.SearchProperties} = nothing,
        cache_search::Bool = true
    ) where {T}
    extrapolation_left,
        extrapolation_right = munge_extrapolation(
        extrapolation, extrapolation_left, extrapolation_right
    )
    u, t = munge_data(u, t)
    check_no_duplicate_t(AkimaInterpolation, t)
    check_min_length(AkimaInterpolation, t)
    check_akima_tol(tol)
    t_props = something(search_properties, FindFirstFunctions.SearchProperties(t))
    n = length(t)
    dim = length(u[1])
    S = _akima_coefficient_type(Iterators.flatten(u), t)
    b = [Vector{S}(undef, dim) for _ in 1:n]
    c = [Vector{S}(undef, dim) for _ in 1:(n - 1)]
    d = [Vector{S}(undef, dim) for _ in 1:(n - 1)]
    for j in 1:dim
        u_j = [u_[j] for u_ in u]
        b_j = Vector{S}(undef, n)
        c_j = Vector{S}(undef, n - 1)
        d_j = Vector{S}(undef, n - 1)
        _akima_init!(b_j, c_j, d_j, u_j, t, modified, tol)
        for i in 1:n
            b[i][j] = b_j[i]
        end
        for i in 1:(n - 1)
            c[i][j] = c_j[i]
            d[i][j] = d_j[i]
        end
    end

    A = AkimaInterpolation(
        u, t, nothing, b, c, d, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
    I = cumulative_integral(A, Val(cache_parameters))
    return AkimaInterpolation(
        u, t, I, b, c, d, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
end

"""
    ConstantInterpolation(u, t; dir = :left, extrapolation::ExtrapolationType.T = ExtrapolationType.None, extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None, cache_parameters = false)

It is the method of interpolating using a constant polynomial. For any point, two adjacent data points are found on either side (left and right). The value at that point depends on `dir`.
If it is `:left`, then the value at the left point is chosen and if it is `:right`, the value at the right point is chosen.
Extrapolation extends the last constant polynomial at the end points on each side.

# Arguments

  - `u`: data points.
  - `t`: time points.

# Keywords

  - `dir`: indicates which value should be used for interpolation (`:left` or `:right`).
  - `extrapolation`: The extrapolation type applied left and right of the data. Possible options
    are `ExtrapolationType.None` (default), `ExtrapolationType.Constant`, `ExtrapolationType.Linear`
    `ExtrapolationType.Extension`, `ExtrapolationType.Periodic` and `ExtrapolationType.Reflective`.
  - `extrapolation_left`: The extrapolation type applied left of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `extrapolation_right`: The extrapolation type applied right of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `cache_parameters`: precompute parameters at initialization for faster interpolation computations. Note: if activated, `u` and `t` should not be modified. Defaults to `false`.
  - `search_properties`: a pre-built `FindFirstFunctions.SearchProperties` for `t`, used
    to skip the construction-time knot probe or override its result (e.g. built with
    `is_uniform = true`). Defaults to `nothing`, which probes `t` automatically.
  - `cache_search`: start each lookup from the interval found by the previous one. This
    speeds up correlated (e.g. increasing) queries, but every evaluation then writes to the
    interpolation. Set to `false` so that evaluation writes nothing, e.g. to share one
    interpolation across threads; lookups on irregular knots then use a binary search.
    Defaults to `true`.

# Examples

```julia
using DataInterpolations

A = ConstantInterpolation([1.0, 2.0, 3.0], [0.0, 1.0, 2.0])
A(0.5)
```
"""
struct ConstantInterpolation{uType, tType, IType, T, propsType} <:
    AbstractInterpolation{T}
    u::uType
    t::tType
    I::IType
    p::Nothing
    dir::Symbol # indicates if value to the $dir should be used for the interpolation
    extrapolation_left::ExtrapolationType.T
    extrapolation_right::ExtrapolationType.T
    iguesser::Guesser{tType}
    t_props::propsType
    kind::FindFirstFunctions.StrategyKind
    cache_parameters::Bool
    cache_search::Bool
    function ConstantInterpolation(
            u, t, I, dir, extrapolation_left, extrapolation_right,
            cache_parameters, t_props, cache_search = true
        )
        kind = _resolve_strategy_kind(t, t_props)
        return new{
            typeof(u), typeof(t), typeof(I), eltype(u),
            typeof(t_props),
        }(
            u, t, I, nothing, dir, extrapolation_left, extrapolation_right,
            Guesser(t), t_props, kind, cache_parameters, cache_search
        )
    end
end

Base.@constprop :aggressive function ConstantInterpolation(
        u, t; dir = :left, extrapolation::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None,
        cache_parameters = false,
        search_properties::Union{Nothing, FindFirstFunctions.SearchProperties} = nothing,
        cache_search::Bool = true
    )
    @inline
    extrapolation_left,
        extrapolation_right = munge_extrapolation(
        extrapolation, extrapolation_left, extrapolation_right
    )
    u, t = munge_data(u, t)
    t_props = something(search_properties, FindFirstFunctions.SearchProperties(t))
    A = ConstantInterpolation(
        u, t, nothing, dir, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
    I = cumulative_integral(A, Val(cache_parameters))
    return ConstantInterpolation(
        u, t, I, dir, extrapolation_left, extrapolation_right,
        cache_parameters, t_props, cache_search
    )
end

"""
    SmoothedConstantInterpolation(u, t; d_max = Inf, extrapolate = false,
        cache_parameters = false)

It is a method for interpolating constantly with forward fill, with smoothing around the
value transitions to make the curve continuously differentiable while the integral never
drifts far from the integral of constant interpolation. `u[end]` is ignored,
except when using extrapolation types `Constant` or `Extension`.

# Arguments

  - `u`: data points.
  - `t`: time points.

# Keywords

  - `d_max`: Around each time point `tᵢ` there is a continuously differentiable (quadratic) transition between `uᵢ₋₁` and `uᵢ`,
    on the interval `[tᵢ - d, tᵢ + d]`. The distance `d` is determined as `d = min((tᵢ - tᵢ₋₁)/2, (tᵢ₊₁ - tᵢ)/2, d_max)`.
  - `extrapolation`: The extrapolation type applied left and right of the data. Possible options
    are `ExtrapolationType.None` (default), `ExtrapolationType.Constant`, `ExtrapolationType.Linear`
    `ExtrapolationType.Extension`, `ExtrapolationType.Periodic` (also made smooth at the boundaries) and `ExtrapolationType.Reflective`.
  - `extrapolation_left`: The extrapolation type applied left of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `extrapolation_right`: The extrapolation type applied right of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `cache_parameters`: precompute parameters at initialization for faster interpolation computations. Note: if activated, `u` and `t` should not be modified. Defaults to `false`.
  - `search_properties`: a pre-built `FindFirstFunctions.SearchProperties` for `t`, used
    to skip the construction-time knot probe or override its result (e.g. built with
    `is_uniform = true`). Defaults to `nothing`, which probes `t` automatically.
  - `cache_search`: start each lookup from the interval found by the previous one. This
    speeds up correlated (e.g. increasing) queries, but every evaluation then writes to the
    interpolation. Set to `false` so that evaluation writes nothing, e.g. to share one
    interpolation across threads; lookups on irregular knots then use a binary search.
    Defaults to `true`.

# Examples

```julia
using DataInterpolations

A = SmoothedConstantInterpolation([1.0, 2.0, 3.0], [0.0, 1.0, 2.0])
A(0.5)
```
"""
struct SmoothedConstantInterpolation{
        uType, tType, IType, dType, cType, dmaxType, T, propsType,
    } <:
    AbstractInterpolation{T}
    u::uType
    t::tType
    I::IType
    p::SmoothedConstantParameterCache{dType, cType}
    d_max::dmaxType
    extrapolation_left::ExtrapolationType.T
    extrapolation_right::ExtrapolationType.T
    iguesser::Guesser{tType}
    t_props::propsType
    kind::FindFirstFunctions.StrategyKind
    cache_parameters::Bool
    cache_search::Bool
    function SmoothedConstantInterpolation(
            u, t, I, p, d_max, extrapolation_left,
            extrapolation_right, cache_parameters, t_props, cache_search = true
        )
        kind = _resolve_strategy_kind(t, t_props)
        return new{
            typeof(u), typeof(t), typeof(I), typeof(p.d),
            typeof(p.c), typeof(d_max), eltype(u), typeof(t_props),
        }(
            u, t, I, p, d_max, extrapolation_left, extrapolation_right,
            Guesser(t), t_props, kind, cache_parameters, cache_search
        )
    end
end

Base.@constprop :aggressive function SmoothedConstantInterpolation(
        u, t; d_max = Inf, extrapolation::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None,
        cache_parameters = false,
        search_properties::Union{Nothing, FindFirstFunctions.SearchProperties} = nothing,
        cache_search::Bool = true
    )
    @inline
    extrapolation_left,
        extrapolation_right = munge_extrapolation(
        extrapolation, extrapolation_left, extrapolation_right
    )
    u, t = munge_data(u, t)
    check_min_length(SmoothedConstantInterpolation, t)
    t_props = something(search_properties, FindFirstFunctions.SearchProperties(t))
    p = @inline SmoothedConstantParameterCache(
        u, t, cache_parameters, d_max, extrapolation_left, extrapolation_right
    )
    A = SmoothedConstantInterpolation(
        u, t, nothing, p, d_max, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
    I = cumulative_integral(A, Val(cache_parameters))
    return SmoothedConstantInterpolation(
        u, t, I, p, d_max, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
end

"""
    QuadraticSpline(u, t; extrapolation::ExtrapolationType.T = ExtrapolationType.None, extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None, cache_parameters = false)

It is a spline interpolation using piecewise quadratic polynomials between each pair of data points. Its first derivative is also continuous.
Extrapolation extends the last quadratic polynomial on each side.

# Arguments

  - `u`: data points.
  - `t`: time points.

# Keywords

  - `extrapolation`: The extrapolation type applied left and right of the data. Possible options
    are `ExtrapolationType.None` (default), `ExtrapolationType.Constant`, `ExtrapolationType.Linear`
    `ExtrapolationType.Extension`, `ExtrapolationType.Periodic` and `ExtrapolationType.Reflective`.
  - `extrapolation_left`: The extrapolation type applied left of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `extrapolation_right`: The extrapolation type applied right of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `cache_parameters`: precompute parameters at initialization for faster interpolation computations. Note: if activated, `u` and `t` should not be modified. Defaults to `false`.
  - `search_properties`: a pre-built `FindFirstFunctions.SearchProperties` for `t`, used
    to skip the construction-time knot probe or override its result (e.g. built with
    `is_uniform = true`). Defaults to `nothing`, which probes `t` automatically.
  - `cache_search`: start each lookup from the interval found by the previous one. This
    speeds up correlated (e.g. increasing) queries, but every evaluation then writes to the
    interpolation. Set to `false` so that evaluation writes nothing, e.g. to share one
    interpolation across threads; lookups on irregular knots then use a binary search.
    Defaults to `true`.

# Examples

```julia
using DataInterpolations

A = QuadraticSpline([1.0, 4.0, 9.0], [1.0, 2.0, 3.0])
A(2.5)
```
"""
struct QuadraticSpline{
        uType, tType, IType, pCacheType, kType, cType, scType, T, propsType,
    } <:
    AbstractInterpolation{T}
    u::uType
    t::tType
    I::IType
    p::pCacheType
    k::kType # knot vector
    c::cType # B-spline control points
    sc::scType # Spline coefficients (preallocated memory)
    extrapolation_left::ExtrapolationType.T
    extrapolation_right::ExtrapolationType.T
    iguesser::Guesser{tType}
    t_props::propsType
    kind::FindFirstFunctions.StrategyKind
    cache_parameters::Bool
    cache_search::Bool
    function QuadraticSpline(
            u, t, I, p, k, c, sc, extrapolation_left,
            extrapolation_right, cache_parameters, t_props, cache_search = true
        )
        kind = _resolve_strategy_kind(t, t_props)
        return new{
            typeof(u), typeof(t), typeof(I), typeof(p), typeof(k),
            typeof(c), typeof(sc), eltype(u), typeof(t_props),
        }(
            u,
            t,
            I,
            p,
            k,
            c,
            sc,
            extrapolation_left,
            extrapolation_right,
            Guesser(t),
            t_props,
            kind,
            cache_parameters,
            cache_search,
        )
    end
end

# Default linear solve for spline construction (preserves Zygote's `\` adjoint);
# specialized in DataInterpolationsSymbolicsExt for symbolic RHS arrays.
_spline_solve(A, b) = A \ b

Base.@constprop :aggressive function QuadraticSpline(
        u::AbstractVector{<:Number}, t; extrapolation::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None,
        cache_parameters = false,
        search_properties::Union{Nothing, FindFirstFunctions.SearchProperties} = nothing,
        cache_search::Bool = true
    )
    extrapolation_left,
        extrapolation_right = munge_extrapolation(
        extrapolation, extrapolation_left, extrapolation_right
    )
    u, t = munge_data(u, t)
    t_props = something(search_properties, FindFirstFunctions.SearchProperties(t))

    n = length(t)
    dtype_sc = typeof(one(eltype(t)) / one(eltype(t)))
    sc = zeros(dtype_sc, n)
    k, A = quadratic_spline_params(t, sc)
    # `reshape`, not plain `u`: `\` on a raw Symbolics.Arr silently returns an unevaluated
    # symbolic term instead of actually solving.
    c = vec(_spline_solve(A, reshape(u, :, 1)))

    p = QuadraticSplineParameterCache(u, t, k, c, cache_parameters)
    A = QuadraticSpline(
        u, t, nothing, p, k, c, sc, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
    I = cumulative_integral(A, Val(cache_parameters))
    return QuadraticSpline(
        u, t, I, p, k, c, sc, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
end

Base.@constprop :aggressive function QuadraticSpline(
        u::AbstractVector, t; extrapolation::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None,
        cache_parameters = false,
        search_properties::Union{Nothing, FindFirstFunctions.SearchProperties} = nothing,
        cache_search::Bool = true
    )
    extrapolation_left,
        extrapolation_right = munge_extrapolation(
        extrapolation, extrapolation_left, extrapolation_right
    )
    u, t = munge_data(u, t)
    t_props = something(search_properties, FindFirstFunctions.SearchProperties(t))

    n = length(t)
    dtype_sc = typeof(one(eltype(t)) / one(eltype(t)))
    sc = zeros(dtype_sc, n)
    k, A = quadratic_spline_params(t, sc)

    eltype_c_prototype = one(dtype_sc) * first(u)
    c = [similar(eltype_c_prototype) for _ in 1:n]

    # Assuming u contains arrays of equal shape
    for j in eachindex(eltype_c_prototype)
        c_dim = _spline_solve(A, [u_[j] for u_ in u])
        for (i, c_dim_) in enumerate(c_dim)
            c[i][j] = c_dim_
        end
    end

    p = QuadraticSplineParameterCache(u, t, k, c, cache_parameters)
    A = QuadraticSpline(
        u, t, nothing, p, k, c, sc, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
    I = cumulative_integral(A, Val(cache_parameters))
    return QuadraticSpline(
        u, t, I, p, k, c, sc, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
end

Base.@constprop :aggressive function QuadraticSpline(
        u::AbstractArray{T, N}, t; extrapolation::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None,
        cache_parameters = false,
        search_properties::Union{Nothing, FindFirstFunctions.SearchProperties} = nothing,
        cache_search::Bool = true
    ) where {T, N}
    extrapolation_left,
        extrapolation_right = munge_extrapolation(
        extrapolation, extrapolation_left, extrapolation_right
    )
    u, t = munge_data(u, t)
    t_props = something(search_properties, FindFirstFunctions.SearchProperties(t))

    n = length(t)
    dtype_sc = typeof(one(eltype(t)) / one(eltype(t)))
    sc = zeros(dtype_sc, n)
    k, A = quadratic_spline_params(t, sc)

    u_reshaped = reshape(u, prod(size(u)[1:(end - 1)]), :)
    c = (_spline_solve(A, u_reshaped'))'
    c = reshape(collect(c), size(u)...)

    p = QuadraticSplineParameterCache(u, t, k, c, cache_parameters)
    A = QuadraticSpline(
        u, t, nothing, p, k, c, sc, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
    I = cumulative_integral(A, Val(cache_parameters))
    return QuadraticSpline(
        u, t, I, p, k, c, sc, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
end

"""
    CubicSpline(u, t; extrapolation::ExtrapolationType.T = ExtrapolationType.None, extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None, cache_parameters = false)

It is a spline interpolation using piecewise cubic polynomials between each pair of data points. Its first and second derivative is also continuous.
Second derivative on both ends are zero, which are also called "natural" boundary conditions. Extrapolation extends the last cubic polynomial on each side.

# Arguments

  - `u`: data points.
  - `t`: time points.

# Keywords

  - `extrapolation`: The extrapolation type applied left and right of the data. Possible options
    are `ExtrapolationType.None` (default), `ExtrapolationType.Constant`, `ExtrapolationType.Linear`
    `ExtrapolationType.Extension`, `ExtrapolationType.Periodic` and `ExtrapolationType.Reflective`.
  - `extrapolation_left`: The extrapolation type applied left of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `extrapolation_right`: The extrapolation type applied right of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `cache_parameters`: precompute parameters at initialization for faster interpolation computations. Note: if activated, `u` and `t` should not be modified. Defaults to `false`.
  - `search_properties`: a pre-built `FindFirstFunctions.SearchProperties` for `t`, used
    to skip the construction-time knot probe or override its result (e.g. built with
    `is_uniform = true`). Defaults to `nothing`, which probes `t` automatically.
  - `cache_search`: start each lookup from the interval found by the previous one. This
    speeds up correlated (e.g. increasing) queries, but every evaluation then writes to the
    interpolation. Set to `false` so that evaluation writes nothing, e.g. to share one
    interpolation across threads; lookups on irregular knots then use a binary search.
    Defaults to `true`.

# Examples

```julia
using DataInterpolations

A = CubicSpline([1.0, 4.0, 9.0, 16.0], [1.0, 2.0, 3.0, 4.0])
A(2.5)
```
"""
struct CubicSpline{uType, tType, IType, pCacheType, hType, zType, T, propsType} <:
    AbstractInterpolation{T}
    u::uType
    t::tType
    I::IType
    p::pCacheType
    h::hType
    z::zType
    extrapolation_left::ExtrapolationType.T
    extrapolation_right::ExtrapolationType.T
    iguesser::Guesser{tType}
    t_props::propsType
    kind::FindFirstFunctions.StrategyKind
    cache_parameters::Bool
    cache_search::Bool
    function CubicSpline(
            u, t, I, p, h, z, extrapolation_left,
            extrapolation_right, cache_parameters, t_props, cache_search = true
        )
        kind = _resolve_strategy_kind(t, t_props)
        return new{
            typeof(u), typeof(t), typeof(I), typeof(p),
            typeof(h), typeof(z), eltype(u), typeof(t_props),
        }(
            u,
            t,
            I,
            p,
            h,
            z,
            extrapolation_left,
            extrapolation_right,
            Guesser(t),
            t_props,
            kind,
            cache_parameters,
            cache_search,
        )
    end
end

Base.@constprop :aggressive function CubicSpline(
        u::AbstractVector{<:Number},
        t; extrapolation::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None,
        cache_parameters = false,
        search_properties::Union{Nothing, FindFirstFunctions.SearchProperties} = nothing,
        cache_search::Bool = true
    )
    extrapolation_left,
        extrapolation_right = munge_extrapolation(
        extrapolation, extrapolation_left, extrapolation_right
    )
    u, t = munge_data(u, t)
    check_no_duplicate_t(CubicSpline, t)
    check_min_length(CubicSpline, t)
    t_props = something(search_properties, FindFirstFunctions.SearchProperties(t))
    n = length(t) - 1
    h = vcat(0, map(k -> t[k + 1] - t[k], 1:(length(t) - 1)), 0)
    dl = vcat(h[2:n], zero(eltype(h)))
    d_tmp = 2 .* (h[1:(n + 1)] .+ h[2:(n + 2)])
    du = vcat(zero(eltype(h)), h[3:(n + 1)])
    tA = Tridiagonal(dl, d_tmp, du)

    # zero for element type of d, which we don't know yet
    typed_zero = zero(
        6(u[begin + 2] - u[begin + 1]) / h[begin + 2] -
            6(u[begin + 1] - u[begin]) / h[begin + 1]
    )

    d = map(
        i -> i == 1 || i == n + 1 ? typed_zero :
            6(u[i + 1] - u[i]) / h[i + 1] - 6(u[i] - u[i - 1]) / h[i],
        1:(n + 1)
    )
    z = _spline_solve(tA, d)
    p = CubicSplineParameterCache(u, h, z, cache_parameters)
    A = CubicSpline(
        u, t, nothing, p, h[1:(n + 1)], z, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
    I = cumulative_integral(A, Val(cache_parameters))
    return CubicSpline(
        u, t, I, p, h[1:(n + 1)], z, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
end

Base.@constprop :aggressive function CubicSpline(
        u::AbstractArray{T, N},
        t;
        extrapolation::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None,
        cache_parameters = false,
        search_properties::Union{Nothing, FindFirstFunctions.SearchProperties} = nothing,
        cache_search::Bool = true
    ) where {T, N}
    extrapolation_left,
        extrapolation_right = munge_extrapolation(
        extrapolation, extrapolation_left, extrapolation_right
    )
    u, t = munge_data(u, t)
    check_no_duplicate_t(CubicSpline, t)
    check_min_length(CubicSpline, t)
    t_props = something(search_properties, FindFirstFunctions.SearchProperties(t))
    n = length(t) - 1
    h = vcat(0, map(k -> t[k + 1] - t[k], 1:(length(t) - 1)), 0)
    dl = vcat(h[2:n], zero(eltype(h)))
    d_tmp = 2 .* (h[1:(n + 1)] .+ h[2:(n + 2)])
    du = vcat(zero(eltype(h)), h[3:(n + 1)])
    tA = Tridiagonal(dl, d_tmp, du)

    # zero for element type of d, which we don't know yet
    ax = axes(u)[1:(end - 1)]
    typed_zero = zero(
        6(u[ax..., begin + 2] - u[ax..., begin + 1]) / h[begin + 2] -
            6(u[ax..., begin + 1] - u[ax..., begin]) / h[begin + 1]
    )

    h_ = reshape(h, ones(Int64, N - 1)..., :)
    ax_h = axes(h_)[1:(end - 1)]
    d = 6 * ((u[ax..., 3:(n + 1)] - u[ax..., 2:n]) ./ h_[ax_h..., 3:(n + 1)]) -
        6 * ((u[ax..., 2:n] - u[ax..., 1:(n - 1)]) ./ h_[ax_h..., 2:n])
    d = cat(typed_zero, d, typed_zero; dims = ndims(d))
    d_reshaped = reshape(d, prod(size(d)[1:(end - 1)]), :)
    z = (_spline_solve(tA, d_reshaped'))'
    z = reshape(z, size(u)...)
    p = CubicSplineParameterCache(u, h, z, cache_parameters)
    A = CubicSpline(
        u, t, nothing, p, h[1:(n + 1)], z, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
    I = cumulative_integral(A, Val(cache_parameters))
    return CubicSpline(
        u, t, I, p, h[1:(n + 1)], z, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
end

Base.@constprop :aggressive function CubicSpline(
        u::AbstractVector, t; extrapolation::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None,
        cache_parameters = false,
        search_properties::Union{Nothing, FindFirstFunctions.SearchProperties} = nothing,
        cache_search::Bool = true
    )
    extrapolation_left,
        extrapolation_right = munge_extrapolation(
        extrapolation, extrapolation_left, extrapolation_right
    )
    u, t = munge_data(u, t)
    check_no_duplicate_t(CubicSpline, t)
    check_min_length(CubicSpline, t)
    t_props = something(search_properties, FindFirstFunctions.SearchProperties(t))
    n = length(t) - 1
    h = vcat(0, map(k -> t[k + 1] - t[k], 1:(length(t) - 1)), 0)
    dl = vcat(h[2:n], zero(eltype(h)))
    d_tmp = 2 .* (h[1:(n + 1)] .+ h[2:(n + 2)])
    du = vcat(zero(eltype(h)), h[3:(n + 1)])
    tA = Tridiagonal(dl, d_tmp, du)
    d_ = map(
        i -> i == 1 || i == n + 1 ? zeros(eltype(t), size(u[1])) :
            6(u[i + 1] - u[i]) / h[i + 1] - 6(u[i] - u[i - 1]) / h[i],
        1:(n + 1)
    )
    d = transpose(reshape(reduce(hcat, d_), :, n + 1))
    z_ = reshape(transpose(_spline_solve(tA, d)), size(u[1])..., :)
    z = [convert(eltype(u), z_s) for z_s in eachslice(z_, dims = ndims(z_))]

    p = CubicSplineParameterCache(u, h, z, cache_parameters)
    A = CubicSpline(
        u, t, nothing, p, h[1:(n + 1)], z, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
    I = cumulative_integral(A, Val(cache_parameters))
    return CubicSpline(
        u, t, I, p, h[1:(n + 1)], z, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
end

"""
    BSplineInterpolation(u, t, d, knotVecType; extrapolation::ExtrapolationType.T = ExtrapolationType.None, extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None)

It is a B-spline interpolation of degree `d` that passes through all data points. The knot vector
is constructed directly from the data sites `t`, and basis functions are evaluated directly at `t`
values (no reparameterization). For more information, refer to de Boor's "A Practical Guide to Splines".
Extrapolation is a constant polynomial of the end points on each side.

# Arguments

  - `u`: data points.
  - `t`: time points.
  - `d`: degree of the piecewise polynomial.
  - `knotVecType`: symbol to knot vector, `:Uniform` for uniform knot vector, `:Average` for average spaced knot vector.
    `:Average` is the appropriate choice for interpolation. `:Uniform` spaces the interior knots inconsistently with
    the data sites, which makes the collocation system exponentially ill-conditioned in the number of points for
    `d >= 3`; constructing such an interpolation warns, and the result may deviate from the data by orders of
    magnitude between the data points even though it still passes through them.

# Keywords

  - `extrapolation`: The extrapolation type applied left and right of the data. Possible options
    are `ExtrapolationType.None` (default), `ExtrapolationType.Constant`, `ExtrapolationType.Linear`
    `ExtrapolationType.Extension`, `ExtrapolationType.Periodic` and `ExtrapolationType.Reflective`.
  - `extrapolation_left`: The extrapolation type applied left of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `extrapolation_right`: The extrapolation type applied right of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `search_properties`: a pre-built `FindFirstFunctions.SearchProperties` for `t`, used
    to skip the construction-time knot probe or override its result (e.g. built with
    `is_uniform = true`). Defaults to `nothing`, which probes `t` automatically.
  - `cache_search`: accepted for consistency with the other interpolation types.
    `BSplineInterpolation` evaluation keeps no search state, so it has no effect. Defaults to `true`.

# Examples

```julia
using DataInterpolations

A = BSplineInterpolation([1.0, 4.0, 9.0, 16.0], [1.0, 2.0, 3.0, 4.0], 2, :Average)
A(2.5)
```
"""
struct BSplineInterpolation{uType, tType, kType, cType, scType, T, propsType} <:
    AbstractInterpolation{T}
    u::uType
    t::tType
    d::Int    # degree
    k::kType  # knot vector
    c::cType  # control points
    sc::scType  # Spline coefficients (preallocated memory)
    knotVecType::Symbol
    extrapolation_left::ExtrapolationType.T
    extrapolation_right::ExtrapolationType.T
    iguesser::Guesser{tType}
    t_props::propsType
    kind::FindFirstFunctions.StrategyKind
    cache_search::Bool
    function BSplineInterpolation(
            u,
            t,
            d,
            k,
            c,
            sc,
            knotVecType,
            extrapolation_left,
            extrapolation_right,
            t_props,
            cache_search = true,
        )
        kind = _resolve_strategy_kind(t, t_props)
        return new{
            typeof(u), typeof(t), typeof(k),
            typeof(c), typeof(sc), eltype(u), typeof(t_props),
        }(
            u,
            t,
            d,
            k,
            c,
            sc,
            knotVecType,
            extrapolation_left,
            extrapolation_right,
            Guesser(t),
            t_props,
            kind,
            cache_search
        )
    end
end

function BSplineInterpolation(
        u::AbstractVector, t, d, knotVecType;
        extrapolation::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None,
        search_properties::Union{Nothing, FindFirstFunctions.SearchProperties} = nothing,
        cache_search::Bool = true
    )
    extrapolation_left,
        extrapolation_right = munge_extrapolation(
        extrapolation, extrapolation_left, extrapolation_right
    )
    u, t = munge_data(u, t)
    t_props = something(search_properties, FindFirstFunctions.SearchProperties(t))
    n = length(t)
    n < d + 1 && throw(ArgumentError("BSplineInterpolation needs at least d + 1, i.e. $(d + 1) points."))
    d ≥ BSPLINE_STACK_MAXLEN &&
        error("BSplineInterpolation supports degree d < $(BSPLINE_STACK_MAXLEN); got d = $d.")
    k = zeros(eltype(t), n + d + 1)
    # Clamped knot vector endpoints
    for i in 1:(d + 1)
        k[i] = t[1]
        k[n + i] = t[end]
    end
    if knotVecType == :Uniform
        # Uniformly spaced interior knots. Spacing is `1/(n - d)` against a data site
        # spacing of `1/(n - 1)`, so the collocation pairing drifts by up to `(d - 1)/2`
        # knot spans; past half a span the system is exponentially ill-conditioned in
        # `n`, which rules this choice out for interpolation at `d >= 3` (#567).
        for i in (d + 2):n
            k[i] = t[1] + (i - d - 1) // (n - d) * (t[end] - t[1])
        end
    elseif knotVecType == :Average
        # Average (de Boor) interior knots, generalized for all d >= 0
        # using max(d, 1) to handle d = 0 (places knots at data sites)
        denom = max(d, 1)
        for j in 1:(n - d - 1)
            k[d + 1 + j] = sum(t[(j + 1):(j + denom)]) / denom
        end
    end
    # control points
    sc = zeros(eltype(t), n, n)
    spline_coefficients!(sc, d, k, t)
    F = bspline_collocation_factorization(sc, n, d, knotVecType)
    # `reshape`, not `u[:, :]`: the latter needs cartesian indexing, unsupported by Symbolics.Arr.
    c = vec(F \ reshape(u, :, 1))
    sc = zeros(eltype(t), n)
    return BSplineInterpolation(
        u, t, d, k, c, sc, knotVecType,
        extrapolation_left, extrapolation_right, t_props, cache_search
    )
end

function BSplineInterpolation(
        u::AbstractVector{<:AbstractVector{T}}, t, d, knotVecType;
        extrapolation::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None,
        search_properties::Union{Nothing, FindFirstFunctions.SearchProperties} = nothing,
        cache_search::Bool = true
    ) where {T}
    extrapolation_left,
        extrapolation_right = munge_extrapolation(
        extrapolation, extrapolation_left, extrapolation_right
    )
    u, t = munge_data(u, t)
    t_props = something(search_properties, FindFirstFunctions.SearchProperties(t))
    n = length(t)
    n < d + 1 && throw(ArgumentError("BSplineInterpolation needs at least d + 1, i.e. $(d + 1) points."))
    d ≥ BSPLINE_STACK_MAXLEN &&
        error("BSplineInterpolation supports degree d < $(BSPLINE_STACK_MAXLEN); got d = $d.")
    k = zeros(eltype(t), n + d + 1)
    # Clamped knot vector endpoints
    for i in 1:(d + 1)
        k[i] = t[1]
        k[n + i] = t[end]
    end
    if knotVecType == :Uniform
        # Uniformly spaced interior knots
        for i in (d + 2):n
            k[i] = t[1] + (i - d - 1) // (n - d) * (t[end] - t[1])
        end
    elseif knotVecType == :Average
        # Average (de Boor) interior knots, generalized for all d >= 0
        # using max(d, 1) to handle d = 0 (places knots at data sites)
        denom = max(d, 1)
        for j in 1:(n - d - 1)
            k[d + 1 + j] = sum(t[(j + 1):(j + denom)]) / denom
        end
    end
    # control points
    sc = zeros(eltype(t), n, n)
    spline_coefficients!(sc, d, k, t)
    c = (sc \ reduce(hcat, u)')'
    c = collect(eachcol(c))
    sc = zeros(eltype(t), n)
    return BSplineInterpolation(
        u, t, d, k, c, sc, knotVecType,
        extrapolation_left, extrapolation_right, t_props, cache_search
    )
end

function BSplineInterpolation(
        u::AbstractArray, t, d, knotVecType;
        extrapolation::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None,
        search_properties::Union{Nothing, FindFirstFunctions.SearchProperties} = nothing,
        cache_search::Bool = true,
    )
    extrapolation_left,
        extrapolation_right = munge_extrapolation(
        extrapolation, extrapolation_left, extrapolation_right
    )
    u, t = munge_data(u, t)
    t_props = something(search_properties, FindFirstFunctions.SearchProperties(t))
    n = length(t)
    n < d + 1 && throw(ArgumentError("BSplineInterpolation needs at least d + 1, i.e. $(d + 1) points."))
    d ≥ BSPLINE_STACK_MAXLEN &&
        error("BSplineInterpolation supports degree d < $(BSPLINE_STACK_MAXLEN); got d = $d.")
    k = zeros(eltype(t), n + d + 1)
    # Clamped knot vector endpoints
    for i in 1:(d + 1)
        k[i] = t[1]
        k[n + i] = t[end]
    end
    if knotVecType == :Uniform
        # Uniformly spaced interior knots. Spacing is `1/(n - d)` against a data site
        # spacing of `1/(n - 1)`, so the collocation pairing drifts by up to `(d - 1)/2`
        # knot spans; past half a span the system is exponentially ill-conditioned in
        # `n`, which rules this choice out for interpolation at `d >= 3` (#567).
        for i in (d + 2):n
            k[i] = t[1] + (i - d - 1) // (n - d) * (t[end] - t[1])
        end
    elseif knotVecType == :Average
        # Average (de Boor) interior knots, generalized for all d >= 0
        denom = max(d, 1)
        for j in 1:(n - d - 1)
            k[d + 1 + j] = sum(t[(j + 1):(j + denom)]) / denom
        end
    end
    # control points
    sc = zeros(eltype(t), n, n)
    spline_coefficients!(sc, d, k, t)
    F = bspline_collocation_factorization(sc, n, d, knotVecType)
    c = (F \ reshape(u, prod(size(u)[1:(end - 1)]), :)')'
    c = reshape(c, size(u)...)
    sc = zeros(eltype(t), n)
    return BSplineInterpolation(
        u, t, d, k, c, sc, knotVecType,
        extrapolation_left, extrapolation_right, t_props, cache_search
    )
end

"""
    BSplineApprox(u, t, d, h, knotVecType; extrapolation::ExtrapolationType.T = ExtrapolationType.None, extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None)

It is a regression based B-spline. The argument choices are the same as the `BSplineInterpolation`, with the additional parameter `h < length(t)` which is the number of control points to use, with smaller `h` indicating more smoothing.
Extrapolation is a constant polynomial of the end points on each side.

# Arguments

  - `u`: data points.
  - `t`: time points.
  - `d`: degree of the piecewise polynomial.
  - `h`: number of control points to use.
  - `knotVecType`: symbol to knot vector, `:Uniform` for uniform knot vector, `:Average` for average spaced knot vector.

# Keywords

  - `extrapolation`: The extrapolation type applied left and right of the data. Possible options
    are `ExtrapolationType.None` (default), `ExtrapolationType.Constant`, `ExtrapolationType.Linear`
    `ExtrapolationType.Extension`, `ExtrapolationType.Periodic` and `ExtrapolationType.Reflective`.
  - `extrapolation_left`: The extrapolation type applied left of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `extrapolation_right`: The extrapolation type applied right of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `search_properties`: a pre-built `FindFirstFunctions.SearchProperties` for `t`, used
    to skip the construction-time knot probe or override its result (e.g. built with
    `is_uniform = true`). Defaults to `nothing`, which probes `t` automatically.
  - `cache_search`: accepted for consistency with the other interpolation types.
    `BSplineApprox` evaluation keeps no search state, so it has no effect. Defaults to `true`.

# Examples

```julia
using DataInterpolations

A = BSplineApprox([1.0, 4.0, 9.0, 16.0], [1.0, 2.0, 3.0, 4.0], 2, 3, :Average)
A(2.5)
```
"""
struct BSplineApprox{
        uType, tType, kType, cType, scType, T, propsType,
    } <:
    AbstractInterpolation{T}
    u::uType
    t::tType
    d::Int    # degree
    h::Int    # number of control points (n => h >= d >= 1)
    k::kType  # knot vector
    c::cType  # control points
    sc::scType  # Spline coefficients (preallocated memory)
    knotVecType::Symbol
    extrapolation_left::ExtrapolationType.T
    extrapolation_right::ExtrapolationType.T
    iguesser::Guesser{tType}
    t_props::propsType
    kind::FindFirstFunctions.StrategyKind
    cache_search::Bool
    function BSplineApprox(
            u,
            t,
            d,
            h,
            k,
            c,
            sc,
            knotVecType,
            extrapolation_left,
            extrapolation_right,
            t_props,
            cache_search = true,
        )
        kind = _resolve_strategy_kind(t, t_props)
        return new{
            typeof(u), typeof(t), typeof(k),
            typeof(c), typeof(sc), eltype(u), typeof(t_props),
        }(
            u,
            t,
            d,
            h,
            k,
            c,
            sc,
            knotVecType,
            extrapolation_left,
            extrapolation_right,
            Guesser(t),
            t_props,
            kind,
            cache_search
        )
    end
end

function BSplineApprox(
        u::AbstractVector, t, d, h, knotVecType;
        extrapolation::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None,
        search_properties::Union{Nothing, FindFirstFunctions.SearchProperties} = nothing,
        cache_search::Bool = true
    )
    extrapolation_left,
        extrapolation_right = munge_extrapolation(
        extrapolation, extrapolation_left, extrapolation_right
    )
    u, t = munge_data(u, t)
    t_props = something(search_properties, FindFirstFunctions.SearchProperties(t))
    n = length(t)
    h < d + 1 && throw(ArgumentError("BSplineApprox needs at least d + 1, i.e. $(d + 1) control points."))
    d ≥ BSPLINE_STACK_MAXLEN &&
        error("BSplineApprox supports degree d < $(BSPLINE_STACK_MAXLEN); got d = $d.")
    k = zeros(eltype(t), h + d + 1)
    # Clamped knot vector endpoints
    for i in 1:(d + 1)
        k[i] = t[1]
        k[h + i] = t[end]
    end
    if knotVecType == :Uniform
        # Uniformly spaced interior knots
        for i in (d + 2):h
            k[i] = t[1] + (i - d - 1) // (h - d) * (t[end] - t[1])
        end
    elseif knotVecType == :Average
        # Knot placement using Piegl-Tiller method for approximation
        denom = max(d, 1)
        delta = n / (h - denom + 1)
        for j in 1:(h - d - 1)
            frac = j * delta
            i = min(floor(Int, frac), n - 1)
            alpha = frac - i
            k[d + 1 + j] = (1 - alpha) * t[i] + alpha * t[i + 1]
        end
    end
    # control points
    c = zeros(eltype(u), h)
    c[1] = u[1]
    c[end] = u[end]
    q = zeros(eltype(u), n)
    sc = zeros(eltype(t), n, h)
    for i in 1:n
        spline_coefficients!(view(sc, i, :), d, k, t[i])
    end
    for k in 2:(n - 1)
        q[k] = u[k] - sc[k, 1] * u[1] - sc[k, h] * u[end]
    end
    Q = Matrix{eltype(u)}(undef, h - 2, 1)
    for i in 2:(h - 1)
        s = 0.0
        for k in 2:(n - 1)
            s += sc[k, i] * q[k]
        end
        Q[i - 1] = s
    end
    sc = sc[2:(end - 1), 2:(h - 1)]
    M = transpose(sc) * sc
    P = M \ Q
    c[2:(end - 1)] .= vec(P)
    sc = zeros(eltype(t), h)
    return BSplineApprox(
        u, t, d, h, k, c, sc, knotVecType,
        extrapolation_left, extrapolation_right, t_props, cache_search
    )
end

function BSplineApprox(
        u::AbstractVector{<:AbstractVector{T}}, t, d, h, knotVecType;
        extrapolation::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None,
        search_properties::Union{Nothing, FindFirstFunctions.SearchProperties} = nothing,
        cache_search::Bool = true
    ) where {T}
    extrapolation_left,
        extrapolation_right = munge_extrapolation(
        extrapolation, extrapolation_left, extrapolation_right
    )
    u, t = munge_data(u, t)
    t_props = something(search_properties, FindFirstFunctions.SearchProperties(t))
    n = length(t)
    h < d + 1 && throw(ArgumentError("BSplineApprox needs at least d + 1, i.e. $(d + 1) control points."))
    d ≥ BSPLINE_STACK_MAXLEN &&
        error("BSplineApprox supports degree d < $(BSPLINE_STACK_MAXLEN); got d = $d.")
    dim = length(u[1])
    k = zeros(eltype(t), h + d + 1)
    # Clamped knot vector endpoints
    for i in 1:(d + 1)
        k[i] = t[1]
        k[h + i] = t[end]
    end
    if knotVecType == :Uniform
        # Uniformly spaced interior knots
        for i in (d + 2):h
            k[i] = t[1] + (i - d - 1) // (h - d) * (t[end] - t[1])
        end
    elseif knotVecType == :Average
        # Knot placement using Piegl-Tiller method for approximation
        denom = max(d, 1)
        delta = n / (h - denom + 1)
        for j in 1:(h - d - 1)
            frac = j * delta
            i = min(floor(Int, frac), n - 1)
            alpha = frac - i
            k[d + 1 + j] = (1 - alpha) * t[i] + alpha * t[i + 1]
        end
    end
    # control points
    c = zeros(T, dim, h)
    c[:, 1] = u[1]
    c[:, end] = u[end]
    q = zeros(T, dim, n)
    sc = zeros(eltype(t), n, h)
    for i in 1:n
        spline_coefficients!(view(sc, i, :), d, k, t[i])
    end
    for k in 2:(n - 1)
        q[:, k] = u[k] - sc[k, 1] * u[1] - sc[k, h] * u[end]
    end
    Q = Matrix{T}(undef, dim, h - 2)
    for i in 2:(h - 1)
        s = zeros(T, dim)
        for k in 2:(n - 1)
            s = s + sc[k, i] .* q[:, k]
        end
        Q[:, i - 1] = s
    end
    sc = sc[2:(end - 1), 2:(h - 1)]
    M = transpose(sc) * sc
    P = (M \ Q')'
    c[:, 2:(end - 1)] = P
    c = collect(eachcol(c))
    sc = zeros(eltype(t), h)
    return BSplineApprox(
        u, t, d, h, k, c, sc, knotVecType,
        extrapolation_left, extrapolation_right, t_props, cache_search
    )
end

function BSplineApprox(
        u::AbstractArray{T, N}, t, d, h, knotVecType;
        extrapolation::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None,
        search_properties::Union{Nothing, FindFirstFunctions.SearchProperties} = nothing,
        cache_search::Bool = true,
    ) where {T, N}
    extrapolation_left,
        extrapolation_right = munge_extrapolation(
        extrapolation, extrapolation_left, extrapolation_right
    )
    u, t = munge_data(u, t)
    t_props = something(search_properties, FindFirstFunctions.SearchProperties(t))
    n = length(t)
    h < d + 1 && throw(ArgumentError("BSplineApprox needs at least d + 1, i.e. $(d + 1) control points."))
    d ≥ BSPLINE_STACK_MAXLEN &&
        error("BSplineApprox supports degree d < $(BSPLINE_STACK_MAXLEN); got d = $d.")
    k = zeros(eltype(t), h + d + 1)
    ax_u = axes(u)[1:(end - 1)]
    # Clamped knot vector endpoints
    for i in 1:(d + 1)
        k[i] = t[1]
        k[h + i] = t[end]
    end
    if knotVecType == :Uniform
        # Uniformly spaced interior knots
        for i in (d + 2):h
            k[i] = t[1] + (i - d - 1) // (h - d) * (t[end] - t[1])
        end
    elseif knotVecType == :Average
        # Knot placement using Piegl-Tiller method for approximation
        denom = max(d, 1)
        delta = n / (h - denom + 1)
        for j in 1:(h - d - 1)
            frac = j * delta
            i = min(floor(Int, frac), n - 1)
            alpha = frac - i
            k[d + 1 + j] = (1 - alpha) * t[i] + alpha * t[i + 1]
        end
    end
    # control points
    c = zeros(eltype(u), size(u)[1:(end - 1)]..., h)
    c[ax_u..., 1] = u[ax_u..., 1]
    c[ax_u..., end] = u[ax_u..., end]
    q = zeros(eltype(u), size(u)[1:(end - 1)]..., n)
    sc = zeros(eltype(t), n, h)
    for i in 1:n
        spline_coefficients!(view(sc, i, :), d, k, t[i])
    end
    for k in 2:(n - 1)
        q[
            ax_u...,
            k,
        ] = u[ax_u..., k] - sc[k, 1] * u[ax_u..., 1] -
            sc[k, h] * u[ax_u..., end]
    end
    Q = Array{T, N}(undef, size(u)[1:(end - 1)]..., h - 2)
    for i in 2:(h - 1)
        s = zeros(eltype(sc), size(u)[1:(end - 1)]...)
        for k in 2:(n - 1)
            s = s + sc[k, i] * q[ax_u..., k]
        end
        Q[ax_u..., i - 1] = s
    end
    sc = sc[2:(end - 1), 2:(h - 1)]
    M = transpose(sc) * sc
    Q = reshape(Q, prod(size(u)[1:(end - 1)]), :)
    P = (M \ Q')'
    P = reshape(P, size(u)[1:(end - 1)]..., :)
    c[ax_u..., 2:(end - 1)] = P
    sc = zeros(eltype(t), h)
    return BSplineApprox(
        u, t, d, h, k, c, sc, knotVecType,
        extrapolation_left, extrapolation_right, t_props, cache_search
    )
end
"""
    CubicHermiteSpline(du, u, t; extrapolation::ExtrapolationType.T = ExtrapolationType.None, extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None, cache_parameters = false)

It is a Cubic Hermite interpolation, which is a piece-wise third degree polynomial such that the value and the first derivative are equal to given values in the data points.

# Arguments

  - `du`: the derivative at the data points.
  - `u`: data points.
  - `t`: time points.

# Keywords

  - `extrapolation`: The extrapolation type applied left and right of the data. Possible options
    are `ExtrapolationType.None` (default), `ExtrapolationType.Constant`, `ExtrapolationType.Linear`
    `ExtrapolationType.Extension`, `ExtrapolationType.Periodic` and `ExtrapolationType.Reflective`.
  - `extrapolation_left`: The extrapolation type applied left of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `extrapolation_right`: The extrapolation type applied right of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `cache_parameters`: precompute parameters at initialization for faster interpolation computations. Note: if activated, `u` and `t` should not be modified. Defaults to `false`.
  - `search_properties`: a pre-built `FindFirstFunctions.SearchProperties` for `t`, used
    to skip the construction-time knot probe or override its result (e.g. built with
    `is_uniform = true`). Defaults to `nothing`, which probes `t` automatically.
  - `cache_search`: start each lookup from the interval found by the previous one. This
    speeds up correlated (e.g. increasing) queries, but every evaluation then writes to the
    interpolation. Set to `false` so that evaluation writes nothing, e.g. to share one
    interpolation across threads; lookups on irregular knots then use a binary search.
    Defaults to `true`.

# Examples

```julia
using DataInterpolations

A = CubicHermiteSpline([2.0, 4.0, 6.0], [1.0, 4.0, 9.0], [1.0, 2.0, 3.0])
A(2.5)
```
"""
struct CubicHermiteSpline{
        uType, tType, IType, duType, pCacheType, T, propsType,
    } <:
    AbstractInterpolation{T}
    du::duType
    u::uType
    t::tType
    I::IType
    p::pCacheType
    extrapolation_left::ExtrapolationType.T
    extrapolation_right::ExtrapolationType.T
    iguesser::Guesser{tType}
    t_props::propsType
    kind::FindFirstFunctions.StrategyKind
    cache_parameters::Bool
    cache_search::Bool
    function CubicHermiteSpline(
            du, u, t, I, p, extrapolation_left, extrapolation_right,
            cache_parameters, t_props, cache_search = true
        )
        kind = _resolve_strategy_kind(t, t_props)
        return new{
            typeof(u), typeof(t), typeof(I), typeof(du),
            typeof(p), eltype(u), typeof(t_props),
        }(
            du, u, t, I, p, extrapolation_left, extrapolation_right,
            Guesser(t), t_props, kind, cache_parameters, cache_search
        )
    end
end

Base.@constprop :aggressive function CubicHermiteSpline(
        du, u, t; extrapolation::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None,
        cache_parameters = false,
        search_properties::Union{Nothing, FindFirstFunctions.SearchProperties} = nothing,
        cache_search::Bool = true
    )
    @assert length(u) == length(du) "Length of `u` is not equal to length of `du`."
    extrapolation_left,
        extrapolation_right = munge_extrapolation(
        extrapolation, extrapolation_left, extrapolation_right
    )
    u, t = munge_data(u, t)
    check_no_duplicate_t(CubicHermiteSpline, t)
    check_min_length(CubicHermiteSpline, t)
    t_props = something(search_properties, FindFirstFunctions.SearchProperties(t))
    p = CubicHermiteParameterCache(du, u, t, cache_parameters)
    A = CubicHermiteSpline(
        du, u, t, nothing, p, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
    I = cumulative_integral(A, Val(cache_parameters))
    return CubicHermiteSpline(
        du, u, t, I, p, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
end

"""
    PCHIPInterpolation(u, t; extrapolation::ExtrapolationType.T = ExtrapolationType.None, extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None)

It is a PCHIP Interpolation, which is a type of [`CubicHermiteSpline`](@ref) where the derivative values `du` are derived from the input data
in such a way that the interpolation never overshoots the data. See [here](https://www.mathworks.com/content/dam/mathworks/mathworks-dot-com/moler/interp.pdf),
section 3.4 for more details.

# Arguments

  - `u`: data points.
  - `t`: time points.

# Keywords

  - `extrapolation`: The extrapolation type applied left and right of the data. Possible options
    are `ExtrapolationType.None` (default), `ExtrapolationType.Constant`, `ExtrapolationType.Linear`
    `ExtrapolationType.Extension`, `ExtrapolationType.Periodic` and `ExtrapolationType.Reflective`.
  - `extrapolation_left`: The extrapolation type applied left of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `extrapolation_right`: The extrapolation type applied right of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `cache_parameters`: precompute parameters at initialization for faster interpolation computations. Note: if activated, `u` and `t` should not be modified. Defaults to `false`.
  - `search_properties`: a pre-built `FindFirstFunctions.SearchProperties` for `t`, used
    to skip the construction-time knot probe or override its result (e.g. built with
    `is_uniform = true`). Defaults to `nothing`, which probes `t` automatically.
  - `cache_search`: start each lookup from the interval found by the previous one. This
    speeds up correlated (e.g. increasing) queries, but every evaluation then writes to the
    interpolation. Set to `false` so that evaluation writes nothing, e.g. to share one
    interpolation across threads; lookups on irregular knots then use a binary search.
    Defaults to `true`.

# Examples

```julia
using DataInterpolations

A = PCHIPInterpolation([1.0, 4.0, 9.0, 16.0], [1.0, 2.0, 3.0, 4.0])
A(2.5)
```
"""
function PCHIPInterpolation(u, t; kwargs...)
    u, t = munge_data(u, t)
    # Checked directly (rather than relying on the delegated `CubicHermiteSpline`
    # construction below) so the error names `PCHIPInterpolation`, and fires before
    # `du_PCHIP` runs rather than after.
    check_no_duplicate_t(:PCHIPInterpolation, t)
    # `du_PCHIP`'s edge-case slope formula needs a neighbor on both sides of each
    # endpoint, so at least 3 points (unlike the underlying `CubicHermiteSpline`,
    # which only needs 2 since its `du` is supplied directly, not derived from `u`).
    check_min_length(:PCHIPInterpolation, 3, t)
    du = du_PCHIP(u, t)
    return CubicHermiteSpline(du, u, t; kwargs...)
end

"""
    MonotonicMakimaInterpolation(u, t; extrapolation::ExtrapolationType.T = ExtrapolationType.None, extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None, cache_parameters = false)

A shape-preserving variant of the modified Akima (makima) interpolation. It is a
[`CubicHermiteSpline`](@ref) whose derivative values `du` are the makima slopes of
[`AkimaInterpolation`](@ref) with `modified = true`, passed through a Fritsch–Carlson
monotonicity limiter. On every segment where the data is monotone the interpolant is
monotone, it never overshoots the data (local extrema of the interpolant are at data
points), and flat segments of the data stay flat. Where steps 2 and 3 below leave the
slopes unchanged, the interpolant matches `AkimaInterpolation(u, t; modified = true)`
mathematically; mixed input precisions can lead to different rounding.

With secants `s_k = (u[k + 1] - u[k]) / (t[k + 1] - t[k])`, the slope `d_i` at knot `i` is
computed in three steps:

 1. **Makima slopes.** `d_i = (w₁ s_{i-1} + w₂ s_i) / (w₁ + w₂)` with
    `w₁ = |s_{i+1} - s_i| + |s_{i+1} + s_i| / 2` and
    `w₂ = |s_{i-1} - s_{i-2}| + |s_{i-1} + s_{i-2}| / 2`. Missing secants at the ends are
    linearly extrapolated (`s_0 = 2s_1 - s_2`, `s_{-1} = 2s_0 - s_1` and the mirror image on
    the right), and `d_i = 0` when `w₁ = w₂ = 0` (the adjacent secants are then both 0).
    These are exactly the slopes of `AkimaInterpolation(u, t; modified = true)`, including
    its fallback to the mean of the adjacent secants when both weights are negligible
    compared with the largest weight.
 2. **Sign pass.** `d_i` is set to `0` if its sign differs from the sign of an adjacent
    secant (`s_{i-1}` or `s_i`; only one of them at the end points), or if an adjacent
    secant is `0`. Local extrema of the data and flat segments therefore get zero slopes.
 3. **Square Fritsch–Carlson limiter.** For each segment `k` with `s_k ≠ 0`, processed
    from left to right, let `α = d_k / s_k` and `β = d_{k+1} / s_k` (both `≥ 0` after
    step 2). If `max(α, β) > 3`, both end slopes of the segment are multiplied by the
    same factor `τ = 3 / max(α, β)`, i.e. `(α, β)` is projected radially onto the boundary
    of the square `[0, 3]²`, keeping the ratio `α : β`. In floating point the larger
    scaled slope is `3 s_k` up to rounding (within a few ulps), not exactly `3 s_k`. A
    slope shared with the previous segment can only shrink (`τ ≤ 1`), so all segments end
    up inside the square, up to that rounding.

References:

  - F. N. Fritsch and R. E. Carlson, "Monotone Piecewise Cubic Interpolation",
    SIAM J. Numer. Anal. 17(2), 238–246 (1980), doi:10.1137/0717021.
  - C. Moler, "Makima Piecewise Cubic Interpolation", [https://blogs.mathworks.com/cleve/2019/04/29/makima-piecewise-cubic-interpolation/](https://blogs.mathworks.com/cleve/2019/04/29/makima-piecewise-cubic-interpolation/).

With 2 data points the interpolant is the straight line through them.

# Arguments

  - `u`: data points.
  - `t`: time points.

# Keywords

  - `extrapolation`: The extrapolation type applied left and right of the data. Possible options
    are `ExtrapolationType.None` (default), `ExtrapolationType.Constant`, `ExtrapolationType.Linear`
    `ExtrapolationType.Extension`, `ExtrapolationType.Periodic` and `ExtrapolationType.Reflective`.
  - `extrapolation_left`: The extrapolation type applied left of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `extrapolation_right`: The extrapolation type applied right of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `cache_parameters`: precompute parameters at initialization for faster interpolation computations. Note: if activated, `u` and `t` should not be modified. Defaults to `false`.
  - `search_properties`: a pre-built `FindFirstFunctions.SearchProperties` for `t`,
    overriding the detected properties (e.g. built with `is_uniform = true`).
    Defaults to `nothing`.

# Examples

```julia
using DataInterpolations

u = [0.0, 0.0, 0.01, 10.0, 10.0, 10.0]
t = [0.0, 1.0, 2.0, 2.05, 3.0, 4.0]
A = MonotonicMakimaInterpolation(u, t)
A(0.5) # 0.0, whereas makima undershoots to about -0.00047 here
```
"""
function MonotonicMakimaInterpolation(u, t; kwargs...)
    u, t = munge_data(u, t)
    # Checked here (rather than in the delegated `CubicHermiteSpline` constructor) so the
    # error names `MonotonicMakimaInterpolation` and fires before the slopes are computed.
    check_no_duplicate_t(:MonotonicMakimaInterpolation, t)
    check_min_length(:MonotonicMakimaInterpolation, 2, t)
    du = du_monotonic_makima(u, t)
    return CubicHermiteSpline(du, u, t; kwargs...)
end

"""
    QuinticHermiteSpline(ddu, du, u, t; extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None)

It is a Quintic Hermite interpolation, which is a piece-wise fifth degree polynomial such that the value and the first and second derivative are equal to given values in the data points.

# Arguments

  - `ddu`: the second derivative at the data points.
  - `du`: the derivative at the data points.
  - `u`: data points.
  - `t`: time points.

# Keywords

  - `extrapolation`: The extrapolation type applied left and right of the data. Possible options
    are `ExtrapolationType.None` (default), `ExtrapolationType.Constant`, `ExtrapolationType.Linear`
    `ExtrapolationType.Extension`, `ExtrapolationType.Periodic` and `ExtrapolationType.Reflective`.
  - `extrapolation_left`: The extrapolation type applied left of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `extrapolation_right`: The extrapolation type applied right of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `cache_parameters`: precompute parameters at initialization for faster interpolation computations. Note: if activated, `u` and `t` should not be modified. Defaults to `false`.
  - `search_properties`: a pre-built `FindFirstFunctions.SearchProperties` for `t`, used
    to skip the construction-time knot probe or override its result (e.g. built with
    `is_uniform = true`). Defaults to `nothing`, which probes `t` automatically.
  - `cache_search`: start each lookup from the interval found by the previous one. This
    speeds up correlated (e.g. increasing) queries, but every evaluation then writes to the
    interpolation. Set to `false` so that evaluation writes nothing, e.g. to share one
    interpolation across threads; lookups on irregular knots then use a binary search.
    Defaults to `true`.

# Examples

```julia
using DataInterpolations

A = QuinticHermiteSpline(
    [0.0, 0.0, 0.0], [2.0, 4.0, 6.0], [1.0, 4.0, 9.0], [1.0, 2.0, 3.0],
)
A(2.5)
```
"""
struct QuinticHermiteSpline{
        uType, tType, IType, duType, dduType, pCacheType, T, propsType,
    } <:
    AbstractInterpolation{T}
    ddu::dduType
    du::duType
    u::uType
    t::tType
    I::IType
    p::pCacheType
    extrapolation_left::ExtrapolationType.T
    extrapolation_right::ExtrapolationType.T
    iguesser::Guesser{tType}
    t_props::propsType
    kind::FindFirstFunctions.StrategyKind
    cache_parameters::Bool
    cache_search::Bool
    function QuinticHermiteSpline(
            ddu, du, u, t, I, p, extrapolation_left,
            extrapolation_right, cache_parameters, t_props, cache_search = true
        )
        kind = _resolve_strategy_kind(t, t_props)
        return new{
            typeof(u), typeof(t), typeof(I), typeof(du),
            typeof(ddu), typeof(p), eltype(u), typeof(t_props),
        }(
            ddu, du, u, t, I, p, extrapolation_left, extrapolation_right,
            Guesser(t), t_props, kind, cache_parameters, cache_search
        )
    end
end

Base.@constprop :aggressive function QuinticHermiteSpline(
        ddu, du, u, t; extrapolation::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None,
        cache_parameters = false,
        search_properties::Union{Nothing, FindFirstFunctions.SearchProperties} = nothing,
        cache_search::Bool = true
    )
    @assert length(u) == length(du) == length(ddu) "Length of `u` is not equal to length of `du` or `ddu`."
    extrapolation_left,
        extrapolation_right = munge_extrapolation(
        extrapolation, extrapolation_left, extrapolation_right
    )
    u, t = munge_data(u, t)
    check_no_duplicate_t(QuinticHermiteSpline, t)
    check_min_length(QuinticHermiteSpline, t)
    t_props = something(search_properties, FindFirstFunctions.SearchProperties(t))
    p = QuinticHermiteParameterCache(ddu, du, u, t, cache_parameters)
    A = QuinticHermiteSpline(
        ddu, du, u, t, nothing, p, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
    I = cumulative_integral(A, Val(cache_parameters))
    return QuinticHermiteSpline(
        ddu, du, u, t, I, p, extrapolation_left,
        extrapolation_right, cache_parameters, t_props, cache_search
    )
end

struct SmoothArcLengthInterpolation{
        uType, tType, IType, P, D, S <: Union{AbstractInterpolation, Nothing},
        T, propsType,
    } <:
    AbstractInterpolation{T}
    u::uType
    t::tType
    d::Matrix{D}
    shape_itp::S
    Δt_circle_segment::Vector{P}
    Δt_line_segment::Vector{P}
    center::Matrix{P}
    radius::Vector{P}
    dir_1::Matrix{P}
    dir_2::Matrix{P}
    # short_side_left[i] = true means that the line segment comes after the circle segment
    short_side_left::Vector{Bool}
    I::IType
    p::Nothing
    extrapolation_left::ExtrapolationType.T
    extrapolation_right::ExtrapolationType.T
    iguesser::Guesser{tType}
    t_props::propsType
    kind::FindFirstFunctions.StrategyKind
    cache_parameters::Bool
    cache_search::Bool
    function SmoothArcLengthInterpolation(
            u, t, d, shape_itp, Δt_circle_segment, Δt_line_segment,
            center, radius, dir_1, dir_2, short_side_left,
            I, extrapolation_left, extrapolation_right,
            cache_parameters, t_props, cache_search = true
        )
        kind = _resolve_strategy_kind(t, t_props)
        return new{
            typeof(u), typeof(t), typeof(I), eltype(radius),
            eltype(d), typeof(shape_itp), eltype(u), typeof(t_props),
        }(
            u, t, d, shape_itp, Δt_circle_segment, Δt_line_segment,
            center, radius, dir_1, dir_2, short_side_left,
            I, nothing, extrapolation_left, extrapolation_right,
            Guesser(t), t_props, kind, cache_parameters, cache_search
        )
    end
end

"""
     SmoothArcLengthInterpolation(
        u::AbstractMatrix{U};
        t::Union{AbstractVector, Nothing} = nothing,
        interpolation_type::Type{<:AbstractInterpolation} = QuadraticSpline,
        kwargs...) where {U}

Interpolate in a C¹ smooth way through the data with unit speed by approximating
an interpolation (the shape interpolation) with line segments and circle segments.

# Arguments

  - `u`: The data to be interpolated in matrix form; (ndim, ndata). A `Vector` of
    equal-length `Vector`s (one per data point) is also accepted.

NOTE: With this method it is not possible to pass keyword arguments to the constructor of the shape interpolation.
If you want to do this, construct the shape interpolation yourself and use the
`SmoothArcLengthInterpolation(shape_itp::AbstractInterpolation; kwargs...)` method.

# Keywords

  - `t`: The time points of the shape interpolation. By default given by the cumulative sum of the Euclidean
    distances between the points `u`.
  - `interpolation_type`: The type of the shape interpolation. Defaults to `QuadraticSpline`. Note that
    for the `SmoothArcLengthInterpolation` to be C¹ smooth, the `interpolation_type` must be C¹ smooth as well.
  - `m`: The number of points at which the shape interpolation is evaluated in each interval between time points.
    The `SmoothArcLengthInterpolation` converges to the shape interpolation (in shape) as m → ∞.
  - `extrapolation`: The extrapolation type applied left and right of the data. Possible options
    are `ExtrapolationType.None` (default), `ExtrapolationType.Constant`, `ExtrapolationType.Linear`
    `ExtrapolationType.Extension`, `ExtrapolationType.Periodic` and `ExtrapolationType.Reflective`.
  - `extrapolation_left`: The extrapolation type applied left of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `extrapolation_right`: The extrapolation type applied right of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `search_properties`: a pre-built `FindFirstFunctions.SearchProperties` for `t`, used
    to skip the construction-time knot probe or override its result (e.g. built with
    `is_uniform = true`). Defaults to `nothing`, which probes `t` automatically.
  - `cache_search`: start each lookup from the interval found by the previous one. This
    speeds up correlated (e.g. increasing) queries, but every evaluation then writes to the
    interpolation. Set to `false` so that evaluation writes nothing, e.g. to share one
    interpolation across threads; lookups on irregular knots then use a binary search.
    Defaults to `true`.

# Examples

```julia
using DataInterpolations

u = [0.0 1.0 2.0; 0.0 1.0 0.0]
A = SmoothArcLengthInterpolation(u; m = 4)
A(0.5)
```
"""
function SmoothArcLengthInterpolation(
        u::AbstractMatrix{U};
        t::Union{AbstractVector, Nothing} = nothing,
        interpolation_type::Type{<:AbstractInterpolation} = QuadraticSpline,
        kwargs...
    ) where {U}
    check_min_length(:SmoothArcLengthInterpolation, 2, size(u, 2))
    isnothing(t) || check_no_duplicate_t(:SmoothArcLengthInterpolation, t)
    if isnothing(t)
        # Compute default t based on point distances
        N, n = size(u)
        t = Vector{U}(undef, n)
        t[1] = zero(U)
        Δu = Vector{U}(undef, N)
        for i in 2:n
            @. Δu = u[:, i] - u[:, i - 1]
            t[i] = t[i - 1] + norm(Δu)
        end
    end
    shape_itp = interpolation_type(collect.(eachcol(u)), t)
    return SmoothArcLengthInterpolation(shape_itp; kwargs...)
end

function SmoothArcLengthInterpolation(u::AbstractVector{<:AbstractVector}; kwargs...)
    return SmoothArcLengthInterpolation(reduce(hcat, u); kwargs...)
end

"""
    function SmoothArcLengthInterpolation(
            shape_itp::AbstractInterpolation;
            m::Integer = 2,
            kwargs...)

Approximate the `shape_itp` with a C¹ unit speed interpolation using line segments and circle segments.

# Arguments

  - `shape_itp`: The interpolation to be approximated. Note that
    for the `SmoothArcLengthInterpolation` to be C¹ smooth, the `shape_itp` must be C¹ smooth as well.

# Keywords

  - `m`: The number of points at which the shape interpolation is evaluated in each interval between time points.
    The `SmoothArcLengthInterpolation` converges to the shape interpolation (in shape) as m → ∞.
  - `extrapolation`: The extrapolation type applied left and right of the data. Possible options
    are `ExtrapolationType.None` (default), `ExtrapolationType.Constant`, `ExtrapolationType.Linear`
    `ExtrapolationType.Extension`, `ExtrapolationType.Periodic` and `ExtrapolationType.Reflective`.
  - `extrapolation_left`: The extrapolation type applied left of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `extrapolation_right`: The extrapolation type applied right of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `search_properties`: a pre-built `FindFirstFunctions.SearchProperties` for `t`, used
    to skip the construction-time knot probe or override its result (e.g. built with
    `is_uniform = true`). Defaults to `nothing`, which probes `t` automatically.
  - `cache_search`: start each lookup from the interval found by the previous one. This
    speeds up correlated (e.g. increasing) queries, but every evaluation then writes to the
    interpolation. Set to `false` so that evaluation writes nothing, e.g. to share one
    interpolation across threads; lookups on irregular knots then use a binary search.
    Defaults to `true`.

# Examples

```julia
using DataInterpolations

shape = QuadraticSpline([[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]], [0.0, 1.0, 2.0])
A = SmoothArcLengthInterpolation(shape; m = 4)
A(0.5)
```
"""
function SmoothArcLengthInterpolation(
        shape_itp::AbstractInterpolation;
        m::Integer = 2,
        kwargs...
    )
    (; u, t) = shape_itp
    check_min_length(:SmoothArcLengthInterpolation, 2, length(u))
    T = promote_type(eltype(eltype(u)), eltype(t))

    # Resp. the output dimensionality and the number of data points in the original interpolation
    N = length(first(u))
    n = length(u)

    # Number of points defining the tangent curve of shape_itp
    n_tilde = m * (n - 1) + 1

    # The evaluations of shape_itp
    u_tilde = Matrix{T}(undef, N, n_tilde)
    d_tilde = Matrix{T}(undef, N, n_tilde)

    j = 1

    for i in 1:(n - 1)
        for t_eval in range(t[i], t[i + 1], length = m + 1)[1:(end - 1)]
            u_tilde[:, j] .= shape_itp(t_eval)
            d_tilde[:, j] .= derivative(shape_itp, t_eval)
            normalize!(view(d_tilde, :, j))
            j += 1
        end
    end

    u_tilde[:, end] .= shape_itp(last(t))
    d_tilde[:, end] .= derivative(shape_itp, last(t))
    normalize!(view(d_tilde, :, n_tilde))

    return SmoothArcLengthInterpolation(u_tilde, d_tilde; shape_itp, kwargs...)
end

"""
    function SmoothArcLengthInterpolation(
        u::AbstractMatrix,
        d::AbstractMatrix
        [, make_intersections::Val{<:Bool}];
        shape_itp::Union{AbstractInterpolation, Nothing} = nothing,
        extrapolation::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None,
        cache_parameters::Bool = false)

Make a C¹ smooth unit speed interpolation through the given data with the given tangents using line
segments and circle segments.

# Arguments

  - `u`: The data to be interpolated in matrix form; (ndim, ndata). A `Vector` of
    equal-length `Vector`s (one per data point) is also accepted.
  - `d`: The tangents to the curve in the points `u`. Accepts the same `AbstractMatrix` or
    `Vector` of `Vector`s forms as `u`.
  - `make_intersections`: Whether additional (point, tangent) pairs have to be added in between the provided
    data to ensure that the consecutive (tangent) lines intersect. Defaults to `Val(true)`.

# Keywords

  - `shape_itp`: The interpolation that is being approximated, if one exists. Note that this
    interpolation is not being used; it is just passed along to keep track of where the shape
    of the `SmoothArcLengthInterpolation` originated.
  - `extrapolation`: The extrapolation type applied left and right of the data. Possible options
    are `ExtrapolationType.None` (default), `ExtrapolationType.Constant`, `ExtrapolationType.Linear`
    `ExtrapolationType.Extension`, `ExtrapolationType.Periodic` and `ExtrapolationType.Reflective`.
  - `extrapolation_left`: The extrapolation type applied left of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `extrapolation_right`: The extrapolation type applied right of the data. See `extrapolation` for
    the possible options. This keyword is ignored if `extrapolation != ExtrapolationType.None`.
  - `search_properties`: a pre-built `FindFirstFunctions.SearchProperties` for `t`, used
    to skip the construction-time knot probe or override its result (e.g. built with
    `is_uniform = true`). Defaults to `nothing`, which probes `t` automatically.
  - `cache_search`: start each lookup from the interval found by the previous one. This
    speeds up correlated (e.g. increasing) queries, but every evaluation then writes to the
    interpolation. Set to `false` so that evaluation writes nothing, e.g. to share one
    interpolation across threads; lookups on irregular knots then use a binary search.
    Defaults to `true`.

# Examples

```julia
using DataInterpolations

u = [0.0 1.0 2.0; 0.0 1.0 0.0]
d = [1.0 1.0 1.0; 1.0 0.0 -1.0]
A = SmoothArcLengthInterpolation(u, d)
A(0.5)
```
"""
function SmoothArcLengthInterpolation(
        u::AbstractMatrix,
        d::AbstractMatrix;
        kwargs...
    )
    check_min_length(:SmoothArcLengthInterpolation, 2, size(u, 2))
    return SmoothArcLengthInterpolation(u, d, Val{true}(); kwargs...)
end

function SmoothArcLengthInterpolation(
        u::AbstractVector{<:AbstractVector},
        d::AbstractVector{<:AbstractVector};
        kwargs...
    )
    return SmoothArcLengthInterpolation(reduce(hcat, u), reduce(hcat, d); kwargs...)
end

function SmoothArcLengthInterpolation(
        u::AbstractMatrix,
        d::AbstractMatrix,
        make_intersections::Val{true};
        kwargs...
    )
    N, n = size(u)

    # Number of points in the augmented tangent curve
    n_hat = 2 * n - 1

    # The data defining the augmented tangent curve
    T = promote_type(eltype(eltype(u)), eltype(d))
    u_hat = Matrix{T}(undef, N, n_hat)
    d_hat = Matrix{T}(undef, N, n_hat)

    k = 1
    Δu = Vector{T}(undef, N)
    uⱼ_close_left = Vector{T}(undef, N)
    uⱼ_close_right = Vector{T}(undef, N)
    uⱼ_int = Vector{T}(undef, N)
    uⱼ_int_left = Vector{T}(undef, N)
    uⱼ_int_right = Vector{T}(undef, N)

    for j in 1:(n - 1)
        u_hat[:, k] .= u[:, j]
        d_hat[:, k] .= d[:, j]

        uⱼ, uⱼ₊₁, dⱼ, dⱼ₊₁, d_inner = smooth_arc_length_params_1!(Δu, u, d, j)

        inner_1 = dot(Δu, dⱼ)
        inner_2 = dot(Δu, dⱼ₊₁)
        denom = 1 - d_inner^2
        dⱼ_coef = (inner_1 - d_inner * inner_2) / denom
        dⱼ₊₁_coef = (d_inner * inner_1 - inner_2) / denom

        if !((dⱼ_coef >= 0) && (dⱼ₊₁_coef <= 0))
            error("Some consecutive tangent lines do not converge, consider increasing m.")
        end

        @. uⱼ_close_left = uⱼ + dⱼ_coef * dⱼ
        @. uⱼ_close_right = uⱼ₊₁ +
            dⱼ₊₁_coef * dⱼ₊₁
        @. uⱼ_int = (uⱼ_close_left + uⱼ_close_right) / 2

        # compute δ_star
        δⱼ, _, _ = smooth_arc_length_params_2(uⱼ_int, uⱼ, uⱼ₊₁)
        δⱼ_star = δⱼ * (2 - sqrt(2 + 2 * d_inner)) / (1 - d_inner)

        # Compute the points whose connecting line defines the tangent curve augmenting point
        @. uⱼ_int_left = uⱼ_close_left - δⱼ_star * dⱼ
        @. uⱼ_int_right = uⱼ_close_right + δⱼ_star * dⱼ₊₁

        # Compute tangent curve augmenting point
        uⱼ_plus_half = view(u_hat, :, k + 1)
        dⱼ_plus_half = view(d_hat, :, k + 1)

        @. uⱼ_plus_half = (uⱼ_int_left + uⱼ_int_right) / 2
        @. dⱼ_plus_half = uⱼ_int_right - uⱼ_int_left
        normalize!(dⱼ_plus_half)

        k += 2
    end

    u_hat[:, end] .= u[:, end]
    d_hat[:, end] .= d[:, end]

    return SmoothArcLengthInterpolation(u_hat, d_hat, Val{false}(); kwargs...)
end

function SmoothArcLengthInterpolation(
        u::AbstractMatrix,
        d::AbstractMatrix,
        ::Val{false};
        shape_itp::Union{AbstractInterpolation, Nothing} = nothing,
        extrapolation::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_left::ExtrapolationType.T = ExtrapolationType.None,
        extrapolation_right::ExtrapolationType.T = ExtrapolationType.None,
        cache_parameters::Bool = false,
        search_properties::Union{Nothing, FindFirstFunctions.SearchProperties} = nothing,
        cache_search::Bool = true
    )
    # Needs at least one segment to fit a line/circle through, independent of whatever
    # `interpolation_type` was used to build the shape (which has its own, possibly
    # weaker, point requirement checked separately during its own construction).
    check_min_length(:SmoothArcLengthInterpolation, 2, size(u, 2))
    N = size(u, 1)
    n_circle_arcs = size(u, 2) - 1

    P = promote_type(eltype(u), eltype(d))
    t = zeros(P, n_circle_arcs + 1)
    Δt_circle_segment = zeros(P, n_circle_arcs)
    Δt_line_segment = zeros(P, n_circle_arcs)
    center = Matrix{P}(undef, N, n_circle_arcs)
    radius = Vector{P}(undef, n_circle_arcs)
    dir_1 = Matrix{P}(undef, N, n_circle_arcs)
    dir_2 = Matrix{P}(undef, N, n_circle_arcs)
    short_side_left = zeros(Bool, n_circle_arcs)

    # Intermediate results
    Δu = Vector{P}(undef, N)
    u_int = Vector{P}(undef, N)

    # Compute circle segments and line segments
    for j in 1:n_circle_arcs
        uⱼ, uⱼ₊₁, dⱼ, dⱼ₊₁, d_inner = smooth_arc_length_params_1!(Δu, u, d, j)

        dⱼ_coef = (dot(Δu, dⱼ) - d_inner * dot(Δu, dⱼ₊₁)) / (1 - d_inner^2)
        @. u_int = uⱼ + dⱼ_coef * dⱼ

        δⱼ, short_side_left_, Δt_line_seg = smooth_arc_length_params_2(u_int, uⱼ, uⱼ₊₁)
        short_side_left[j] = short_side_left_

        Rⱼ = δⱼ * sqrt((1 + d_inner) / (1 - d_inner))
        radius[j] = Rⱼ
        cⱼ = view(center, :, j)
        v₁ = view(dir_1, :, j)
        v₂ = view(dir_2, :, j)

        @. cⱼ = u_int + δⱼ * (dⱼ₊₁ - dⱼ) / (1 - d_inner)
        @. v₁ = -δⱼ * (dⱼ₊₁ - d_inner * dⱼ) / (1 - d_inner)
        @. v₂ = Rⱼ * dⱼ

        Δt_circle_seg = 2Rⱼ * atan(δⱼ, Rⱼ)
        Δt_circle_segment[j] = Δt_circle_seg
        Δt_line_segment[j] = Δt_line_seg

        t[j + 1] = t[j] + Δt_circle_seg + Δt_line_seg
    end

    extrapolation_left,
        extrapolation_right = munge_extrapolation(
        extrapolation, extrapolation_left, extrapolation_right
    )

    t_props = something(search_properties, FindFirstFunctions.SearchProperties(t))
    A = SmoothArcLengthInterpolation(
        u, t, d, shape_itp, Δt_circle_segment, Δt_line_segment,
        center, radius, dir_1, dir_2, short_side_left,
        nothing, extrapolation_left, extrapolation_right,
        cache_parameters, t_props, cache_search
    )
    I = cumulative_integral(A, Val(cache_parameters))
    return SmoothArcLengthInterpolation(
        u, t, d, shape_itp, Δt_circle_segment, Δt_line_segment,
        center, radius, dir_1, dir_2, short_side_left,
        I, extrapolation_left, extrapolation_right,
        cache_parameters, t_props, cache_search
    )
end
