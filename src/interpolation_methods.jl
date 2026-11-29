"""
    _interpolate(A::AbstractInterpolation, t::Number)
    _interpolate(A::AbstractInterpolation, t::Number, iguess)

Developer hook used by the generic call interface `A(t)`. The two-argument method handles
the configured extrapolation behavior and delegates an in-range scalar evaluation to the
three-argument method. New interpolation subtypes should implement
`_interpolate(A, t, iguess)`, where `iguess` is a reusable search hint supplied by the
interpolation object.

The implementation must return one interpolated data point with the same shape as a single
sample in `A.u`. It must not mutate `A.u` or `A.t` while evaluating. User code should call
`A(t)` instead of this developer hook.

# Arguments

- `A`: an [`AbstractInterpolation`](@ref) subtype.
- `t`: the scalar evaluation point.
- `iguess`: the reusable interval-search state from `A.iguesser` for the three-argument
  method.

# Examples

```julia
struct MyInterpolation <: DataInterpolations.AbstractInterpolation{Float64}
    u::Vector{Float64}
    t::Vector{Float64}
    iguesser
    extrapolation_left::DataInterpolations.ExtrapolationType.T
    extrapolation_right::DataInterpolations.ExtrapolationType.T
end

DataInterpolations._interpolate(A::MyInterpolation, t::Number, iguess) = 2t
```
"""
function _interpolate(A, t)
    return if t < first(A.t)
        _extrapolate_left(A, t)
    elseif t > last(A.t)
        _extrapolate_right(A, t)
    else
        _interpolate(A, t, A.iguesser)
    end
end

function _extrapolate_left(A, t)
    (; extrapolation_left) = A
    return if extrapolation_left == ExtrapolationType.None
        throw(LeftExtrapolationError())
    elseif extrapolation_left == ExtrapolationType.Constant
        slope = _derivative(A, first(A.t), 1)
        u₁ = _first(A.u)
        @. u₁ + zero(slope * t)
    elseif extrapolation_left == ExtrapolationType.Linear
        slope = _derivative(A, first(A.t), 1)
        u₁ = _first(A.u)
        Δt = _extrapolation_difference(A, t, first(A.t))
        @. u₁ + slope * Δt
    else
        _extrapolate_other(A, t, extrapolation_left)
    end
end

function _extrapolate_right(A, t)
    (; extrapolation_right) = A
    return if extrapolation_right == ExtrapolationType.None
        throw(RightExtrapolationError())
    elseif extrapolation_right == ExtrapolationType.Constant
        slope = _derivative(A, last(A.t), length(A.t))
        uₙ = _last(A.u)
        @. uₙ + zero(slope * t)
    elseif extrapolation_right == ExtrapolationType.Linear
        slope = _derivative(A, last(A.t), length(A.t))
        uₙ = _last(A.u)
        Δt = _extrapolation_difference(A, t, last(A.t))
        @. uₙ + slope * Δt
    else
        _extrapolate_other(A, t, extrapolation_right)
    end
end

function _extrapolate_other(A, t, extrapolation)
    return if extrapolation == ExtrapolationType.Extension
        _interpolate(A, t, A.iguesser)
    elseif extrapolation == ExtrapolationType.Periodic
        t_, _ = transformation_periodic(A, t)
        _interpolate(A, t_, A.iguesser)
    elseif extrapolation == ExtrapolationType.Reflective
        t_, _ = transformation_reflective(A, t)
        _interpolate(A, t_, A.iguesser)
    else
        throw(ExtrapolationNotImplementedError())
    end
end

@inline function _sorted_batch_extrapolation_ok(A)
    el = A.extrapolation_left
    er = A.extrapolation_right
    el_ok = el == ExtrapolationType.None ||
        el == ExtrapolationType.Constant ||
        el == ExtrapolationType.Linear ||
        el == ExtrapolationType.Extension
    er_ok = er == ExtrapolationType.None ||
        er == ExtrapolationType.Constant ||
        er == ExtrapolationType.Linear ||
        er == ExtrapolationType.Extension
    return el_ok && er_ok
end

@inline function _find_last_interior_index(
        tt::AbstractVector, i_first::Integer, m::Integer, tn
    )
    if i_first > m
        return i_first - 1
    end
    @inbounds if tt[m] <= tn
        return m
    end
    @inbounds if tt[i_first] > tn
        return i_first - 1
    end
    lo = i_first
    hi = m
    @inbounds while lo < hi
        mid = (lo + hi + 1) >> 1
        if tt[mid] <= tn
            lo = mid
        else
            hi = mid - 1
        end
    end
    return lo
end

@inline function _eval_interior_adaptive!(
        out::AbstractVector, t::AbstractVector, tt::AbstractVector,
        i_first::Integer, i_last::Integer, n::Integer,
        eval_at::F, strategy::FindFirstFunctions.SearchStrategy
    ) where {F}
    n_interior = i_last - i_first + 1
    n_interior <= 0 && return
    if 32 * n_interior < n
        idx_buf = Vector{Int}(undef, n_interior)
        FindFirstFunctions.searchsortedlast!(
            idx_buf, t, view(tt, i_first:i_last); strategy = strategy
        )
        @inbounds for k in 1:n_interior
            idx = idx_buf[k]
            if idx < 1
                idx = 1
            elseif idx >= n
                idx = n - 1
            end
            j = i_first + k - 1
            out[j] = eval_at(idx, tt[j])
        end
    else
        let idx = 1, i_local = i_first
            @inbounds while i_local <= i_last
                ttt = tt[i_local]
                while idx < n - 1 && ttt > t[idx + 1]
                    idx += 1
                end
                out[i_local] = eval_at(idx, ttt)
                i_local += 1
            end
        end
    end
    return
end

function _extrapolate_left(A::ConstantInterpolation, t)
    (; extrapolation_left) = A
    return if extrapolation_left == ExtrapolationType.None
        throw(LeftExtrapolationError())
    elseif extrapolation_left in (ExtrapolationType.Constant, ExtrapolationType.Linear)
        _u_point(A.u, firstindex(A.t))
    else
        _extrapolate_other(A, t, extrapolation_left)
    end
end

function _extrapolate_right(A::ConstantInterpolation, t)
    (; extrapolation_right) = A
    return if extrapolation_right == ExtrapolationType.None
        throw(RightExtrapolationError())
    elseif extrapolation_right in (ExtrapolationType.Constant, ExtrapolationType.Linear)
        _u_point(A.u, lastindex(A.t))
    else
        _extrapolate_other(A, t, extrapolation_right)
    end
end

function _extrapolate_right(A::SmoothedConstantInterpolation, t)
    return if A.extrapolation_right == ExtrapolationType.None
        throw(RightExtrapolationError())
    elseif A.extrapolation_right in (
            ExtrapolationType.Constant, ExtrapolationType.Extension,
        )
        n = length(A.t)
        d = min(A.t[end] - A.t[end - 1], 2A.d_max) / 2
        if A.t[end] + d < t
            _u_view(A.u, n)
        else
            c = (_u_view(A.u, n) - _u_view(A.u, n - 1)) / 2
            _u_view(A.u, n - 1) - c * (((t - A.t[end]) / d)^2 - 2 * ((t - A.t[end]) / d) - 1)
        end

    else
        _extrapolate_other(A, t, A.extrapolation_right)
    end
end

# `AbstractRange` knots are uniform at the type level: lean closed form, no
# runtime branch or verification. Float `Vector` knots branch on `kind`
# (uniformity is a value property and a `Vector` can be mutated, so the
# uniform arm verifies and falls back). Both arms share a return type.
function _interpolate(
        A::LinearInterpolation{<:AbstractVector{<:AbstractFloat}, <:AbstractRange},
        t::Number, iguess,
    )
    return _linear_uniform_range_interpolate(A, t, iguess)
end
function _interpolate(
        A::LinearInterpolation{<:AbstractVector{<:AbstractFloat}}, t::Number, iguess,
    )
    return if A.kind === FindFirstFunctions.KIND_UNIFORM_STEP
        _linear_uniform_interpolate(A, t, iguess)
    else
        _linear_slope_interpolate(A, t, iguess)
    end
end
function _interpolate(A::LinearInterpolation{<:AbstractVector}, t::Number, iguess)
    return _linear_slope_interpolate(A, t, iguess)
end

# Range knots are exactly uniform and immutable, so `α` comes straight from
# the float position with no `A.t[idx]` load and no staleness check.
@inline function _linear_uniform_range_interpolate(
        A::LinearInterpolation{<:AbstractVector{<:AbstractFloat}}, t::Number, iguess,
    )
    if isnan(t)
        idx = firstindex(A.u)
        u1 = oneunit(eltype(A.u))
        slope = t / t * get_parameters(A, idx)
        Δu = slope * (t - oneunit(eltype(A.t)))
        return oftype(Δu, u1) + Δu
    end
    props = A.t_props
    f = (t - props.first_val) * props.inv_step
    n = length(A.t)
    idx0 = if f < 0
        0
    elseif f > n - 2
        n - 2
    else
        unsafe_trunc(Int, floor(f))
    end
    α = f - idx0
    @inbounds u1 = A.u[idx0 + 1]
    @inbounds u2 = A.u[idx0 + 2]
    Δu = α * (u2 - u1)
    if any(isnan.(Δu))
        # `0 * NaN` would poison an exact-knot query next to a NaN; compare knots.
        @inbounds t1 = A.t[idx0 + 1]
        @inbounds t2 = A.t[idx0 + 2]
        if t == t2
            return u2 + zero(Δu)
        elseif t == t1
            return u1 + zero(Δu)
        end
    end
    return u1 + Δu
end

function _linear_slope_interpolate(A::LinearInterpolation, t::Number, iguess)
    if isnan(t)
        # NaN query → NaN derivative
        idx = firstindex(A.u)
        t1 = t2 = oneunit(eltype(A.t))
        u1 = u2 = oneunit(eltype(A.u))
        slope = t / t * get_parameters(A, idx)
    else
        idx = get_idx(A, t, iguess)
        t1, t2 = A.t[idx], A.t[idx + 1]
        u1, u2 = A.u[idx], A.u[idx + 1]
        slope = get_parameters(A, idx)
    end

    Δt = t - t1
    Δu = slope * Δt
    val = u1
    Δu_nan = any(isnan.(Δu))
    if t == t2 && Δu_nan
        val = u2
    elseif !(iszero(Δt) && Δu_nan)
        val += Δu
    end
    val = oftype(Δu, val)

    return val
end

# Verified closed form for uniform `Vector` knots: same lerp as the range
# kernel but checks the live knots, since a `Vector` can be mutated after
# construction (`push!`) or caller-forced-uniform on jittered data.
function _linear_uniform_interpolate(
        A::LinearInterpolation{<:AbstractVector{<:AbstractFloat}}, t::Number, iguess,
    )
    if isnan(t)
        # NaN query → NaN derivative
        idx = firstindex(A.u)
        u1 = oneunit(eltype(A.u))
        slope = t / t * get_parameters(A, idx)
        Δu = slope * (t - oneunit(eltype(A.t)))
        return oftype(Δu, u1) + Δu
    end
    # Clamp in the float domain before truncating: Extension extrapolation
    # can push `f` past typemax(Int), where `unsafe_trunc` is UB.
    props = A.t_props
    f = (t - props.first_val) * props.inv_step
    n = length(A.t)
    idx0 = if f < 0
        0
    elseif f > n - 2
        n - 2
    else
        unsafe_trunc(Int, floor(f))
    end
    @inbounds t1 = A.t[idx0 + 1]
    @inbounds t2 = A.t[idx0 + 2]
    # `f`/`inv_step` may be stale (post-`push!`) or forced-uniform on jittered
    # data; if the cell or spacing no longer matches the live knots, fall back
    # (1e-6 absorbs float roundoff on long uniform vectors).
    in_cell = (t1 <= t || idx0 == 0) && (t <= t2 || idx0 == n - 2)
    spacing_ok = abs((t2 - t1) * props.inv_step - 1) <= 1.0e-6
    if !(in_cell && spacing_ok)
        return _linear_slope_interpolate(A, t, iguess)
    end
    A.iguesser.idx_prev[] = idx0 + 1
    α = (t - t1) * props.inv_step
    @inbounds u1 = A.u[idx0 + 1]
    @inbounds u2 = A.u[idx0 + 2]
    Δu = α * (u2 - u1)
    if any(isnan.(Δu))
        # `0 * NaN` would poison an exact-knot query next to a NaN; compare knots.
        if t == t2
            return u2 + zero(Δu)
        elseif t == t1
            return u1 + zero(Δu)
        end
    end
    return u1 + Δu
end

function _interpolate(A::LinearInterpolation{<:AbstractArray}, t::Number, iguess)
    idx = get_idx(A, t, iguess)
    Δt = t - A.t[idx]
    slope = get_parameters(A, idx)
    uᵢ = _u_view(A.u, idx)
    return @. uᵢ + slope * Δt
end

function (A::LinearInterpolation{<:AbstractVector{<:Number}})(
        out::AbstractVector, tt::AbstractVector
    )
    if length(out) != length(tt)
        throw(
            DimensionMismatch(
                "number of evaluation points and length of the result vector must be equal"
            )
        )
    end
    if _sorted_batch_extrapolation_ok(A) && issorted(tt)
        _linear_eval_sorted!(out, A, tt)
    else
        map!(A, out, tt)
    end
    return out
end

function _linear_eval_sorted!(
        out::AbstractVector, A::LinearInterpolation{<:AbstractVector{<:Number}}, tt::AbstractVector
    )
    u = A.u
    t = A.t
    el = A.extrapolation_left
    er = A.extrapolation_right
    n = length(t)
    m = length(tt)
    t1 = @inbounds t[1]
    tn = @inbounds t[n]

    i = 1

    # Left extrapolation
    if el == ExtrapolationType.None
        @inbounds if i <= m && tt[i] < t1
            throw(LeftExtrapolationError())
        end
    elseif el == ExtrapolationType.Constant
        u1 = @inbounds u[1]
        @inbounds while i <= m && tt[i] < t1
            out[i] = u1
            i += 1
        end
    else
        u1 = @inbounds u[1]
        slope1 = get_parameters(A, 1)
        @inbounds while i <= m && tt[i] < t1
            out[i] = u1 + slope1 * (tt[i] - t1)
            i += 1
        end
    end

    i_first_interior = i
    i_last_interior = _find_last_interior_index(tt, i_first_interior, m, tn)
    n_interior = i_last_interior - i_first_interior + 1
    if n_interior > 0
        if 32 * n_interior < n
            idx_buf = Vector{Int}(undef, n_interior)
            FindFirstFunctions.searchsortedlast!(
                idx_buf, t,
                view(tt, i_first_interior:i_last_interior);
                strategy = FindFirstFunctions.Auto(A.t_props)
            )
            @inbounds for k in 1:n_interior
                idx = idx_buf[k]
                if idx < 1
                    idx = 1
                elseif idx >= n
                    idx = n - 1
                end
                j = i_first_interior + k - 1
                slope = get_parameters(A, idx)
                out[j] = u[idx] + slope * (tt[j] - t[idx])
            end
        else
            let i_local = i_first_interior, idx = 1
                @inbounds while i_local <= i_last_interior
                    ttt = tt[i_local]
                    # `>=` (not `>`) so an exact-knot query picks the segment that
                    # `searchsortedlast!` above and scalar `A(t)` would: for repeated
                    # knots this is the post-jump segment, not the zero-width one.
                    while idx < n - 1 && ttt >= t[idx + 1]
                        idx += 1
                    end
                    slope = get_parameters(A, idx)
                    out[i_local] = u[idx] + slope * (ttt - t[idx])
                    i_local += 1
                end
            end
        end
    end
    i = i_last_interior + 1

    # Right extrapolation
    if er == ExtrapolationType.None
        @inbounds if i <= m
            throw(RightExtrapolationError())
        end
    elseif er == ExtrapolationType.Constant
        un = @inbounds u[n]
        @inbounds while i <= m
            out[i] = un
            i += 1
        end
    else
        un = @inbounds u[n]
        slope_n = get_parameters(A, n - 1)
        @inbounds while i <= m
            out[i] = un + slope_n * (tt[i] - tn)
            i += 1
        end
    end

    return nothing
end

# Quadratic Interpolation
function _interpolate(A::QuadraticInterpolation, t::Number, iguess)
    idx = get_idx(A, t, iguess)
    Δt = t - A.t[idx]
    α, β = get_parameters(A, idx)
    uᵢ = _u_view(A.u, idx)
    return @. uᵢ + Δt * (α * Δt + β)
end

function (A::QuadraticInterpolation{<:AbstractVector{<:Number}})(
        out::AbstractVector, tt::AbstractVector
    )
    if length(out) != length(tt)
        throw(
            DimensionMismatch(
                "number of evaluation points and length of the result vector must be equal"
            )
        )
    end
    if _sorted_batch_extrapolation_ok(A) && issorted(tt)
        _quadratic_eval_sorted!(out, A, tt)
    else
        map!(A, out, tt)
    end
    return out
end

function _quadratic_eval_sorted!(
        out::AbstractVector, A::QuadraticInterpolation{<:AbstractVector{<:Number}}, tt::AbstractVector
    )
    u = A.u
    t = A.t
    el = A.extrapolation_left
    er = A.extrapolation_right
    n = length(t)
    m = length(tt)
    t1 = @inbounds t[1]
    tn = @inbounds t[n]

    i = 1

    # Left extrapolation
    if el == ExtrapolationType.None
        @inbounds if i <= m && tt[i] < t1
            throw(LeftExtrapolationError())
        end
    elseif el == ExtrapolationType.Constant
        u1 = @inbounds u[1]
        @inbounds while i <= m && tt[i] < t1
            out[i] = u1
            i += 1
        end
    elseif el == ExtrapolationType.Linear
        u1 = @inbounds u[1]
        slope1 = _derivative(A, t1, 1)
        @inbounds while i <= m && tt[i] < t1
            out[i] = u1 + slope1 * (tt[i] - t1)
            i += 1
        end
    else
        u1 = @inbounds u[1]
        α1, β1 = get_parameters(A, 1)
        @inbounds while i <= m && tt[i] < t1
            Δt = tt[i] - t1
            out[i] = u1 + Δt * (α1 * Δt + β1)
            i += 1
        end
    end

    i_first_interior = i
    i_last_interior = _find_last_interior_index(tt, i_first_interior, m, tn)
    n_interior = i_last_interior - i_first_interior + 1
    if n_interior > 0
        if 32 * n_interior < n
            idx_buf = Vector{Int}(undef, n_interior)
            FindFirstFunctions.searchsortedlast!(
                idx_buf, t,
                view(tt, i_first_interior:i_last_interior);
                strategy = FindFirstFunctions.Auto(A.t_props)
            )
            @inbounds for k in 1:n_interior
                idx = idx_buf[k]
                if idx < 1
                    idx = 1
                elseif idx >= n
                    idx = n - 1
                end
                j = i_first_interior + k - 1
                ttt = tt[j]
                α, β = get_parameters(A, idx)
                Δt = ttt - t[idx]
                out[j] = u[idx] + Δt * (α * Δt + β)
            end
        else
            let i_local = i_first_interior, idx = 1
                @inbounds while i_local <= i_last_interior
                    ttt = tt[i_local]
                    while idx < n - 1 && ttt > t[idx + 1]
                        idx += 1
                    end
                    α, β = get_parameters(A, idx)
                    Δt = ttt - t[idx]
                    out[i_local] = u[idx] + Δt * (α * Δt + β)
                    i_local += 1
                end
            end
        end
    end
    i = i_last_interior + 1

    # Right extrapolation
    if er == ExtrapolationType.None
        @inbounds if i <= m
            throw(RightExtrapolationError())
        end
    elseif er == ExtrapolationType.Constant
        un = @inbounds u[n]
        @inbounds while i <= m
            out[i] = un
            i += 1
        end
    elseif er == ExtrapolationType.Linear
        un = @inbounds u[n]
        slope_n = _derivative(A, tn, n)
        @inbounds while i <= m
            out[i] = un + slope_n * (tt[i] - tn)
            i += 1
        end
    else
        tnm1 = @inbounds t[n - 1]
        unm1 = @inbounds u[n - 1]
        α, β = get_parameters(A, n - 1)
        @inbounds while i <= m
            Δt = tt[i] - tnm1
            out[i] = unm1 + Δt * (α * Δt + β)
            i += 1
        end
    end

    return nothing
end

# Lagrange Interpolation (barycentric form, weights precomputed at construction)
function _interpolate(A::LagrangeInterpolation{<:AbstractVector}, t::Number, iguess)
    idx = _searchsortedfirst(A.t, t)
    !isnothing(idx) && return A.u[idx]
    N = zero(A.p.wu[1])
    D = zero(A.t[1])
    for i in eachindex(A.t)
        invti = inv(t - A.t[i])
        D += A.p.w[i] * invti
        N += A.p.wu[i] * invti
    end
    return N / D
end

function _interpolate(A::LagrangeInterpolation{<:AbstractMatrix}, t::Number, iguess)
    idx = _searchsortedfirst(A.t, t)
    !isnothing(idx) && return A.u[:, idx]
    # Preallocate wide enough for `t` (e.g. a ForwardDiff `Dual`) so the loop below can
    # accumulate in place instead of allocating a new array every iteration.
    T = promote_type(eltype(A.p.wu), typeof(t))
    N = zeros(T, size(A.p.wu, 1))
    D = zero(T)
    @views for i in eachindex(A.t)
        invti = inv(t - A.t[i])
        D += A.p.w[i] * invti
        @. N += A.p.wu[:, i] * invti
    end
    return N / D
end

function _interpolate(A::AkimaInterpolation{<:AbstractVector{<:Number}}, t::Number, iguess)
    idx = get_idx(A, t, iguess)
    wj = _widened_difference(t, A.t[idx])
    return @evalpoly wj A.u[idx] A.b[idx] A.c[idx] A.d[idx]
end

function _interpolate(A::AkimaInterpolation{<:AbstractArray}, t::Number, iguess)
    idx = get_idx(A, t, iguess)
    wj = _widened_difference(t, A.t[idx])
    uᵢ = _u_view(A.u, idx)
    bᵢ = _u_view(A.b, idx)
    cᵢ = _u_view(A.c, idx)
    dᵢ = _u_view(A.d, idx)
    return @. @evalpoly wj uᵢ bᵢ cᵢ dᵢ
end

struct _AkimaEvaluator{Tu, Tt, Tb, Tc, Td}
    u::Tu
    bv::Tb
    cv::Tc
    dv::Td
    t::Tt
end
@inline function (e::_AkimaEvaluator)(idx::Integer, ttt)
    @inbounds wj = _widened_difference(ttt, e.t[idx])
    return @inbounds @evalpoly wj e.u[idx] e.bv[idx] e.cv[idx] e.dv[idx]
end

function (A::AkimaInterpolation{<:AbstractVector{<:Number}})(
        out::AbstractVector, tt::AbstractVector
    )
    if length(out) != length(tt)
        throw(
            DimensionMismatch(
                "number of evaluation points and length of the result vector must be equal"
            )
        )
    end
    if _sorted_batch_extrapolation_ok(A) && issorted(tt)
        _akima_eval_sorted!(out, A, tt)
    else
        map!(A, out, tt)
    end
    return out
end

function _akima_eval_sorted!(
        out::AbstractVector, A::AkimaInterpolation{<:AbstractVector{<:Number}}, tt::AbstractVector
    )
    u = A.u
    t = A.t
    bv = A.b
    cv = A.c
    dv = A.d
    el = A.extrapolation_left
    er = A.extrapolation_right
    n = length(t)
    m = length(tt)
    t1 = @inbounds t[1]
    tn = @inbounds t[n]

    i = 1

    # Left extrapolation
    if el == ExtrapolationType.None
        @inbounds if i <= m && tt[i] < t1
            throw(LeftExtrapolationError())
        end
    elseif el == ExtrapolationType.Constant
        u1 = @inbounds u[1]
        @inbounds while i <= m && tt[i] < t1
            out[i] = u1
            i += 1
        end
    elseif el == ExtrapolationType.Linear
        u1 = @inbounds u[1]
        b1 = @inbounds bv[1]
        @inbounds while i <= m && tt[i] < t1
            out[i] = u1 + b1 * _widened_difference(tt[i], t1)
            i += 1
        end
    else  # Extension
        u1 = @inbounds u[1]
        b1 = @inbounds bv[1]
        c1 = @inbounds cv[1]
        d1 = @inbounds dv[1]
        @inbounds while i <= m && tt[i] < t1
            wj = _widened_difference(tt[i], t1)
            out[i] = @evalpoly wj u1 b1 c1 d1
            i += 1
        end
    end

    i_first_interior = i
    i_last_interior = _find_last_interior_index(tt, i_first_interior, m, tn)
    _eval_interior_adaptive!(
        out, t, tt, i_first_interior, i_last_interior, n,
        _AkimaEvaluator(u, bv, cv, dv, t),
        FindFirstFunctions.Auto(A.t_props)
    )
    i = i_last_interior + 1

    # Right extrapolation
    if er == ExtrapolationType.None
        @inbounds if i <= m
            throw(RightExtrapolationError())
        end
    elseif er == ExtrapolationType.Constant
        un = @inbounds u[n]
        @inbounds while i <= m
            out[i] = un
            i += 1
        end
    elseif er == ExtrapolationType.Linear
        un = @inbounds u[n]
        bn = @inbounds bv[n]
        @inbounds while i <= m
            out[i] = un + bn * _widened_difference(tt[i], tn)
            i += 1
        end
    else  # Extension
        un1 = @inbounds u[n - 1]
        bn1 = @inbounds bv[n - 1]
        cn1 = @inbounds cv[n - 1]
        dn1 = @inbounds dv[n - 1]
        tn1 = @inbounds t[n - 1]
        @inbounds while i <= m
            wj = _widened_difference(tt[i], tn1)
            out[i] = @evalpoly wj un1 bn1 cn1 dn1
            i += 1
        end
    end

    return nothing
end

# Constant Interpolation
function _interpolate(A::ConstantInterpolation{<:AbstractVector}, t::Number, iguess)
    if A.dir === :left
        # :left means that value to the left is used for interpolation
        idx = get_idx(A, t, iguess; lb = 1, ub_shift = 0)
    else
        # :right means that value to the right is used for interpolation
        idx = get_idx(A, t, iguess; side = :first, lb = 1, ub_shift = 0)
    end
    return A.u[idx]
end

function _interpolate(A::ConstantInterpolation{<:AbstractMatrix}, t::Number, iguess)
    if A.dir === :left
        # :left means that value to the left is used for interpolation
        idx = get_idx(A, t, iguess; lb = 1, ub_shift = 0)
    else
        # :right means that value to the right is used for interpolation
        idx = get_idx(A, t, iguess; side = :first, lb = 1, ub_shift = 0)
    end
    return A.u[:, idx]
end

function (A::ConstantInterpolation{<:AbstractVector})(
        out::AbstractVector, tt::AbstractVector
    )
    if length(out) != length(tt)
        throw(
            DimensionMismatch(
                "number of evaluation points and length of the result vector must be equal"
            )
        )
    end
    if _sorted_batch_extrapolation_ok(A) && issorted(tt)
        _constant_eval_sorted!(out, A, tt)
    else
        map!(A, out, tt)
    end
    return out
end

function _constant_eval_sorted!(
        out::AbstractVector, A::ConstantInterpolation{<:AbstractVector}, tt::AbstractVector
    )
    u = A.u
    t = A.t
    el = A.extrapolation_left
    er = A.extrapolation_right
    is_left = A.dir === :left
    n = length(t)
    m = length(tt)
    t1 = @inbounds t[1]
    tn = @inbounds t[n]
    u1 = @inbounds u[1]
    un = @inbounds u[n]

    i = 1

    # Left extrapolation
    if el == ExtrapolationType.None
        @inbounds if i <= m && tt[i] < t1
            throw(LeftExtrapolationError())
        end
    else
        @inbounds while i <= m && tt[i] < t1
            out[i] = u1
            i += 1
        end
    end

    i_first_interior = i
    i_last_interior = _find_last_interior_index(tt, i_first_interior, m, tn)
    n_interior = i_last_interior - i_first_interior + 1
    if n_interior > 0
        if 32 * n_interior < n
            idx_buf = Vector{Int}(undef, n_interior)
            FindFirstFunctions.searchsortedlast!(
                idx_buf, t,
                view(tt, i_first_interior:i_last_interior);
                strategy = FindFirstFunctions.Auto(A.t_props)
            )
            if is_left
                @inbounds for k in 1:n_interior
                    idx = idx_buf[k]
                    if idx < 1
                        idx = 1
                    elseif idx > n
                        idx = n
                    end
                    j = i_first_interior + k - 1
                    out[j] = u[idx]
                end
            else
                @inbounds for k in 1:n_interior
                    j = i_first_interior + k - 1
                    idx = idx_buf[k]
                    if idx < n && tt[j] != t[idx]
                        idx += 1
                    end
                    if idx < 1
                        idx = 1
                    elseif idx > n
                        idx = n
                    end
                    out[j] = u[idx]
                end
            end
        elseif is_left
            idx = 1
            @inbounds while i <= m && tt[i] <= tn
                ttt = tt[i]
                while idx < n && ttt >= t[idx + 1]
                    idx += 1
                end
                out[i] = u[idx]
                i += 1
            end
            i_last_interior = i - 1
        else
            idx = 1
            @inbounds while i <= m && tt[i] <= tn
                ttt = tt[i]
                while idx < n && ttt > t[idx]
                    idx += 1
                end
                out[i] = u[idx]
                i += 1
            end
            i_last_interior = i - 1
        end
    end
    i = i_last_interior + 1

    # Right extrapolation
    if er == ExtrapolationType.None
        @inbounds if i <= m
            throw(RightExtrapolationError())
        end
    else
        @inbounds while i <= m
            out[i] = un
            i += 1
        end
    end

    return nothing
end

# Smoothed constant Interpolation
function _interpolate(A::SmoothedConstantInterpolation, t::Number, iguess)
    idx = get_idx(A, t, iguess)
    d_lower, d_upper, c_lower, c_upper = get_parameters(A, idx)

    out = _u_view(A.u, idx)

    if (t - A.t[idx]) < d_lower
        out = out - c_lower * ((t - A.t[idx]) / d_lower - 1)^2
    elseif (A.t[idx + 1] - t) < d_upper
        out = out + c_upper * (1 - (A.t[idx + 1] - t) / d_upper)^2
    end

    return out
end

# QuadraticSpline Interpolation
function _interpolate(A::QuadraticSpline, t::Number, iguess)
    idx = get_idx(A, t, iguess)
    α, β = get_parameters(A, idx)
    uᵢ = _u_view(A.u, idx)
    Δt_scaled = (t - A.t[idx]) / (A.t[idx + 1] - A.t[idx])
    return Δt_scaled * (α * Δt_scaled + β) + uᵢ
end

function (A::QuadraticSpline{<:AbstractVector{<:Number}})(
        out::AbstractVector, tt::AbstractVector
    )
    if length(out) != length(tt)
        throw(
            DimensionMismatch(
                "number of evaluation points and length of the result vector must be equal"
            )
        )
    end
    if _sorted_batch_extrapolation_ok(A) && issorted(tt)
        _quadraticspline_eval_sorted!(out, A, tt)
    else
        map!(A, out, tt)
    end
    return out
end

function _quadraticspline_eval_sorted!(
        out::AbstractVector, A::QuadraticSpline{<:AbstractVector{<:Number}}, tt::AbstractVector
    )
    u = A.u
    t = A.t
    el = A.extrapolation_left
    er = A.extrapolation_right
    n = length(t)
    m = length(tt)
    t1 = @inbounds t[1]
    tn = @inbounds t[n]

    i = 1

    # Left extrapolation
    if el == ExtrapolationType.None
        @inbounds if i <= m && tt[i] < t1
            throw(LeftExtrapolationError())
        end
    elseif el == ExtrapolationType.Constant
        u1 = @inbounds u[1]
        @inbounds while i <= m && tt[i] < t1
            out[i] = u1
            i += 1
        end
    elseif el == ExtrapolationType.Linear
        u1 = @inbounds u[1]
        slope1 = _derivative(A, t1, 1)
        @inbounds while i <= m && tt[i] < t1
            out[i] = u1 + slope1 * (tt[i] - t1)
            i += 1
        end
    else
        u1 = @inbounds u[1]
        tip1 = @inbounds t[2]
        seg_inv = inv(tip1 - t1)
        α, β = get_parameters(A, 1)
        @inbounds while i <= m && tt[i] < t1
            dts = (tt[i] - t1) * seg_inv
            out[i] = dts * (α * dts + β) + u1
            i += 1
        end
    end

    i_first_interior = i
    i_last_interior = _find_last_interior_index(tt, i_first_interior, m, tn)
    n_interior = i_last_interior - i_first_interior + 1
    if n_interior > 0
        if 32 * n_interior < n
            idx_buf = Vector{Int}(undef, n_interior)
            FindFirstFunctions.searchsortedlast!(
                idx_buf, t,
                view(tt, i_first_interior:i_last_interior);
                strategy = FindFirstFunctions.Auto(A.t_props)
            )
            @inbounds for k in 1:n_interior
                idx = idx_buf[k]
                if idx < 1
                    idx = 1
                elseif idx >= n
                    idx = n - 1
                end
                j = i_first_interior + k - 1
                ttt = tt[j]
                α, β = get_parameters(A, idx)
                seg_inv = inv(t[idx + 1] - t[idx])
                dts = (ttt - t[idx]) * seg_inv
                out[j] = dts * (α * dts + β) + u[idx]
            end
        else
            let i_local = i_first_interior, idx = 1
                @inbounds while i_local <= i_last_interior
                    ttt = tt[i_local]
                    while idx < n - 1 && ttt > t[idx + 1]
                        idx += 1
                    end
                    α, β = get_parameters(A, idx)
                    seg_inv = inv(t[idx + 1] - t[idx])
                    dts = (ttt - t[idx]) * seg_inv
                    out[i_local] = dts * (α * dts + β) + u[idx]
                    i_local += 1
                end
            end
        end
    end
    i = i_last_interior + 1

    # Right extrapolation
    if er == ExtrapolationType.None
        @inbounds if i <= m
            throw(RightExtrapolationError())
        end
    elseif er == ExtrapolationType.Constant
        un = @inbounds u[n]
        @inbounds while i <= m
            out[i] = un
            i += 1
        end
    elseif er == ExtrapolationType.Linear
        un = @inbounds u[n]
        slope_n = _derivative(A, tn, n)
        @inbounds while i <= m
            out[i] = un + slope_n * (tt[i] - tn)
            i += 1
        end
    else
        tnm1 = @inbounds t[n - 1]
        unm1 = @inbounds u[n - 1]
        seg_inv = inv(tn - tnm1)
        α, β = get_parameters(A, n - 1)
        @inbounds while i <= m
            dts = (tt[i] - tnm1) * seg_inv
            out[i] = dts * (α * dts + β) + unm1
            i += 1
        end
    end

    return nothing
end

# CubicSpline Interpolation
function _interpolate(A::CubicSpline{<:AbstractVector}, t::Number, iguess)
    idx = get_idx(A, t, iguess)
    Δt₁ = t - A.t[idx]
    Δt₂ = A.t[idx + 1] - t
    I = (A.z[idx] * Δt₂^3 + A.z[idx + 1] * Δt₁^3) / (6A.h[idx + 1])
    c₁, c₂ = get_parameters(A, idx)
    C = c₁ * Δt₁
    D = c₂ * Δt₂
    return I + C + D
end

function _interpolate(A::CubicSpline{<:AbstractArray}, t::Number, iguess)
    idx = get_idx(A, t, iguess)
    Δt₁ = t - A.t[idx]
    Δt₂ = A.t[idx + 1] - t
    c₁, c₂ = get_parameters(A, idx)
    denom = 6A.h[idx + 1]
    return @. ($(_u_view(A.z, idx)) * Δt₂^3 + $(_u_view(A.z, idx + 1)) * Δt₁^3) / denom +
        c₁ * Δt₁ + c₂ * Δt₂
end

function (A::CubicSpline{<:AbstractVector{<:Number}})(
        out::AbstractVector, tt::AbstractVector
    )
    if length(out) != length(tt)
        throw(
            DimensionMismatch(
                "number of evaluation points and length of the result vector must be equal"
            )
        )
    end
    if _sorted_batch_extrapolation_ok(A) && issorted(tt)
        _cubicspline_eval_sorted!(out, A, tt)
    else
        map!(A, out, tt)
    end
    return out
end

@inline function _cubicspline_segment_eval(
        ttt, ti, tip1, zi, zip1, hinv6, c1, c2
    )
    dt1 = ttt - ti
    dt2 = tip1 - ttt
    return (zi * dt2 * dt2 * dt2 + zip1 * dt1 * dt1 * dt1) * hinv6 +
        c1 * dt1 + c2 * dt2
end

function _cubicspline_eval_sorted!(
        out::AbstractVector, A::CubicSpline{<:AbstractVector{<:Number}}, tt::AbstractVector
    )
    u = A.u
    t = A.t
    z = A.z
    h = A.h
    el = A.extrapolation_left
    er = A.extrapolation_right
    n = length(t)
    m = length(tt)
    t1 = @inbounds t[1]
    tn = @inbounds t[n]

    i = 1

    # Left extrapolation
    if el == ExtrapolationType.None
        @inbounds if i <= m && tt[i] < t1
            throw(LeftExtrapolationError())
        end
    elseif el == ExtrapolationType.Constant
        u1 = @inbounds u[1]
        @inbounds while i <= m && tt[i] < t1
            out[i] = u1
            i += 1
        end
    elseif el == ExtrapolationType.Linear
        u1 = @inbounds u[1]
        slope1 = _derivative(A, t1, 1)
        @inbounds while i <= m && tt[i] < t1
            out[i] = u1 + slope1 * (tt[i] - t1)
            i += 1
        end
    else  # Extension
        ti = t1
        tip1 = @inbounds t[2]
        zi = @inbounds z[1]
        zip1 = @inbounds z[2]
        hinv6 = inv(6 * @inbounds(h[2]))
        c1, c2 = get_parameters(A, 1)
        @inbounds while i <= m && tt[i] < t1
            out[i] = _cubicspline_segment_eval(
                tt[i], ti, tip1, zi, zip1, hinv6, c1, c2
            )
            i += 1
        end
    end

    i_first_interior = i
    i_last_interior = _find_last_interior_index(tt, i_first_interior, m, tn)
    n_interior = i_last_interior - i_first_interior + 1
    if n_interior > 0
        if 32 * n_interior < n
            idx_buf = Vector{Int}(undef, n_interior)
            FindFirstFunctions.searchsortedlast!(
                idx_buf, t,
                view(tt, i_first_interior:i_last_interior);
                strategy = FindFirstFunctions.Auto(A.t_props)
            )
            @inbounds for k in 1:n_interior
                idx = idx_buf[k]
                if idx < 1
                    idx = 1
                elseif idx >= n
                    idx = n - 1
                end
                j = i_first_interior + k - 1
                ttt = tt[j]
                c1, c2 = get_parameters(A, idx)
                hinv6 = inv(6 * h[idx + 1])
                out[j] = _cubicspline_segment_eval(
                    ttt, t[idx], t[idx + 1], z[idx], z[idx + 1], hinv6, c1, c2
                )
            end
        else
            let i_local = i_first_interior, idx = 1
                @inbounds while i_local <= i_last_interior
                    ttt = tt[i_local]
                    while idx < n - 1 && ttt > t[idx + 1]
                        idx += 1
                    end
                    c1, c2 = get_parameters(A, idx)
                    hinv6 = inv(6 * h[idx + 1])
                    out[i_local] = _cubicspline_segment_eval(
                        ttt, t[idx], t[idx + 1], z[idx], z[idx + 1], hinv6, c1, c2
                    )
                    i_local += 1
                end
            end
        end
    end
    i = i_last_interior + 1

    # Right extrapolation
    if er == ExtrapolationType.None
        @inbounds if i <= m
            throw(RightExtrapolationError())
        end
    elseif er == ExtrapolationType.Constant
        un = @inbounds u[n]
        @inbounds while i <= m
            out[i] = un
            i += 1
        end
    elseif er == ExtrapolationType.Linear
        un = @inbounds u[n]
        slope_n = _derivative(A, tn, n)
        @inbounds while i <= m
            out[i] = un + slope_n * (tt[i] - tn)
            i += 1
        end
    else  # Extension
        ti = @inbounds t[n - 1]
        tip1 = tn
        zi = @inbounds z[n - 1]
        zip1 = @inbounds z[n]
        hinv6 = inv(6 * @inbounds(h[n]))
        c1, c2 = get_parameters(A, n - 1)
        @inbounds while i <= m
            out[i] = _cubicspline_segment_eval(
                tt[i], ti, tip1, zi, zip1, hinv6, c1, c2
            )
            i += 1
        end
    end

    return nothing
end

# BSpline Curve Interpolation
function _interpolate(
        A::BSplineInterpolation{<:AbstractVector{<:Number}},
        t::Number,
        iguess
    )
    n = length(A.t)
    # Stack-allocated basis window: evaluation must be reentrant for thread safety (#532)
    vals, offset, m = bspline_nonzero_coefficients(A.d, A.k, t, n)
    ucum = zero(eltype(A.u))
    @inbounds for l in 1:m
        ucum += vals[l] * A.c[offset + l]
    end
    return ucum
end

function _interpolate(
        A::BSplineInterpolation{<:AbstractVector{<:AbstractVector}},
        t::Number,
        iguess
    )
    n = length(A.t)
    # Stack-allocated basis window: evaluation must be reentrant for thread safety (#532)
    vals, offset, m = bspline_nonzero_coefficients(A.d, A.k, t, n)
    ucum = zeros(eltype(eltype(A.u)), size(A.u[1]))
    @inbounds for l in 1:m
        ucum = ucum + vals[l] * A.c[offset + l]
    end
    return ucum
end

function _interpolate(
        A::BSplineInterpolation{<:AbstractArray{<:Number}},
        t::Number,
        iguess
    )
    n = length(A.t)
    # Stack-allocated basis window: evaluation must be reentrant for thread safety (#532)
    vals, offset, m = bspline_nonzero_coefficients(A.d, A.k, t, n)
    ucum = zeros(eltype(A.u), size(A.u)[1:(end - 1)]...)
    @inbounds for l in 1:m
        ucum = ucum + vals[l] * _u_view(A.c, offset + l)
    end
    return ucum
end

# BSpline Curve Approx
function _interpolate(A::BSplineApprox{<:AbstractVector{<:Number}}, t::Number, iguess)
    # Stack-allocated basis window: evaluation must be reentrant for thread safety (#532)
    vals, offset, m = bspline_nonzero_coefficients(A.d, A.k, t, A.h)
    ucum = zero(eltype(A.u))
    @inbounds for l in 1:m
        ucum += vals[l] * A.c[offset + l]
    end
    return ucum
end

function _interpolate(
        A::BSplineApprox{<:AbstractVector{<:AbstractVector}}, t::Number, iguess
    )
    # Stack-allocated basis window: evaluation must be reentrant for thread safety (#532)
    vals, offset, m = bspline_nonzero_coefficients(A.d, A.k, t, A.h)
    ucum = zeros(eltype(eltype(A.u)), size(A.u[1]))
    @inbounds for l in 1:m
        ucum = ucum + vals[l] * A.c[offset + l]
    end
    return ucum
end

function _interpolate(
        A::BSplineApprox{<:AbstractArray{<:Number}}, t::Number, iguess
    )
    # Stack-allocated basis window: evaluation must be reentrant for thread safety (#532)
    vals, offset, m = bspline_nonzero_coefficients(A.d, A.k, t, A.h)
    ucum = zeros(eltype(A.u), size(A.u)[1:(end - 1)]...)
    @inbounds for l in 1:m
        ucum = ucum + vals[l] * _u_view(A.c, offset + l)
    end
    return ucum
end

# Cubic Hermite Spline
function _interpolate(
        A::CubicHermiteSpline{<:AbstractArray}, t::Number, iguess
    )
    idx = get_idx(A, t, iguess)
    Δt₀ = _widened_difference(t, A.t[idx])
    Δt₁ = _widened_difference(t, A.t[idx + 1])
    out = _u_view(A.u, idx) + Δt₀ * _u_view(A.du, idx)
    c₁, c₂ = get_parameters(A, idx)
    out += _hermite_square_product(Δt₀, c₁ + Δt₁ * c₂, x -> x^2)
    return out
end

@inline _hermite_square_product(dt, c, square) = square(dt) * c
@inline _hermite_square_product(dt::FixedWidthInteger, c, square) = dt * (dt * c)

@inline function _cubic_hermite_segment_eval(ttt, ti, tip1, ui, dui, c1, c2)
    dt0 = _widened_difference(ttt, ti)
    dt1 = _widened_difference(ttt, tip1)
    return ui + dt0 * dui + _hermite_square_product(dt0, c1 + dt1 * c2, x -> x * x)
end

@inline function _cubic_hermite_native_segment_eval(ttt, ti, tip1, ui, dui, c1, c2)
    dt0 = ttt - ti
    dt1 = ttt - tip1
    return ui + dt0 * dui + dt0 * dt0 * (c1 + dt1 * c2)
end

function (A::CubicHermiteSpline{<:AbstractVector{<:Number}})(
        out::AbstractVector, tt::AbstractVector
    )
    if length(out) != length(tt)
        throw(
            DimensionMismatch(
                "number of evaluation points and length of the result vector must be equal"
            )
        )
    end
    if _sorted_batch_extrapolation_ok(A) && issorted(tt)
        _cubic_hermite_eval_sorted!(out, A, tt)
    else
        map!(A, out, tt)
    end
    return out
end

function _cubic_hermite_eval_sorted!(
        out::AbstractVector, A::CubicHermiteSpline{<:AbstractVector{<:Number}}, tt::AbstractVector
    )
    if eltype(A.t) === Int && eltype(tt) === Int && !isempty(tt)
        lo = min(first(A.t), first(tt))
        hi = max(last(A.t), last(tt))
        span, overflow = Base.Checked.sub_with_overflow(hi, lo)
        # Both sequences are sorted, so this bounds every offset and its square.
        if !overflow && span <= isqrt(typemax(Int))
            return _cubic_hermite_eval_sorted!(out, A, tt, _cubic_hermite_native_segment_eval)
        end
    end
    return _cubic_hermite_eval_sorted!(out, A, tt, _cubic_hermite_segment_eval)
end

function _cubic_hermite_eval_sorted!(
        out::AbstractVector, A::CubicHermiteSpline{<:AbstractVector{<:Number}}, tt::AbstractVector,
        evaluate_segment::F
    ) where {F}
    u = A.u
    t = A.t
    du = A.du
    el = A.extrapolation_left
    er = A.extrapolation_right
    n = length(t)
    m = length(tt)
    t1 = @inbounds t[1]
    tn = @inbounds t[n]

    i = 1

    # Left extrapolation
    if el == ExtrapolationType.None
        @inbounds if i <= m && tt[i] < t1
            throw(LeftExtrapolationError())
        end
    elseif el == ExtrapolationType.Constant
        u1 = @inbounds u[1]
        @inbounds while i <= m && tt[i] < t1
            out[i] = u1
            i += 1
        end
    elseif el == ExtrapolationType.Linear
        u1 = @inbounds u[1]
        du1 = @inbounds du[1]
        @inbounds while i <= m && tt[i] < t1
            out[i] = u1 + du1 * _widened_difference(tt[i], t1)
            i += 1
        end
    else  # Extension
        ui = @inbounds u[1]
        dui = @inbounds du[1]
        tip1 = @inbounds t[2]
        c1, c2 = get_parameters(A, 1)
        @inbounds while i <= m && tt[i] < t1
            out[i] = evaluate_segment(tt[i], t1, tip1, ui, dui, c1, c2)
            i += 1
        end
    end

    i_first_interior = i
    i_last_interior = _find_last_interior_index(tt, i_first_interior, m, tn)
    n_interior = i_last_interior - i_first_interior + 1
    if n_interior > 0
        if 32 * n_interior < n
            idx_buf = Vector{Int}(undef, n_interior)
            FindFirstFunctions.searchsortedlast!(
                idx_buf, t,
                view(tt, i_first_interior:i_last_interior);
                strategy = FindFirstFunctions.Auto(A.t_props)
            )
            @inbounds for k in 1:n_interior
                idx = idx_buf[k]
                if idx < 1
                    idx = 1
                elseif idx >= n
                    idx = n - 1
                end
                j = i_first_interior + k - 1
                ttt = tt[j]
                c1, c2 = get_parameters(A, idx)
                out[j] = evaluate_segment(
                    ttt, t[idx], t[idx + 1], u[idx], du[idx], c1, c2
                )
            end
        else
            let i_local = i_first_interior, idx = 1
                @inbounds while i_local <= i_last_interior
                    ttt = tt[i_local]
                    while idx < n - 1 && ttt > t[idx + 1]
                        idx += 1
                    end
                    c1, c2 = get_parameters(A, idx)
                    out[i_local] = evaluate_segment(
                        ttt, t[idx], t[idx + 1], u[idx], du[idx], c1, c2
                    )
                    i_local += 1
                end
            end
        end
    end
    i = i_last_interior + 1

    # Right extrapolation
    if er == ExtrapolationType.None
        @inbounds if i <= m
            throw(RightExtrapolationError())
        end
    elseif er == ExtrapolationType.Constant
        un = @inbounds u[n]
        @inbounds while i <= m
            out[i] = un
            i += 1
        end
    elseif er == ExtrapolationType.Linear
        un = @inbounds u[n]
        dun = @inbounds du[n]
        @inbounds while i <= m
            out[i] = un + dun * _widened_difference(tt[i], tn)
            i += 1
        end
    else  # Extension
        ti = @inbounds t[n - 1]
        ui = @inbounds u[n - 1]
        dui = @inbounds du[n - 1]
        c1, c2 = get_parameters(A, n - 1)
        @inbounds while i <= m
            out[i] = evaluate_segment(tt[i], ti, tn, ui, dui, c1, c2)
            i += 1
        end
    end

    return nothing
end

# Quintic Hermite Spline
function _interpolate(
        A::QuinticHermiteSpline{<:AbstractArray}, t::Number, iguess
    )
    idx = get_idx(A, t, iguess)
    Δt₀ = t - A.t[idx]
    Δt₁ = t - A.t[idx + 1]
    out = _u_view(A.u, idx) + Δt₀ * (_u_view(A.du, idx) + _u_view(A.ddu, idx) * Δt₀ / 2)
    c₁, c₂, c₃ = get_parameters(A, idx)
    out += Δt₀^3 * (c₁ + Δt₁ * (c₂ + c₃ * Δt₁))
    return out
end

@inline function _quintic_hermite_segment_eval(
        ttt, ti, tip1, ui, dui, ddui, c1, c2, c3
    )
    dt0 = ttt - ti
    dt1 = ttt - tip1
    quad = ui + dt0 * (dui + ddui * dt0 / 2)
    high = dt0 * dt0 * dt0 * (c1 + dt1 * (c2 + c3 * dt1))
    return quad + high
end

function (A::QuinticHermiteSpline{<:AbstractVector{<:Number}})(
        out::AbstractVector, tt::AbstractVector
    )
    if length(out) != length(tt)
        throw(
            DimensionMismatch(
                "number of evaluation points and length of the result vector must be equal"
            )
        )
    end
    if _sorted_batch_extrapolation_ok(A) && issorted(tt)
        _quintic_hermite_eval_sorted!(out, A, tt)
    else
        map!(A, out, tt)
    end
    return out
end

function _quintic_hermite_eval_sorted!(
        out::AbstractVector, A::QuinticHermiteSpline{<:AbstractVector{<:Number}}, tt::AbstractVector
    )
    u = A.u
    t = A.t
    du = A.du
    ddu = A.ddu
    el = A.extrapolation_left
    er = A.extrapolation_right
    n = length(t)
    m = length(tt)
    t1 = @inbounds t[1]
    tn = @inbounds t[n]

    i = 1

    if el == ExtrapolationType.None
        @inbounds if i <= m && tt[i] < t1
            throw(LeftExtrapolationError())
        end
    elseif el == ExtrapolationType.Constant
        u1 = @inbounds u[1]
        @inbounds while i <= m && tt[i] < t1
            out[i] = u1
            i += 1
        end
    elseif el == ExtrapolationType.Linear
        u1 = @inbounds u[1]
        du1 = @inbounds du[1]
        @inbounds while i <= m && tt[i] < t1
            out[i] = u1 + du1 * (tt[i] - t1)
            i += 1
        end
    else  # Extension
        ui = @inbounds u[1]
        dui = @inbounds du[1]
        ddui = @inbounds ddu[1]
        tip1 = @inbounds t[2]
        c1, c2, c3 = get_parameters(A, 1)
        @inbounds while i <= m && tt[i] < t1
            out[i] = _quintic_hermite_segment_eval(
                tt[i], t1, tip1, ui, dui, ddui, c1, c2, c3
            )
            i += 1
        end
    end

    i_first_interior = i
    i_last_interior = _find_last_interior_index(tt, i_first_interior, m, tn)
    n_interior = i_last_interior - i_first_interior + 1
    if n_interior > 0
        if 32 * n_interior < n
            idx_buf = Vector{Int}(undef, n_interior)
            FindFirstFunctions.searchsortedlast!(
                idx_buf, t,
                view(tt, i_first_interior:i_last_interior);
                strategy = FindFirstFunctions.Auto(A.t_props)
            )
            @inbounds for k in 1:n_interior
                idx = idx_buf[k]
                if idx < 1
                    idx = 1
                elseif idx >= n
                    idx = n - 1
                end
                j = i_first_interior + k - 1
                ttt = tt[j]
                c1, c2, c3 = get_parameters(A, idx)
                out[j] = _quintic_hermite_segment_eval(
                    ttt, t[idx], t[idx + 1], u[idx], du[idx], ddu[idx], c1, c2, c3
                )
            end
        else
            let i_local = i_first_interior, idx = 1
                @inbounds while i_local <= i_last_interior
                    ttt = tt[i_local]
                    while idx < n - 1 && ttt > t[idx + 1]
                        idx += 1
                    end
                    c1, c2, c3 = get_parameters(A, idx)
                    out[i_local] = _quintic_hermite_segment_eval(
                        ttt, t[idx], t[idx + 1], u[idx], du[idx], ddu[idx], c1, c2, c3
                    )
                    i_local += 1
                end
            end
        end
    end
    i = i_last_interior + 1

    if er == ExtrapolationType.None
        @inbounds if i <= m
            throw(RightExtrapolationError())
        end
    elseif er == ExtrapolationType.Constant
        un = @inbounds u[n]
        @inbounds while i <= m
            out[i] = un
            i += 1
        end
    elseif er == ExtrapolationType.Linear
        un = @inbounds u[n]
        dun = @inbounds du[n]
        @inbounds while i <= m
            out[i] = un + dun * (tt[i] - tn)
            i += 1
        end
    else  # Extension
        ti = @inbounds t[n - 1]
        ui = @inbounds u[n - 1]
        dui = @inbounds du[n - 1]
        ddui = @inbounds ddu[n - 1]
        c1, c2, c3 = get_parameters(A, n - 1)
        @inbounds while i <= m
            out[i] = _quintic_hermite_segment_eval(
                tt[i], ti, tn, ui, dui, ddui, c1, c2, c3
            )
            i += 1
        end
    end

    return nothing
end

function _interpolate(A::SmoothArcLengthInterpolation, t::Number, iguess)
    idx = get_idx(A, t, iguess)
    Δt_circ_seg = A.Δt_circle_segment[idx]
    Δt_line_seg = A.Δt_line_segment[idx]
    short_side_left = A.short_side_left[idx]
    Δt = t - A.t[idx]

    in_circle_arc = if short_side_left
        Δt < Δt_circ_seg
    else
        Δt > Δt_line_seg
    end

    # Each branch returns (rather than mutates into a shared buffer) so this stays
    # differentiable with reverse-mode AD (e.g. Zygote), which cannot trace through
    # in-place broadcast assignment (`out .= ...`) even into a freshly-allocated array.
    return if in_circle_arc
        t_circle_seg = short_side_left ? Δt : Δt - Δt_line_seg
        Rⱼ = A.radius[idx]
        S, C = sincos(t_circle_seg / Rⱼ)
        c = view(A.center, :, idx)
        v₁ = view(A.dir_1, :, idx)
        v₂ = view(A.dir_2, :, idx)
        @. c + C * v₁ + S * v₂
    elseif short_side_left
        u₁ = view(A.u, :, idx + 1)
        d₁ = view(A.d, :, idx + 1)
        t_line_seg = A.t[idx + 1] - t
        @. u₁ - t_line_seg * d₁
    else
        u₀ = view(A.u, :, idx)
        d₀ = view(A.d, :, idx)
        @. u₀ + Δt * d₀
    end
end
