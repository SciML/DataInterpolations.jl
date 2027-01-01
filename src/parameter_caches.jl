# Keep tuple construction and the static maps over cached coefficients small.
const STATIC_CACHE_MAX_LENGTH = 16

@inline function _static_cache(prototype, vals::NTuple{N, Any}) where {N}
    return similar_type(prototype, eltype(typeof(vals)), Size(N))(vals)
end

@inline function _map_cache(prototype::StaticArray{Tuple{N}, <:Any, 1}, f::F, ::Val{M}) where {N, M, F}
    M > STATIC_CACHE_MAX_LENGTH && return _map_cache(prototype, f, M)
    vals = ntuple(f, Val(M))
    isconcretetype(eltype(typeof(vals))) || return _map_cache(prototype, f, M)
    return _static_cache(prototype, vals)
end

function _map_cache(_, f, n::Integer)
    return map(f, 1:n)
end

@inline _map_segments(t::StaticArray{Tuple{N}, <:Any, 1}, f::F) where {N, F} = _map_cache(t, f, Val(N - 1))
_map_segments(t, f) = _map_cache(t, f, length(t) - 1)
@inline _map_knots(t::StaticArray{Tuple{N}, <:Any, 1}, f::F) where {N, F} = _map_cache(t, f, Val(N))
_map_knots(t, f) = map(f, eachindex(t))

function _empty_cache(prototype::StaticArray, ::Type{T}) where {T}
    return similar_type(prototype, T, Size(0))()
end

function _empty_cache(_, ::Type{T}) where {T}
    return T[]
end

_unzip_parameters(parameters, ::Val) = _unzip_vector_parameters(parameters)

function _unzip_parameters(parameters::AbstractVector{Tuple{T, Vararg{T, N}}}, count::Val) where {T, N}
    isconcretetype(T) || return _unzip_vector_parameters(parameters)
    return ntuple(j -> map(p -> p[j], parameters), count)
end

function _unzip_vector_parameters(parameters)
    # Use the vector builder's conversions across fields and intervals.
    parameters = parameters isa StaticArray ? collect(parameters) : parameters
    return _stack_parameters(parameters)
end

function _stack_parameters(parameters)
    return Tuple(collect.(eachrow(stack(collect.(parameters)))))
end

struct LinearParameterCache{pType}
    slope::pType
end

Base.@constprop :aggressive function LinearParameterCache(u, t, cache_parameters)
    return if cache_parameters
        slope = _map_segments(t, i -> linear_interpolation_parameters(u, t, i))
        LinearParameterCache(slope)
    else
        slope = linear_interpolation_parameters(u, t, 1)
        LinearParameterCache(_empty_cache(t, typeof(slope)))
    end
end

# Prevent e.g. Inf - Inf = NaN
function safe_diff(b, a::T) where {T}
    return isequal(b, a) ? zero(T) : b - a
end

function linear_interpolation_parameters(u::AbstractVector, t, idx)
    Δu = safe_diff(u[idx + 1], u[idx])
    Δt = t[idx + 1] - t[idx]
    slope = Δu / Δt
    slope = iszero(Δt) ? zero(slope) : slope
    return slope
end

function linear_interpolation_parameters(u::AbstractArray, t, idx)
    u₀ = _u_view(u, idx)
    u₁ = _u_view(u, idx + 1)
    Δt = t[idx + 1] - t[idx]
    return if iszero(Δt)
        @. zero(safe_diff(u₁, u₀) / oneunit(Δt))
    else
        @. safe_diff(u₁, u₀) / Δt
    end
end

struct SmoothedLinearParameterCache{uType, tType, λType}
    Δu::uType
    Δt::tType
    ΔΔu::uType
    ΔΔt::tType
    u_tilde::uType
    t_tilde::tType
    slope::uType
    λ::λType
end

function get_spline_ends(u, Δu, λ)
    T = promote_type(eltype(u), eltype(Δu), typeof(λ))
    u_tilde = Vector{T}(undef, 2 * length(u))
    u_tilde[1] = u[1]
    u_tilde[2:2:(end - 1)] = u[1:(end - 1)] .+ (λ / 2) .* Δu[2:(end - 1)]
    u_tilde[3:2:end] = u[2:end] .- (λ / 2) .* Δu[2:(end - 1)]
    u_tilde[end] = u[end]
    return u_tilde
end

function SmoothedLinearParameterCache(u::AbstractVector, t, λ, cache_parameters)
    @assert cache_parameters "Parameter caching is mandatory for SmoothedLinearInterpolation"

    T = promote_type(eltype(u), eltype(t), typeof(λ))
    T = T <: Integer ? float(T) : T
    uf = T.(u)
    tf = T.(t)
    λ = T(λ)

    Δu = diff(uf)
    Δt = diff(tf)
    pushfirst!(Δt, last(Δt))
    push!(Δt, first(Δt))
    pushfirst!(Δu, last(Δu))
    push!(Δu, first(Δu))
    ΔΔu = diff(Δu)
    ΔΔt = diff(Δt)
    u_tilde = get_spline_ends(uf, Δu, λ)
    t_tilde = get_spline_ends(tf, Δt, λ)
    slope = Δu ./ Δt

    return SmoothedLinearParameterCache(
        Δu, Δt, ΔΔu, ΔΔt, u_tilde, t_tilde, slope, λ
    )
end

struct SmoothedConstantParameterCache{dType, cType}
    d::dType
    c::cType
end

Base.@constprop :aggressive function SmoothedConstantParameterCache(
        u, t, cache_parameters, d_max, extrapolation_left, extrapolation_right
    )
    return if cache_parameters
        d, c = if d_max isa Number &&
                extrapolation_left isa ExtrapolationType.T &&
                extrapolation_right isa ExtrapolationType.T
            parameters = _map_knots(
                t,
                i -> smoothed_constant_interpolation_parameters(
                    u, t, d_max, i, extrapolation_left, extrapolation_right
                ),
            )
            _unzip_parameters(parameters, Val(2))
        else
            # Preserve broadcasting of per-knot limits and flags.
            parameters = smoothed_constant_interpolation_parameters.(
                Ref(u), Ref(t), d_max, eachindex(t), extrapolation_left, extrapolation_right
            )
            _stack_parameters(parameters)
        end
        SmoothedConstantParameterCache(d, c)
    else
        SmoothedConstantParameterCache(_empty_cache(t, eltype(t)), _empty_cache(t, eltype(u)))
    end
end

function smoothed_constant_interpolation_parameters(
        u, t, d_max, idx, extrapolation_left, extrapolation_right
    )
    n = length(t)
    return if isone(idx) || (idx == n)
        # If extrapolation is periodic, make the transition differentiable
        if extrapolation_left == extrapolation_right == ExtrapolationType.Periodic
            min(t[end] - t[end - 1], t[2] - t[1], 2d_max) / 2,
                (_u_view(u, 1) - _u_view(u, n - 1)) / 2
        elseif (idx == n) && (
                extrapolation_right in (
                    ExtrapolationType.Constant, ExtrapolationType.Extension,
                )
            )
            min(t[end] - t[end - 1], 2d_max) / 2, (_u_view(u, n) - _u_view(u, n - 1)) / 2
        else
            d = isone(idx) ? min(t[2] - t[1], 2d_max) / 2 :
                min(t[end] - t[end - 1], 2d_max) / 2
            d, zero(_u_view(u, 1) / 2)
        end
    else
        min(t[idx] - t[idx - 1], t[idx + 1] - t[idx], 2d_max) / 2,
            (_u_view(u, idx) - _u_view(u, idx - 1)) / 2
    end
end

struct QuadraticParameterCache{αType, βType}
    α::αType
    β::βType
end

Base.@constprop :aggressive function QuadraticParameterCache(u, t, cache_parameters, mode)
    return if cache_parameters
        α, β = if mode isa Symbol
            parameters = _map_segments(
                t, i -> quadratic_interpolation_parameters(u, t, i, mode)
            )
            _unzip_parameters(parameters, Val(2))
        else
            parameters = quadratic_interpolation_parameters.(
                Ref(u), Ref(t), 1:(length(t) - 1), mode
            )
            _stack_parameters(parameters)
        end
        QuadraticParameterCache(α, β)
    else
        α, _ = quadratic_interpolation_parameters(u, t, 1, mode)
        QuadraticParameterCache(_empty_cache(t, typeof(α)), _empty_cache(t, typeof(α)))
    end
end

function quadratic_interpolation_parameters(u, t, idx, mode)
    # Adjust mode at boundaries
    if idx == 1
        mode = :Forward
    elseif idx == length(t) - 1
        mode = :Backward
    end

    t₀ = t[idx]
    u₀ = _u_view(u, idx)

    t₁ = t[idx + 1]
    u₁ = _u_view(u, idx + 1)

    t₂, u₂ = if mode == :Backward
        t[idx - 1], _u_view(u, idx - 1)
    else
        t[idx + 2], _u_view(u, idx + 2)
    end

    Δt₁ = t₁ - t₀
    Δt₂ = t₂ - t₀
    Δt = t₂ - t₁
    s₁ = @. (u₁ - u₀) / Δt₁
    s₂ = @. (u₂ - u₀) / Δt₂
    α = @. (s₂ - s₁) / Δt
    β = @. s₁ - α * Δt₁

    return α, β
end

struct QuadraticSplineParameterCache{αType, βType}
    α::αType
    β::βType
end

Base.@constprop :aggressive function QuadraticSplineParameterCache(u, t, k, c, cache_parameters)
    return if cache_parameters
        parameters = _map_segments(
            t, i -> quadratic_spline_parameters(u, t, k, c, i)
        )
        α, β = _unzip_parameters(parameters, Val(2))
        QuadraticSplineParameterCache(α, β)
    else
        α, β = quadratic_spline_parameters(u, t, k, c, 1)
        QuadraticSplineParameterCache(_empty_cache(t, typeof(α)), _empty_cache(t, typeof(β)))
    end
end

function quadratic_spline_parameters(u, t, k, c, idx)
    uᵢ₊ = if length(t) == 2
        # For 2 data points the knot vector has boundary multiplicity 2 < degree + 1,
        # so the B-spline basis cannot be evaluated at interior points; the spline
        # degenerates to the linear interpolant (α = 0, β = u₂ - u₁).
        (_u_view(u, 1) + _u_view(u, 2)) / 2
    else
        tᵢ₊ = (t[idx] + t[idx + 1]) / 2
        # Value of the spline at the segment midpoint via the (degree 2) B-spline basis.
        # The three nonzero basis values are evaluated into local variables rather than a
        # shared scratch buffer so that evaluation is reentrant / thread-safe (#532).
        # `tᵢ₊` is always interior, so only the non-boundary branch of the Cox-de Boor
        # recursion is needed (cf. `spline_coefficients!`).
        # `k` is `[t[1], t[1], t[1], t[2], ..., t[n-2], t[n], t[n], t[n]]`, so the knot
        # span containing the midpoint of segment `idx ∈ 1:(n-1)` is always `min(idx + 2, n)`.
        i = min(idx + 2, length(t))
        ki = k[i]
        kip1 = k[i + 1]
        w₁ = (kip1 - tᵢ₊) / (kip1 - ki)
        w₂ = one(w₁) - w₁
        a₁ = w₁ / (kip1 - k[i - 1])
        a₂ = w₂ / (k[i + 2] - ki)
        N₁ = (kip1 - tᵢ₊) * a₁
        N₂ = (tᵢ₊ - k[i - 1]) * a₁ + (k[i + 2] - tᵢ₊) * a₂
        N₃ = (tᵢ₊ - ki) * a₂
        # Seed the accumulator with `zero(_u_view(u, 1))` (as the buffer-based version did)
        # so `uᵢ₊` keeps the element type of `u` for vector/array-valued data.
        uᵢ₊ = zero(_u_view(u, 1))
        uᵢ₊ += N₁ * _u_view(c, i - 2)
        uᵢ₊ += N₂ * _u_view(c, i - 1)
        uᵢ₊ += N₃ * _u_view(c, i)
        uᵢ₊
    end
    α = 2 * (_u_view(u, idx + 1) + _u_view(u, idx)) - 4uᵢ₊
    β = 4 * (uᵢ₊ - _u_view(u, idx)) - (_u_view(u, idx + 1) - _u_view(u, idx))
    return α, β
end

struct CubicSplineParameterCache{c1Type, c2Type}
    c₁::c1Type
    c₂::c2Type
end

Base.@constprop :aggressive function CubicSplineParameterCache(u, h, z, cache_parameters)
    return if cache_parameters
        parameters = if u isa AbstractVector
            _map_segments(u, i -> cubic_spline_parameters(u, h, z, i))
        else
            _map_cache(h, i -> cubic_spline_parameters(u, h, z, i), size(u)[end] - 1)
        end
        c₁, c₂ = _unzip_parameters(parameters, Val(2))
        CubicSplineParameterCache(c₁, c₂)
    else
        c₁, _ = cubic_spline_parameters(u, h, z, 1)
        proto = u isa AbstractVector ? u : h
        CubicSplineParameterCache(
            _empty_cache(proto, typeof(c₁)), _empty_cache(proto, typeof(c₁))
        )
    end
end

function cubic_spline_parameters(u::AbstractVector, h, z, idx)
    c₁ = (u[idx + 1] / h[idx + 1] - z[idx + 1] * h[idx + 1] / 6)
    c₂ = (u[idx] / h[idx + 1] - z[idx] * h[idx + 1] / 6)
    return c₁, c₂
end

function cubic_spline_parameters(u::AbstractArray, h, z, idx)
    c₁ = (_u_view(u, idx + 1) / h[idx + 1] - _u_view(z, idx + 1) * h[idx + 1] / 6)
    c₂ = (_u_view(u, idx) / h[idx + 1] - _u_view(z, idx) * h[idx + 1] / 6)
    return c₁, c₂
end

struct CubicHermiteParameterCache{c1Type, c2Type}
    c₁::c1Type
    c₂::c2Type
end

Base.@constprop :aggressive function CubicHermiteParameterCache(du, u, t, cache_parameters)
    return if cache_parameters
        parameters = _map_segments(
            t, i -> cubic_hermite_spline_parameters(du, u, t, i)
        )
        c₁, c₂ = _unzip_parameters(parameters, Val(2))
        CubicHermiteParameterCache(c₁, c₂)
    else
        c₁, _ = cubic_hermite_spline_parameters(du, u, t, 1)
        CubicHermiteParameterCache(
            _empty_cache(t, typeof(c₁)), _empty_cache(t, typeof(c₁))
        )
    end
end

# Promote fixed-width integers before subtracting: promotion by the later division
# is too late to prevent signed overflow or unsigned wraparound.
_wide_diff(b, a) = b - a
@inline function _wide_diff(
        b::Union{Int8, Int16, Int32, Int64, Int128, UInt8, UInt16, UInt32, UInt64, UInt128},
        a::Union{Int8, Int16, Int32, Int64, Int128, UInt8, UInt16, UInt32, UInt64, UInt128}
    )
    # Preserve native arithmetic for the widest integers; widening them creates BigInt.
    (sizeof(b) == 16 || sizeof(a) == 16) && return b - a
    return signed(widen(b)) - signed(widen(a))
end
_wide_diff(b::AbstractArray, a::AbstractArray) = _wide_diff.(b, a)

# Keep native Int64 subtraction in the evaluation hot path, as on master.
# Narrow and unsigned data still need widening before their differences.
_hermite_diff(b, a) = _wide_diff(b, a)
_hermite_diff(b::Int64, a::Int64) = b - a
_hermite_diff(b::AbstractArray, a::AbstractArray) = _hermite_diff.(b, a)

function cubic_hermite_spline_parameters(du, u, t, idx)
    Δt = _hermite_diff(t[idx + 1], t[idx])
    u₀ = _u_view(u, idx)
    u₁ = _u_view(u, idx + 1)
    du₀ = _u_view(du, idx)
    du₁ = _u_view(du, idx + 1)
    δu = _hermite_diff(u₁, u₀) - du₀ * Δt
    # Promote the square as division would, retaining Rational/Float32 data types.
    Δt² = Δt isa Integer ? (Δt * (one(eltype(δu)) / one(Δt)))^2 : Δt^2
    c₁ = δu / Δt²
    c₂ = (_hermite_diff(du₁, du₀) - 2c₁ * Δt) / Δt²
    return c₁, c₂
end

struct QuinticHermiteParameterCache{c1Type, c2Type, c3Type}
    c₁::c1Type
    c₂::c2Type
    c₃::c3Type
end

Base.@constprop :aggressive function QuinticHermiteParameterCache(ddu, du, u, t, cache_parameters)
    return if cache_parameters
        parameters = _map_segments(
            t, i -> quintic_hermite_spline_parameters(ddu, du, u, t, i)
        )
        c₁, c₂, c₃ = _unzip_parameters(parameters, Val(3))
        QuinticHermiteParameterCache(c₁, c₂, c₃)
    else
        c₁, _, _ = quintic_hermite_spline_parameters(ddu, du, u, t, 1)
        QuinticHermiteParameterCache(
            _empty_cache(t, typeof(c₁)),
            _empty_cache(t, typeof(c₁)),
            _empty_cache(t, typeof(c₁)),
        )
    end
end

function quintic_hermite_spline_parameters(ddu, du, u, t, idx)
    Δt = t[idx + 1] - t[idx]
    u₀ = _u_view(u, idx)
    u₁ = _u_view(u, idx + 1)
    du₀ = _u_view(du, idx)
    du₁ = _u_view(du, idx + 1)
    ddu₀ = _u_view(ddu, idx)
    ddu₁ = _u_view(ddu, idx + 1)
    c₁ = (u₁ - u₀ - du₀ * Δt - ddu₀ * Δt^2 / 2) / Δt^3
    c₂ = (3u₀ - 3u₁ + 2(du₀ + du₁ / 2)Δt + ddu₀ * Δt^2 / 2) / Δt^4
    c₃ = (6u₁ - 6u₀ - 3(du₀ + du₁)Δt + (ddu₁ - ddu₀)Δt^2 / 2) / Δt^5
    return c₁, c₂, c₃
end

struct LagrangeParameterCache{wType, wuType}
    w::wType
    wu::wuType
end

# Barycentric weights `w[i] = 1 / ∏_{j≠i} (t[i] - t[j])`, computed once so that
# `_interpolate`/`_derivative` can evaluate in O(n) instead of O(n²) per call.
function LagrangeParameterCache(u::AbstractVector, t::AbstractVector)
    n = length(t)
    w = zeros(eltype(t), n)
    for i in 1:n
        mult = one(eltype(t))
        for j in 1:n
            i != j && (mult *= (t[i] - t[j]))
        end
        w[i] = inv(mult)
    end
    wu = w .* u
    return LagrangeParameterCache{typeof(w), typeof(wu)}(w, wu)
end

function LagrangeParameterCache(u::AbstractMatrix, t::AbstractVector)
    n = length(t)
    w = zeros(eltype(t), n)
    for i in 1:n
        mult = one(eltype(t))
        for j in 1:n
            i != j && (mult *= (t[i] - t[j]))
        end
        w[i] = inv(mult)
    end
    wu = u .* w'
    return LagrangeParameterCache{typeof(w), typeof(wu)}(w, wu)
end
