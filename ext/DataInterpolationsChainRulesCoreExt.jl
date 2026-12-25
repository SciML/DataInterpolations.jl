module DataInterpolationsChainRulesCoreExt

using DataInterpolations: _interpolate, derivative, AbstractInterpolation,
    LinearInterpolation, QuadraticInterpolation,
    LagrangeInterpolation, AkimaInterpolation,
    BSplineInterpolation, BSplineApprox, get_idx,
    munge_data
using ChainRulesCore: ChainRulesCore, NoTangent, Tangent, ZeroTangent, unthunk

# `A.iguesser.v === A.t`: the guesser holds an alias of the knot vector, so a
# cotangent arriving through `iguesser.v` is a cotangent on `t` itself and
# must be summed into the `t` slot, not dropped. The guesser's other fields
# (`idx_prev`, `linear_lookup`) are discrete search state with no tangent.
function _t_tangent(ΔA)
    Δiguesser = unthunk(ΔA.iguesser)
    Δv = Δiguesser isa Tangent ? unthunk(Δiguesser.v) : ZeroTangent()
    return unthunk(ΔA.t) + Δv
end

function ChainRulesCore.rrule(::typeof(munge_data), u, t)
    u_out, t_out = munge_data(u, t)

    # For now modifications by munge_data not supported
    @assert (u == u_out && t == t_out)

    munge_data_pullback = Δ -> (NoTangent(), Δ[1], Δ[2])
    return (u_out, t_out), munge_data_pullback
end

function ChainRulesCore.rrule(
        ::Type{LinearInterpolation}, u, t, I, p, extrapolation_left,
        extrapolation_right, cache_parameters, t_props
    )
    A = LinearInterpolation(
        u, t, I, p, extrapolation_left, extrapolation_right, cache_parameters, t_props
    )
    function LinearInterpolation_pullback(ΔA)
        ΔA = unthunk(ΔA)
        df = NoTangent()
        du = ΔA.u
        dt = _t_tangent(ΔA)
        dI = ΔA.I
        dp = ΔA.p
        dextrapolation_left = NoTangent()
        dextrapolation_right = NoTangent()
        dcache_parameters = NoTangent()
        dt_props = ΔA.t_props
        return df, du, dt, dI, dp, dextrapolation_left, dextrapolation_right,
            dcache_parameters, dt_props
    end

    return A, LinearInterpolation_pullback
end

function ChainRulesCore.rrule(
        ::Type{QuadraticInterpolation}, u, t, I, p, mode, extrapolation_left,
        extrapolation_right, cache_parameters, t_props
    )
    A = QuadraticInterpolation(
        u, t, I, p, mode, extrapolation_left, extrapolation_right, cache_parameters,
        t_props
    )
    function QuadraticInterpolation_pullback(ΔA)
        ΔA = unthunk(ΔA)
        df = NoTangent()
        du = ΔA.u
        dt = _t_tangent(ΔA)
        dI = ΔA.I
        dp = ΔA.p
        dmode = NoTangent()
        dextrapolation_left = NoTangent()
        dextrapolation_right = NoTangent()
        dcache_parameters = NoTangent()
        dt_props = ΔA.t_props
        return df, du, dt, dI, dp, dmode, dextrapolation_left, dextrapolation_right,
            dcache_parameters, dt_props
    end

    return A, QuadraticInterpolation_pullback
end

function u_tangent(A::LinearInterpolation, t, Δ)
    out = zero.(A.u)
    idx = get_idx(A, t, A.iguesser)
    t_factor = (t - A.t[idx]) / (A.t[idx + 1] - A.t[idx])
    if out isa AbstractVector{<:Number}
        out[idx] = Δ * (one(eltype(out)) - t_factor)
        out[idx + 1] = Δ * t_factor
    elseif out isa AbstractMatrix
        out[:, idx] = Δ * (one(eltype(out)) - t_factor)
        out[:, idx + 1] = Δ * t_factor
    else
        @. out[idx] = Δ * (true - t_factor)
        @. out[idx + 1] = Δ * t_factor
    end
    return out
end

function _quad_interp_indices(A::QuadraticInterpolation, t::Number, iguess)
    idx = get_idx(A, t, iguess; idx_shift = A.mode == :Backward ? -1 : 0, ub_shift = -2)
    return idx, idx + 1, idx + 2
end

function u_tangent(A::QuadraticInterpolation, t, Δ)
    out = zero.(A.u)
    i₀, i₁, i₂ = _quad_interp_indices(A, t, A.iguesser)
    t₀ = A.t[i₀]
    t₁ = A.t[i₁]
    t₂ = A.t[i₂]
    Δt₀ = t₁ - t₀
    Δt₁ = t₂ - t₁
    Δt₂ = t₂ - t₀
    Δt_rel₀ = t - A.t[i₀]
    Δt_rel₁ = t - A.t[i₁]
    Δt_rel₂ = t - A.t[i₂]
    if out isa AbstractVector{<:Number}
        out[i₀] = Δ * Δt_rel₁ * Δt_rel₂ / (Δt₀ * Δt₂)
        out[i₁] = -Δ * Δt_rel₀ * Δt_rel₂ / (Δt₀ * Δt₁)
        out[i₂] = Δ * Δt_rel₀ * Δt_rel₁ / (Δt₂ * Δt₁)
    elseif out isa AbstractMatrix
        out[:, i₀] = Δ * Δt_rel₁ * Δt_rel₂ / (Δt₀ * Δt₂)
        out[:, i₁] = -Δ * Δt_rel₀ * Δt_rel₂ / (Δt₀ * Δt₁)
        out[:, i₂] = Δ * Δt_rel₀ * Δt_rel₁ / (Δt₂ * Δt₁)
    else
        @. out[i₀] = Δ * Δt_rel₁ * Δt_rel₂ / (Δt₀ * Δt₂)
        @. out[i₁] = -Δ * Δt_rel₀ * Δt_rel₂ / (Δt₀ * Δt₁)
        @. out[i₂] = Δ * Δt_rel₀ * Δt_rel₁ / (Δt₂ * Δt₁)
    end
    return out
end

function u_tangent(A, t, Δ)
    return NoTangent()
end

function ChainRulesCore.rrule(
        ::typeof(_interpolate),
        A::Union{
            LinearInterpolation,
            QuadraticInterpolation,
            LagrangeInterpolation,
            AkimaInterpolation,
            BSplineInterpolation,
            BSplineApprox,
        },
        t::Number
    )
    deriv = derivative(A, t)
    function interpolate_pullback(Δ)
        return (NoTangent(), Tangent{typeof(A)}(; u = u_tangent(A, t, Δ)), sum(deriv .* Δ))
    end
    return _interpolate(A, t), interpolate_pullback
end

function ChainRulesCore.frule(
        (_, _, Δt), ::typeof(_interpolate), A::AbstractInterpolation,
        t::Number
    )
    return _interpolate(A, t), derivative(A, t) * Δt
end

function ChainRulesCore.frule((_, Δt), A::AbstractInterpolation, t::Number)
    return A(t), derivative(A, t) * Δt
end

end # module
