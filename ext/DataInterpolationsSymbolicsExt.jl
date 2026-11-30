module DataInterpolationsSymbolicsExt

using DataInterpolations: AbstractInterpolation
import DataInterpolations: derivative, _akima_weighted_slope, _makima_limited_slope,
    _pchip_edge, _pchip_harmonic, _akima_scale, _akima_scaled_secant,
    _safe_secant, _hermite_c1, _hermite_c2, _akima_c, _akima_d
using Symbolics: Symbolics, Num, unwrap, SymbolicUtils,
    @register_derivative, @register_symbolic

@register_symbolic _safe_secant(b, a, h)
@register_symbolic _hermite_c1(u0, u1, b0, dt)
@register_symbolic _hermite_c2(u0, u1, b0, b1, c1, dt)
@register_symbolic _akima_c(secant, b0, b1, dt)
@register_symbolic _akima_d(secant, b0, b1, dt)
@register_symbolic _akima_scale(s)
@register_symbolic _akima_scaled_secant(m, scale)
@register_symbolic _akima_weighted_slope(w1, w2, a, b)
@register_symbolic _makima_limited_slope(d, dmax, s)
@register_symbolic _pchip_edge(h1, h2, d1, d2)
@register_symbolic _pchip_harmonic(h1, h2, d1, d2)

@register_symbolic (interp::AbstractInterpolation)(t)
Base.nameof(interp::AbstractInterpolation) = :Interpolation

@static if pkgversion(Symbolics) >= v"7"
    @register_symbolic derivative(interp::AbstractInterpolation, t, order::Integer) false
    function SymbolicUtils.promote_symtype(
            ::typeof(derivative), Ti::SymbolicUtils.TypeT,
            Tt::SymbolicUtils.TypeT,
            To::SymbolicUtils.TypeT
        )
        @assert Ti <: AbstractInterpolation
        @assert Tt <: Real
        @assert To <: Integer
        Real
    end
    function SymbolicUtils.promote_shape(
            ::typeof(derivative),
            @nospecialize(shi::SymbolicUtils.ShapeT),
            @nospecialize(sht::SymbolicUtils.ShapeT),
            @nospecialize(sho::SymbolicUtils.ShapeT)
        )
        @assert !SymbolicUtils.is_array_shape(shi)
        @assert !SymbolicUtils.is_array_shape(sht)
        @assert !SymbolicUtils.is_array_shape(sho)
        return SymbolicUtils.ShapeVecT()
    end

    @register_derivative derivative(interp, t, ord) 2 derivative(interp, t, ord + 1)
    @register_derivative (interp::AbstractInterpolation)(t) 1 derivative(interp, t, 1)
else
    function derivative(interp::AbstractInterpolation, t::Num, order = 1)
        Symbolics.wrap(SymbolicUtils.term(derivative, interp, unwrap(t), order))
    end
    SymbolicUtils.promote_symtype(::typeof(derivative), _...) = Real
    function Symbolics.derivative(::typeof(derivative), args::NTuple{3, Any}, ::Val{2})
        Symbolics.unwrap(derivative(args[1], Symbolics.wrap(args[2]), args[3] + 1))
    end

    function Symbolics.derivative(interp::AbstractInterpolation, args::NTuple{1, Any}, ::Val{1})
        Symbolics.unwrap(derivative(interp, Symbolics.wrap(args[1])))
    end
end

end # module
