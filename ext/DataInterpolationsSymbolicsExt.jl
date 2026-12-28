module DataInterpolationsSymbolicsExt

using DataInterpolations: AbstractInterpolation
import DataInterpolations: _spline_solve, derivative
using LinearAlgebra: factorize
using Symbolics: Num, SymbolicUtils, @register_derivative, @register_symbolic

const _SymbolicScalar = Union{Num, SymbolicUtils.BasicSymbolic}

function _spline_solve(A::AbstractMatrix, b::AbstractVecOrMat{<:_SymbolicScalar})
    return eltype(A) <: _SymbolicScalar ? (A \ b) : (factorize(A) \ b)
end

@register_symbolic (interp::AbstractInterpolation)(t)
Base.nameof(interp::AbstractInterpolation) = :Interpolation

@register_symbolic derivative(interp::AbstractInterpolation, t, order::Integer) false
function SymbolicUtils.promote_symtype(
        ::typeof(derivative), Ti::SymbolicUtils.TypeT,
        Tt::SymbolicUtils.TypeT,
        To::SymbolicUtils.TypeT
    )
    @assert Ti <: AbstractInterpolation
    @assert Tt <: Real
    @assert To <: Integer
    return Real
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

end # module
