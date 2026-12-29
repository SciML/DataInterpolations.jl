module DataInterpolationsSymbolicsExt

using DataInterpolations: AbstractInterpolation, output_dim, output_size
import DataInterpolations: _spline_solve, derivative
using LinearAlgebra: factorize
import Symbolics
using Symbolics: Num, SymbolicUtils, @register_derivative, @register_symbolic

const _SymbolicScalar = Union{Num, SymbolicUtils.BasicSymbolic}

function _spline_solve(A::AbstractMatrix, b::AbstractVecOrMat{<:_SymbolicScalar})
    return eltype(A) <: _SymbolicScalar ? (A \ b) : (factorize(A) \ b)
end

Base.nameof(interp::AbstractInterpolation) = :Interpolation

# Preserve the output shape of the interpolation for symbolic time: scalar-valued
# interpolations stay `Real`, array-valued ones return an array type with the
# same shape as the numeric result.
function SymbolicUtils.promote_symtype(interp::AbstractInterpolation, t::Type)
    d = output_dim(interp)
    d == 0 && return Real
    return Array{Real, d}
end
function SymbolicUtils.promote_shape(interp::AbstractInterpolation, args::SymbolicUtils.ShapeT...)
    @nospecialize args
    d = output_dim(interp)
    d == 0 && return SymbolicUtils.ShapeVecT()
    return SymbolicUtils.ShapeVecT(map(Base.OneTo, output_size(interp)))
end

function (interp::AbstractInterpolation)(x::SymbolicUtils.BasicSymbolic{T}) where {T}
    @assert !SymbolicUtils.is_array_shape(SymbolicUtils.shape(x))
    return Symbolics.term(interp, x; vartype = T)
end
function (interp::AbstractInterpolation)(x::Num)
    result = Symbolics.wrap(interp(SymbolicUtils.unwrap(x)))
    if result isa Symbolics.Arr
        # `Differential` differentiates an `array_literal` elementwise but
        # rejects a single array-shaped term. Scalarizing into an array of
        # component terms keeps symbolic differentiation and code generation
        # working for array-valued interpolations.
        return _array_from_components(Symbolics.scalarize(result))
    end
    return result
end
function _array_from_components(components::AbstractArray{<:Num, N}) where {N}
    return Symbolics.Arr{Num, N}(components)
end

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
