module DataInterpolationsSymbolicsExt

using DataInterpolations: AbstractInterpolation
import DataInterpolations: _spline_solve, derivative
using LinearAlgebra: factorize
import Symbolics
using Symbolics: Num, SymbolicUtils, @register_derivative, @register_symbolic

const _SymbolicScalar = Union{Num, SymbolicUtils.BasicSymbolic}

function _spline_solve(A::AbstractMatrix, b::AbstractVecOrMat{<:_SymbolicScalar})
    return eltype(A) <: _SymbolicScalar ? (A \ b) : (factorize(A) \ b)
end

Base.nameof(interp::AbstractInterpolation) = :Interpolation

# The axes of one output value when they are guaranteed to be static, nonempty
# and one-based. Sample representations with variable lengths, empty values or
# offset axes are excluded: their symbolic calls must keep the whole-value form
# so code generation evaluates them once and preserves their runtime shape.
function _array_output_axes(interp::AbstractInterpolation)
    u = interp.u
    if u isa AbstractVector{<:Number}
        return nothing
    elseif u isa AbstractArray{<:Number}
        output_axes = Base.front(axes(u))
    elseif u isa AbstractVector{<:AbstractArray{<:Number}}
        isempty(u) && return nothing
        sample_axes = axes(first(u))
        all(sample -> axes(sample) == sample_axes, u) || return nothing
        isempty(sample_axes) && return nothing
        output_axes = sample_axes
    else
        return nothing
    end
    isempty(output_axes) && return nothing
    all(axis -> axis isa Base.OneTo && !isempty(axis), output_axes) || return nothing
    return output_axes
end

function SymbolicUtils.promote_symtype(interp::AbstractInterpolation, t::Type)
    axes = _array_output_axes(interp)
    axes === nothing && return Real
    return Array{Real, length(axes)}
end
function SymbolicUtils.promote_shape(interp::AbstractInterpolation, args::SymbolicUtils.ShapeT...)
    @nospecialize args
    axes = _array_output_axes(interp)
    axes === nothing && return SymbolicUtils.ShapeVecT()
    return SymbolicUtils.ShapeVecT(map(Base.OneTo, length.(axes)))
end

# A callable for array-valued symbolic interpolations and their derivatives.
# The interpolation instance, derivative order and identity token are part of
# the callable, so equal-looking interpolation literals do not share generated
# code while registered derivatives keep the result array-shaped.
struct _SymbolicInterpolationCall{I <: AbstractInterpolation}
    interp::I
    order::Int
    token::UInt
end
function _interpolation_token(interp::AbstractInterpolation)
    return hash((objectid(interp), objectid(interp.u), objectid(interp.t)))
end
function (op::_SymbolicInterpolationCall)(x::SymbolicUtils.BasicSymbolic{T}) where {T}
    @assert !SymbolicUtils.is_array_shape(SymbolicUtils.shape(x))
    @assert SymbolicUtils.symtype(x) <: Real
    return Symbolics.term(op, x; vartype = T)
end
function (op::_SymbolicInterpolationCall)(x::Num)
    return Symbolics.wrap(op(SymbolicUtils.unwrap(x)))
end
function (op::_SymbolicInterpolationCall)(x::Number)
    return op.order == 0 ? op.interp(x) : derivative(op.interp, x, op.order)
end
function SymbolicUtils.promote_symtype(op::_SymbolicInterpolationCall, t::Type)
    axes = _array_output_axes(op.interp)
    axes === nothing && return Real
    return Array{Real, length(axes)}
end
function SymbolicUtils.promote_shape(
        op::_SymbolicInterpolationCall, args::SymbolicUtils.ShapeT...
    )
    @nospecialize args
    axes = _array_output_axes(op.interp)
    axes === nothing && return SymbolicUtils.ShapeVecT()
    return SymbolicUtils.ShapeVecT(map(Base.OneTo, length.(axes)))
end

# An array-valued symbolic interpolation result. It stays a single array-shaped
# term for code generation and `Differential`, instead of duplicating the
# interpolation call once per output component.
struct SymbolicInterpolationArray{N, I <: AbstractInterpolation} <: AbstractArray{Num, N}
    value::Symbolics.Arr{Num, N}
    interp::I
    t::Num
    order::Int
end

function _interpolation_array(interp::AbstractInterpolation, t::Num, order::Integer)
    x = SymbolicUtils.unwrap(t)
    value = Symbolics.wrap(
        _SymbolicInterpolationCall(
            interp, Int(order), _interpolation_token(interp)
        )(x)
    )
    value isa Symbolics.Arr || error("expected an array-valued interpolation result")
    return SymbolicInterpolationArray(value, interp, t, Int(order))
end

Base.size(A::SymbolicInterpolationArray) = size(A.value)
Base.axes(A::SymbolicInterpolationArray) = map(Base.OneTo, size(A.value))
Base.length(A::SymbolicInterpolationArray) = length(A.value)
Base.getindex(A::SymbolicInterpolationArray, I...) = getindex(A.value, I...)
Base.IndexStyle(::Type{<:SymbolicInterpolationArray}) = IndexCartesian()

# `Differential` on an array-shaped call cannot be expanded by Symbolics. When
# its variable is the interpolation time, use the registered array derivative
# operation directly so the result stays a single callable array term. Other
# derivatives fall back to the scalar component derivative rules.
function (D::Symbolics.Differential)(A::SymbolicInterpolationArray)
    x = SymbolicUtils.unwrap(A.t)
    if D.order isa Integer && isequal(D.x, x)
        return _interpolation_array(A.interp, A.t, A.order + Int(D.order))
    end
    isinteger(D.order) || throw(ArgumentError("derivative order must be an integer"))
    components = Array{Num, ndims(A.value)}(undef, size(A.value))
    for index in CartesianIndices(axes(A.value))
        value = A.value[Tuple(index)...]
        for _ in 1:floor(Int, D.order)
            value = Symbolics.derivative(value, D.x)
        end
        components[index] = value
    end
    return Symbolics.Arr{Num, ndims(A.value)}(components)
end

Symbolics.expand_derivatives(A::SymbolicInterpolationArray, simplify = false; kwargs...) = A
function Symbolics.build_function(A::SymbolicInterpolationArray, args...; kwargs...)
    return Symbolics.build_function(A.value, args...; kwargs...)
end

function (interp::AbstractInterpolation)(x::SymbolicUtils.BasicSymbolic{T}) where {T}
    @assert !SymbolicUtils.is_array_shape(SymbolicUtils.shape(x))
    @assert SymbolicUtils.symtype(x) <: Real
    if _array_output_axes(interp) !== nothing
        return _SymbolicInterpolationCall(
            interp, 0, _interpolation_token(interp)
        )(x)
    end
    return Symbolics.term(interp, x; vartype = T)
end
function (interp::AbstractInterpolation)(x::Num)
    result = Symbolics.wrap(interp(SymbolicUtils.unwrap(x)))
    if result isa Symbolics.Arr
        return SymbolicInterpolationArray(result, interp, x, 0)
    end
    return result
end
function (interp::AbstractInterpolation)(x::Symbolics.Arr)
    throw(
        ArgumentError(
            "interpolation at a raw symbolic array is not supported; evaluate it at scalar times instead"
        )
    )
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

function _symbolic_derivative_term(interp::AbstractInterpolation, t, order::Integer)
    return _array_output_axes(interp) === nothing ? derivative(interp, t, order) :
        _SymbolicInterpolationCall(
            interp, Int(order), _interpolation_token(interp)
        )(t)
end

@register_derivative (op::_SymbolicInterpolationCall)(t) 1 _SymbolicInterpolationCall(
    op.interp, op.order + 1, op.token
)(t)
@register_derivative derivative(interp, t, ord) 2 derivative(interp, t, ord + 1)
@register_derivative (interp::AbstractInterpolation)(t) 1 _symbolic_derivative_term(interp, t, 1)

end # module
