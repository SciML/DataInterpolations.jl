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
# and one-based. Sample representations with variable lengths, empty values,
# offset axes or non-real elements are excluded: their symbolic calls must keep
# the whole-value form so code generation evaluates them once and preserves
# their runtime shape and values.
function _array_output_axes(interp::AbstractInterpolation)
    u = interp.u
    if u isa AbstractVector{<:Real}
        return nothing
    elseif u isa AbstractArray{<:Real}
        output_axes = Base.front(axes(u))
    elseif u isa AbstractVector{<:AbstractArray{<:Real}}
        isempty(u) && return nothing
        sample_axes = axes(first(u))
        all(sample -> axes(sample) == sample_axes, u) || return nothing
        isempty(sample_axes) && return nothing
        output_axes = sample_axes
    else
        return nothing
    end
    isempty(output_axes) && return nothing
    all(axis -> axis isa AbstractUnitRange && !isempty(axis) && first(axis) == 1, output_axes) ||
        return nothing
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
struct _SymbolicScaledInterpolationCall{I <: AbstractInterpolation}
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

function (op::_SymbolicScaledInterpolationCall)(x::SymbolicUtils.BasicSymbolic{T}, s) where {T}
    @assert !SymbolicUtils.is_array_shape(SymbolicUtils.shape(x))
    @assert SymbolicUtils.symtype(x) <: Real
    return Symbolics.term(op, x, s; vartype = T)
end
function (op::_SymbolicScaledInterpolationCall)(x::Number, s::Number)
    value = op.order == 0 ? op.interp(x) : derivative(op.interp, x, op.order)
    return s * value
end
function (op::_SymbolicScaledInterpolationCall)(x::Num, s::Real)
    unwrapped_s = s isa Num ? SymbolicUtils.unwrap(s) : s
    return Symbolics.wrap(op(SymbolicUtils.unwrap(x), unwrapped_s))
end
function SymbolicUtils.promote_symtype(
        op::_SymbolicScaledInterpolationCall, tx::Type, ts::Type
    )
    axes = _array_output_axes(op.interp)
    axes === nothing && return Real
    return Array{Real, length(axes)}
end
function SymbolicUtils.promote_shape(
        op::_SymbolicScaledInterpolationCall, sx::SymbolicUtils.ShapeT,
        ss::SymbolicUtils.ShapeT
    )
    @nospecialize sx ss
    axes = _array_output_axes(op.interp)
    axes === nothing && return SymbolicUtils.ShapeVecT()
    return SymbolicUtils.ShapeVecT(map(Base.OneTo, length.(axes)))
end

# Array-valued symbolic expressions that preserve their shape and evaluate as a
# single symbolic array during code generation.
abstract type _AbstractSymbolicArray{N} <: AbstractArray{Num, N} end

# An array-valued symbolic interpolation result. It stays a single array-shaped
# term for code generation and `Differential`, instead of duplicating the
# interpolation call once per output component.
struct SymbolicInterpolationArray{N, I <: AbstractInterpolation} <: _AbstractSymbolicArray{N}
    value::Symbolics.Arr{Num, N}
    interp::I
    t::Num
    order::Int
end

# An array-shaped symbolic expression that is not itself an interpolation call,
# such as a scaled interpolation or the component-wise derivative fallback. It
# remains one array-valued expression for code generation and supports nested
# differentiation.
struct SymbolicArray{N} <: _AbstractSymbolicArray{N}
    value::Symbolics.Arr{Num, N}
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

Base.size(A::_AbstractSymbolicArray) = size(A.value)
Base.axes(A::_AbstractSymbolicArray) = map(Base.OneTo, size(A.value))
Base.length(A::_AbstractSymbolicArray) = length(A.value)
Base.getindex(A::_AbstractSymbolicArray, I...) = getindex(A.value, I...)
Base.IndexStyle(::Type{<:_AbstractSymbolicArray}) = IndexCartesian()

function _scaled_interpolation_value(A::SymbolicInterpolationArray, factor::Real)
    x = SymbolicUtils.unwrap(A.t)
    unwrapped_factor = factor isa Num ? SymbolicUtils.unwrap(factor) : factor
    value = _SymbolicScaledInterpolationCall(
        A.interp, A.order, _interpolation_token(A.interp)
    )(x, unwrapped_factor)
    return value isa Symbolics.Arr ? value : Symbolics.wrap(value)
end
function Base.:*(x::Real, A::SymbolicInterpolationArray)
    return SymbolicArray(_scaled_interpolation_value(A, x))
end
function Base.:*(A::SymbolicInterpolationArray, x::Real)
    return SymbolicArray(_scaled_interpolation_value(A, x))
end

Symbolics.expand_derivatives(A::_AbstractSymbolicArray, simplify = false; kwargs...) = A
function Symbolics.build_function(A::_AbstractSymbolicArray, args...; kwargs...)
    return Symbolics.build_function(A.value, args...; kwargs...)
end

function _componentwise_differential(value::Symbolics.Arr{Num, N}, D) where {N}
    isinteger(D.order) || throw(ArgumentError("derivative order must be an integer"))
    components = Array{Num, N}(undef, size(value))
    for index in CartesianIndices(axes(value))
        component = value[Tuple(index)...]
        for _ in 1:floor(Int, D.order)
            component = Symbolics.derivative(component, D.x)
        end
        components[index] = component
    end
    return SymbolicArray(Symbolics.Arr{Num, N}(components))
end

# `Differential` on an array-shaped call cannot be expanded by Symbolics. When
# its variable is the interpolation time, use the registered array derivative
# operation directly so the result stays a single callable array term. Other
# derivatives fall back to the scalar component derivative rules, wrapped so
# that another `Differential` stays inside this extension.
function (D::Symbolics.Differential)(A::SymbolicInterpolationArray)
    x = SymbolicUtils.unwrap(A.t)
    if D.order isa Integer && isequal(D.x, x)
        return _interpolation_array(A.interp, A.t, A.order + Int(D.order))
    end
    return _componentwise_differential(A.value, D)
end
function (D::Symbolics.Differential)(A::SymbolicArray)
    return _componentwise_differential(A.value, D)
end

function (s::SymbolicUtils.Substituter)(A::SymbolicInterpolationArray)
    value = s(A.value)
    if value isa Symbolics.Arr
        basic = SymbolicUtils.unwrap(value)
        if SymbolicUtils.iscall(basic)
            op = SymbolicUtils.operation(basic)
            args = SymbolicUtils.arguments(basic)
            if op isa _SymbolicInterpolationCall && op.interp === A.interp &&
                    op.order == A.order && length(args) == 1 &&
                    args[1] isa SymbolicUtils.BasicSymbolic
                t = Symbolics.wrap(args[1])
                return SymbolicInterpolationArray(value, A.interp, t, A.order)
            end
        end
        return SymbolicArray(value)
    end
    return value
end
function (s::SymbolicUtils.Substituter)(A::SymbolicArray)
    value = s(A.value)
    return value isa Symbolics.Arr ? SymbolicArray(value) : value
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
function (interp::AbstractInterpolation)(t::Symbolics.Arr{<:Any, 1})
    if interp.u isa AbstractVector
        return map(interp, t)
    elseif interp.u isa AbstractArray
        # `Symbolics.Arr` axes can be UnitRanges, which Base's generator
        # collection does not support for `stack`; use the regular vector path.
        return stack(interp, [t[i] for i in eachindex(t)])
    end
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
@register_derivative (op::_SymbolicScaledInterpolationCall)(x, s) 1 _SymbolicScaledInterpolationCall(
    op.interp, op.order + 1, op.token
)(x, s)
@register_derivative (op::_SymbolicScaledInterpolationCall)(x, s) 2 _SymbolicInterpolationCall(
    op.interp, op.order, op.token
)(x)
@register_derivative derivative(interp, t, ord) 2 derivative(interp, t, ord + 1)
@register_derivative (interp::AbstractInterpolation)(t) 1 _symbolic_derivative_term(interp, t, 1)

end # module
