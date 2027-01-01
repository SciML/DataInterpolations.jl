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

# Let the wrappers participate in symbolic dictionary lookup like
# `Symbolics.Arr`, so rules keyed by an interpolation also match its backing
# term when traversing a container or running a reusable Substituter.
SymbolicUtils.unwrap(A::_AbstractSymbolicArray) = SymbolicUtils.unwrap(A.value)
Base.hash(A::_AbstractSymbolicArray, h::UInt) = hash(SymbolicUtils.unwrap(A), h)
function Base.isequal(A::_AbstractSymbolicArray, B::_AbstractSymbolicArray)
    return isequal(SymbolicUtils.unwrap(A), SymbolicUtils.unwrap(B))
end
Base.isequal(A::_AbstractSymbolicArray, B::SymbolicUtils.BasicSymbolic) =
    isequal(SymbolicUtils.unwrap(A), B)
Base.isequal(B::SymbolicUtils.BasicSymbolic, A::_AbstractSymbolicArray) =
    isequal(B, SymbolicUtils.unwrap(A))
Base.isequal(A::_AbstractSymbolicArray, B::Symbolics.Arr) =
    isequal(SymbolicUtils.unwrap(A), B)
Base.isequal(B::Symbolics.Arr, A::_AbstractSymbolicArray) =
    isequal(B, SymbolicUtils.unwrap(A))

function _as_symbolic_array(value)
    value isa Symbolics.Arr && return value
    wrapped = Symbolics.wrap(value)
    wrapped isa Symbolics.Arr || error("expected an array-valued symbolic result")
    return wrapped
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

function Base.:*(x::Real, A::_AbstractSymbolicArray)
    return SymbolicArray(_as_symbolic_array(x * A.value))
end
function Base.:*(A::_AbstractSymbolicArray, x::Real)
    return SymbolicArray(_as_symbolic_array(A.value * x))
end
function _divide_symbolic_array(A::_AbstractSymbolicArray, x)
    return SymbolicArray(_as_symbolic_array(A.value / x))
end
Base.:/(A::_AbstractSymbolicArray, x::Real) = _divide_symbolic_array(A, x)
Base.:/(A::_AbstractSymbolicArray, x::Num) = _divide_symbolic_array(A, x)

function Symbolics.expand_derivatives(
        A::SymbolicInterpolationArray, simplify = false; kwargs...
    )
    t = Symbolics.expand_derivatives(A.t, simplify; kwargs...)
    return _interpolation_array(A.interp, t, A.order)
end

function _collect_interpolation_calls!(calls, seen, expr)
    expr in seen && return calls
    push!(seen, expr)
    SymbolicUtils.iscall(expr) || return calls
    operation = SymbolicUtils.operation(expr)
    if operation isa _SymbolicInterpolationCall
        push!(calls, expr)
        return calls
    end
    for argument in SymbolicUtils.arguments(expr)
        _collect_interpolation_calls!(calls, seen, argument)
    end
    return calls
end

# Older Symbolics releases do not expand derivatives nested in the argument of
# an array-valued call even though they expand those in scalar operands. Expand
# the interpolation time explicitly and substitute the rebuilt call back into
# the array expression.
function _expand_interpolation_call_arguments(value, simplify; kwargs...)
    raw = value isa Symbolics.Arr ? SymbolicUtils.unwrap(value) : value
    calls = SymbolicUtils.BasicSymbolic[]
    _collect_interpolation_calls!(calls, Set{Any}(), raw)
    isempty(calls) && return raw
    rules = Dict{SymbolicUtils.BasicSymbolic, SymbolicUtils.BasicSymbolic}()
    for call in calls
        args = SymbolicUtils.arguments(call)
        length(args) == 1 || continue
        operation = SymbolicUtils.operation(call)
        expanded = Symbolics.expand_derivatives(
            Symbolics.Num(args[1]), simplify; kwargs...
        )
        rebuilt = operation(SymbolicUtils.unwrap(expanded))
        isequal(rebuilt, call) || (rules[call] = rebuilt)
    end
    isempty(rules) && return raw
    return SymbolicUtils.substitute(raw, rules)
end

function Symbolics.expand_derivatives(
        A::SymbolicArray, simplify = false; kwargs...
    )
    expanded = Symbolics.expand_derivatives(
        SymbolicUtils.unwrap(A.value), simplify; kwargs...
    )
    expanded = _expand_interpolation_call_arguments(expanded, simplify; kwargs...)
    return SymbolicArray(_as_symbolic_array(expanded))
end

function Symbolics.build_function(A::SymbolicInterpolationArray, args...; kwargs...)
    result = Symbolics.build_function(A.value, args...; kwargs...)
    return _select_build_function(result, kwargs)
end
# Componentwise derivatives lower an interpolation through its scalar entries.
# Bind each full interpolation call once per query so the generated array does
# not repeat the call for every entry.
function Symbolics.build_function(A::SymbolicArray, args...; cse = true, kwargs...)
    result = Symbolics.build_function(A.value, args...; cse = cse, kwargs...)
    return _select_build_function(result, kwargs)
end
# Always return the out-of-place variant unless it was explicitly disabled and
# the in-place variant was requested on its own.
function _select_build_function(result, kwargs)
    result isa Tuple || return result
    iip_config = get(kwargs, :iip_config, (true, true))
    return !iip_config[1] && iip_config[2] ? last(result) : first(result)
end

function _componentwise_differential(value::Symbolics.Arr{Num, N}, D) where {N}
    isinteger(D.order) || throw(ArgumentError("derivative order must be an integer"))
    scalar = Symbolics.scalarize(value)
    components = Array{Num, N}(undef, size(value))
    for index in eachindex(scalar)
        component = scalar[index]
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

function _substitution_backing(value)
    value isa _AbstractSymbolicArray && return SymbolicUtils.unwrap(value.value)
    value isa Symbolics.Arr && return SymbolicUtils.unwrap(value)
    return value
end

function _normalized_substitution_rules(rules)
    normalized = Dict{Any, Any}()
    changed = false
    pairs = rules isa Pair ? (rules,) : rules
    for (key, value) in pairs
        new_key = _substitution_backing(key)
        new_value = _substitution_backing(value)
        changed |= !(new_key === key) || !(new_value === value)
        normalized[new_key] = new_value
    end
    # Non-dictionary inputs may be single-pass iterators. Always hand back the
    # materialized rules for them; an unchanged dictionary keeps its original
    # mapping and metadata.
    return changed || !(rules isa AbstractDict) ? normalized : nothing
end

function _wrap_substitution_value(value, A::SymbolicInterpolationArray)
    if value isa Symbolics.Arr
        basic = SymbolicUtils.unwrap(value)
        if SymbolicUtils.iscall(basic)
            operation = SymbolicUtils.operation(basic)
            args = SymbolicUtils.arguments(basic)
            if operation isa _SymbolicInterpolationCall && operation.interp === A.interp &&
                    operation.order == A.order && length(args) == 1 &&
                    args[1] isa SymbolicUtils.BasicSymbolic
                t = Symbolics.wrap(args[1])
                return SymbolicInterpolationArray(value, A.interp, t, A.order)
            end
        end
        return SymbolicArray(value)
    end
    return value
end
function _wrap_substitution_value(value, A::SymbolicArray)
    return value isa Symbolics.Arr ? SymbolicArray(value) : value
end

function (s::SymbolicUtils.Substituter{Fold})(
        A::_AbstractSymbolicArray
    ) where {Fold}
    rules = SymbolicUtils.get_substitution_dict(s)
    haskey(rules, A) && return rules[A]
    value = s(A.value)
    return _wrap_substitution_value(value, A)
end

# Normalize array-valued rules at the public entry points so the ordinary
# operation keeps its own traversal and keyword options (filterer and fold for
# `substitute`, the fixpoint iteration and its options for `fixpoint_sub`).
function SymbolicUtils.substitute(A::_AbstractSymbolicArray, rules; kwargs...)
    normalized = _normalized_substitution_rules(rules)
    value = if normalized === nothing
        SymbolicUtils.substitute(A.value, rules; kwargs...)
    else
        SymbolicUtils.substitute(A.value, normalized; kwargs...)
    end
    return _wrap_substitution_value(value, A)
end

function Symbolics.fixpoint_sub(
        A::_AbstractSymbolicArray, rules, OP::Type = Nothing; kwargs...
    )
    normalized = _normalized_substitution_rules(rules)
    value = if normalized === nothing
        Symbolics.fixpoint_sub(A.value, rules, OP; kwargs...)
    else
        Symbolics.fixpoint_sub(A.value, normalized, OP; kwargs...)
    end
    return _wrap_substitution_value(value, A)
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
@register_derivative derivative(interp, t, ord) 2 derivative(interp, t, ord + 1)
@register_derivative (interp::AbstractInterpolation)(t) 1 _symbolic_derivative_term(interp, t, 1)

end # module
