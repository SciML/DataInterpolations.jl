module DataInterpolationsEnzymeCoreExt

using DataInterpolations:
    _bspline_knot_span, _bspline_linear_solve, _check_munge_length,
    _check_munge_sorted, _munge_arrays, bspline_collocation_factorization,
    bspline_collocation_solve, check_akima_tol, check_min_length,
    check_no_duplicate_t, get_idx, munge_data, warn_if_ill_conditioned
using LinearAlgebra: lu
using EnzymeCore: Annotation, BatchDuplicated, BatchDuplicatedNoNeed,
    BatchMixedDuplicated, Const, Duplicated, DuplicatedNoNeed, MixedDuplicated,
    EnzymeRules, make_zero, make_zero!

# Validation, diagnostics, and discrete interval/knot index locators have zero
# derivative with respect to continuous inputs. Blocking inlining stops Enzyme
# from differentiating warning/error formatting or discrete search routines.
EnzymeRules.inactive(::typeof(warn_if_ill_conditioned), args...) = nothing
EnzymeRules.inactive(::typeof(check_min_length), args...) = nothing
EnzymeRules.inactive(::typeof(check_no_duplicate_t), args...) = nothing
EnzymeRules.inactive(::typeof(check_akima_tol), args...) = nothing
EnzymeRules.inactive(::typeof(_check_munge_length), args...) = nothing
EnzymeRules.inactive(::typeof(_check_munge_sorted), args...) = nothing
EnzymeRules.inactive(::typeof(_bspline_knot_span), args...) = nothing
EnzymeRules.inactive(::typeof(get_idx), args...) = nothing
EnzymeRules.inactive(::typeof(Core.kwcall), ::Any, ::typeof(get_idx), args...) = nothing

@inline _arg_shadow(x::Union{Duplicated, DuplicatedNoNeed}) = x.dval
@inline _arg_shadow(x::MixedDuplicated) = x.dval[]
@inline _arg_shadow(x::Const) = make_zero(x.val)

@inline _arg_shadow_lane(x::Union{BatchDuplicated, BatchDuplicatedNoNeed}, w::Int) = x.dval[w]
@inline _arg_shadow_lane(x::BatchMixedDuplicated, w::Int) = x.dval[w][]
@inline _arg_shadow_lane(x::Const, ::Int) = make_zero(x.val)

# Only match arrays whose element type cannot contain `Missing`, so `munge_data`
# is guaranteed to return the input arrays unmodified (no missing-value copy).
const NonMissingArray = Array{<:Union{Number, AbstractArray}}

@inline function _munge_shadows(::Val{1}, args)
    return map(_arg_shadow, args)
end

@inline function _munge_shadows(::Val{W}, args) where {W}
    return ntuple(w -> map(a -> _arg_shadow_lane(a, w), args), Val(W))
end

@inline function _munge_augmented_primal(
        config::EnzymeRules.RevConfigWidth{W}, outs, args
    ) where {W}
    primal = EnzymeRules.needs_primal(config) ? outs : nothing
    shadow = EnzymeRules.needs_shadow(config) ? _munge_shadows(Val(W), args) : nothing
    return EnzymeRules.AugmentedReturn(primal, shadow, nothing)
end

@inline function _munge_forward(
        config::EnzymeRules.FwdConfigWidth{W}, outs, args
    ) where {W}
    primal = EnzymeRules.needs_primal(config) ? outs : nothing
    EnzymeRules.needs_shadow(config) || return primal
    shadow = _munge_shadows(Val(W), args)
    EnzymeRules.needs_primal(config) || return shadow
    return W == 1 ? Duplicated(primal, shadow) : BatchDuplicated(primal, shadow)
end

# `munge_data` / `_munge_arrays` return tuples of arrays stored together in the
# same interpolation struct. Providing a zero shadow for any `Const` array
# operand when another array operand is active avoids runtime-activity errors
# when both arrays are stored into the active interpolation struct. Scoped to
# mutable `NonMissingArray` tuples so mixed `(Array, AbstractRange/StaticArray)`
# returns never hit Enzyme's `MixedReturnException` and missing-value filtering
# copies fall through to AD.
function EnzymeRules.augmented_primal(
        config::EnzymeRules.RevConfigWidth{W}, ::Const{typeof(munge_data)}, ::Type{RT},
        u::Annotation{<:NonMissingArray}, t::Annotation{<:NonMissingArray}; kwargs...
    ) where {W, RT}
    return _munge_augmented_primal(config, munge_data(u.val, t.val; kwargs...), (u, t))
end

function EnzymeRules.reverse(
        ::EnzymeRules.RevConfigWidth{W}, ::Const{typeof(munge_data)}, ::Type{RT}, tape,
        u::Annotation{<:NonMissingArray}, t::Annotation{<:NonMissingArray}; kwargs...
    ) where {W, RT}
    return (nothing, nothing)
end

function EnzymeRules.forward(
        config::EnzymeRules.FwdConfigWidth{W}, ::Const{typeof(munge_data)}, ::Type{RT},
        u::Annotation{<:NonMissingArray}, t::Annotation{<:NonMissingArray}; kwargs...
    ) where {W, RT}
    return _munge_forward(config, munge_data(u.val, t.val; kwargs...), (u, t))
end

function EnzymeRules.augmented_primal(
        config::EnzymeRules.RevConfigWidth{W}, ::Const{typeof(munge_data)}, ::Type{RT},
        du::Annotation{<:NonMissingArray}, u::Annotation{<:NonMissingArray},
        t::Annotation{<:NonMissingArray}
    ) where {W, RT}
    return _munge_augmented_primal(config, munge_data(du.val, u.val, t.val), (du, u, t))
end

function EnzymeRules.reverse(
        ::EnzymeRules.RevConfigWidth{W}, ::Const{typeof(munge_data)}, ::Type{RT}, tape,
        du::Annotation{<:NonMissingArray}, u::Annotation{<:NonMissingArray},
        t::Annotation{<:NonMissingArray}
    ) where {W, RT}
    return (nothing, nothing, nothing)
end

function EnzymeRules.forward(
        config::EnzymeRules.FwdConfigWidth{W}, ::Const{typeof(munge_data)}, ::Type{RT},
        du::Annotation{<:NonMissingArray}, u::Annotation{<:NonMissingArray},
        t::Annotation{<:NonMissingArray}
    ) where {W, RT}
    return _munge_forward(config, munge_data(du.val, u.val, t.val), (du, u, t))
end

function EnzymeRules.augmented_primal(
        config::EnzymeRules.RevConfigWidth{W}, ::Const{typeof(munge_data)}, ::Type{RT},
        ddu::Annotation{<:NonMissingArray}, du::Annotation{<:NonMissingArray},
        u::Annotation{<:NonMissingArray}, t::Annotation{<:NonMissingArray}
    ) where {W, RT}
    return _munge_augmented_primal(
        config, munge_data(ddu.val, du.val, u.val, t.val), (ddu, du, u, t)
    )
end

function EnzymeRules.reverse(
        ::EnzymeRules.RevConfigWidth{W}, ::Const{typeof(munge_data)}, ::Type{RT}, tape,
        ddu::Annotation{<:NonMissingArray}, du::Annotation{<:NonMissingArray},
        u::Annotation{<:NonMissingArray}, t::Annotation{<:NonMissingArray}
    ) where {W, RT}
    return (nothing, nothing, nothing, nothing)
end

function EnzymeRules.forward(
        config::EnzymeRules.FwdConfigWidth{W}, ::Const{typeof(munge_data)}, ::Type{RT},
        ddu::Annotation{<:NonMissingArray}, du::Annotation{<:NonMissingArray},
        u::Annotation{<:NonMissingArray}, t::Annotation{<:NonMissingArray}
    ) where {W, RT}
    return _munge_forward(config, munge_data(ddu.val, du.val, u.val, t.val), (ddu, du, u, t))
end

function EnzymeRules.augmented_primal(
        config::EnzymeRules.RevConfigWidth{W}, ::Const{typeof(_munge_arrays)}, ::Type{RT},
        a::Annotation{<:NonMissingArray}, b::Annotation{<:NonMissingArray}
    ) where {W, RT}
    return _munge_augmented_primal(config, _munge_arrays(a.val, b.val), (a, b))
end

function EnzymeRules.reverse(
        ::EnzymeRules.RevConfigWidth{W}, ::Const{typeof(_munge_arrays)}, ::Type{RT}, tape,
        a::Annotation{<:NonMissingArray}, b::Annotation{<:NonMissingArray}
    ) where {W, RT}
    return (nothing, nothing)
end

function EnzymeRules.forward(
        config::EnzymeRules.FwdConfigWidth{W}, ::Const{typeof(_munge_arrays)}, ::Type{RT},
        a::Annotation{<:NonMissingArray}, b::Annotation{<:NonMissingArray}
    ) where {W, RT}
    return _munge_forward(config, _munge_arrays(a.val, b.val), (a, b))
end

function EnzymeRules.augmented_primal(
        config::EnzymeRules.RevConfigWidth{W}, ::Const{typeof(_munge_arrays)}, ::Type{RT},
        a::Annotation{<:NonMissingArray}, b::Annotation{<:NonMissingArray},
        c::Annotation{<:NonMissingArray}
    ) where {W, RT}
    return _munge_augmented_primal(config, _munge_arrays(a.val, b.val, c.val), (a, b, c))
end

function EnzymeRules.reverse(
        ::EnzymeRules.RevConfigWidth{W}, ::Const{typeof(_munge_arrays)}, ::Type{RT}, tape,
        a::Annotation{<:NonMissingArray}, b::Annotation{<:NonMissingArray},
        c::Annotation{<:NonMissingArray}
    ) where {W, RT}
    return (nothing, nothing, nothing)
end

function EnzymeRules.forward(
        config::EnzymeRules.FwdConfigWidth{W}, ::Const{typeof(_munge_arrays)}, ::Type{RT},
        a::Annotation{<:NonMissingArray}, b::Annotation{<:NonMissingArray},
        c::Annotation{<:NonMissingArray}
    ) where {W, RT}
    return _munge_forward(config, _munge_arrays(a.val, b.val, c.val), (a, b, c))
end

@inline function _lu_solve_augmented_primal(
        config::EnzymeRules.RevConfigWidth{W}, F, rhs
    ) where {W}
    Y = F \ rhs.val
    primal = EnzymeRules.needs_primal(config) ? Y : nothing
    if EnzymeRules.needs_shadow(config)
        dY = W == 1 ? make_zero(Y) : ntuple(_ -> make_zero(Y), Val(W))
        return EnzymeRules.AugmentedReturn(primal, dY, (F, Y, dY))
    end
    return EnzymeRules.AugmentedReturn(primal, nothing, nothing)
end

@inline function _lu_solve_reverse_lane!(F, Y, dY_w, A, dA, rhs, drhs)
    Z = F' \ dY_w
    if drhs !== nothing && drhs !== rhs.val
        drhs .+= Z
    end
    if dA !== nothing && dA !== A.val
        dA .-= Z * Y'
    end
    make_zero!(dY_w)
    return nothing
end

@inline function _lu_solve_reverse!(::Val{W}, tape, A, rhs) where {W}
    tape === nothing && return nothing
    F, Y, dY = tape
    if W == 1
        dA = A isa Const ? nothing : _arg_shadow(A)
        drhs = rhs isa Const ? nothing : _arg_shadow(rhs)
        _lu_solve_reverse_lane!(F, Y, dY, A, dA, rhs, drhs)
    else
        for w in 1:W
            dA = A isa Const ? nothing : _arg_shadow_lane(A, w)
            drhs = rhs isa Const ? nothing : _arg_shadow_lane(rhs, w)
            _lu_solve_reverse_lane!(F, Y, dY[w], A, dA, rhs, drhs)
        end
    end
    return nothing
end

@inline function _lu_solve_forward(
        config::EnzymeRules.FwdConfigWidth{W}, F, A, rhs
    ) where {W}
    Y = F \ rhs.val
    if !EnzymeRules.needs_shadow(config)
        return EnzymeRules.needs_primal(config) ? Y : nothing
    end
    if W == 1
        rhs_term = rhs isa Const ? zero(Y) : copy(_arg_shadow(rhs))
        if !(A isa Const)
            rhs_term .-= _arg_shadow(A) * Y
        end
        dY = F \ rhs_term
        return EnzymeRules.needs_primal(config) ? Duplicated(Y, dY) : dY
    else
        dYs = ntuple(Val(W)) do w
            rhs_term = rhs isa Const ? zero(Y) : copy(_arg_shadow_lane(rhs, w))
            if !(A isa Const)
                rhs_term .-= _arg_shadow_lane(A, w) * Y
            end
            return F \ rhs_term
        end
        return EnzymeRules.needs_primal(config) ? BatchDuplicated(Y, dYs) : dYs
    end
end

# Custom AD rules for `bspline_collocation_solve(sc, rhs, n, d, knotVecType)`:
# reuses the single LU factorization `F` from `bspline_collocation_factorization`
# for both primal evaluation and differentiation w.r.t. `rhs` (data `u`) and `sc`
# (knot-dependent collocation matrix).
function EnzymeRules.augmented_primal(
        config::EnzymeRules.RevConfigWidth{W},
        ::Const{typeof(bspline_collocation_solve)},
        ::Type{RT},
        sc::Annotation,
        rhs::Annotation,
        n::Annotation,
        d::Annotation,
        knotVecType::Annotation
    ) where {W, RT}
    F = bspline_collocation_factorization(sc.val, n.val, d.val, knotVecType.val)
    return _lu_solve_augmented_primal(config, F, rhs)
end

function EnzymeRules.reverse(
        ::EnzymeRules.RevConfigWidth{W},
        ::Const{typeof(bspline_collocation_solve)},
        ::Type{RT},
        tape,
        sc::Annotation,
        rhs::Annotation,
        n::Annotation,
        d::Annotation,
        knotVecType::Annotation
    ) where {W, RT}
    _lu_solve_reverse!(Val(W), tape, sc, rhs)
    return (nothing, nothing, nothing, nothing, nothing)
end

function EnzymeRules.forward(
        config::EnzymeRules.FwdConfigWidth{W},
        ::Const{typeof(bspline_collocation_solve)},
        ::Type{RT},
        sc::Annotation,
        rhs::Annotation,
        n::Annotation,
        d::Annotation,
        knotVecType::Annotation
    ) where {W, RT}
    F = bspline_collocation_factorization(sc.val, n.val, d.val, knotVecType.val)
    return _lu_solve_forward(config, F, sc, rhs)
end

function EnzymeRules.augmented_primal(
        config::EnzymeRules.RevConfigWidth{W},
        ::Const{typeof(_bspline_linear_solve)},
        ::Type{RT},
        A::Annotation,
        B::Annotation
    ) where {W, RT}
    return _lu_solve_augmented_primal(config, lu(A.val), B)
end

function EnzymeRules.reverse(
        ::EnzymeRules.RevConfigWidth{W},
        ::Const{typeof(_bspline_linear_solve)},
        ::Type{RT},
        tape,
        A::Annotation,
        B::Annotation
    ) where {W, RT}
    _lu_solve_reverse!(Val(W), tape, A, B)
    return (nothing, nothing)
end

function EnzymeRules.forward(
        config::EnzymeRules.FwdConfigWidth{W},
        ::Const{typeof(_bspline_linear_solve)},
        ::Type{RT},
        A::Annotation,
        B::Annotation
    ) where {W, RT}
    return _lu_solve_forward(config, lu(A.val), A, B)
end

end
