# Returns the index of `t` in the sorted `ts` if present exactly, else `nothing`.
function _searchsortedfirst(ts, t)
    idx = searchsortedfirst(ts, t)
    return (idx > lastindex(ts) || ts[idx] != t) ? nothing : idx
end

function spline_coefficients!(N, d, k, u::Number)
    # Zero the whole vector: the body only writes `(i-d):i`, but callers read
    # all of `N`, so stale entries outside that window must not leak.
    N .= zero(u)
    n = length(N)
    if u == k[1]
        N[1] = one(u)
        return 1:1
    elseif u == k[end]
        N[end] = one(u)
        return n:n
    else
        idx = findfirst(x -> x > u, k)
        # For out-of-range points, extend the boundary polynomial span
        i = if idx === nothing
            # u > k[end]: use last span
            findlast(j -> k[j] < k[end], 1:length(k))::Int
        elseif idx == 1
            # u < k[1]: use first span
            findfirst(j -> k[j + 1] > k[1], 1:(length(k) - 1))::Int
        else
            idx - 1
        end
        return _spline_coefficients_body!(N, d, k, u, i)
    end
end

# B-spline basis recurrence given the located knot index `i`.
function _spline_coefficients_body!(N, d, k, u, i)
    n = length(N)
    N[i] = one(u)
    for deg in 1:d
        ii = i - deg
        if ii >= 1
            denom = k[i + 1] - k[ii + 1]
            N[ii] = denom != 0 ? (k[i + 1] - u) / denom * N[ii + 1] : zero(u)
        end
        for j in max(ii + 1, 1):(i - 1)
            denom1 = k[j + deg] - k[j]
            denom2 = k[j + deg + 1] - k[j + 1]
            left = denom1 != 0 ? (u - k[j]) / denom1 * N[j] : zero(u)
            right = denom2 != 0 ? (k[j + deg + 1] - u) / denom2 * N[j + 1] : zero(u)
            N[j] = left + right
        end
        denom = k[i + deg] - k[i]
        N[i] = denom != 0 ? (u - k[i]) / denom * N[i] : zero(u)
    end
    lo = max(i - d, 1)
    hi = min(i, n)
    return lo:hi
end

function spline_coefficients!(N, d, k, u::AbstractVector)
    for i in 1:size(N)[2]
        spline_coefficients!(view(N, i, :), d, k, u[i])
    end
    return nothing
end

# A degree-`d` B-spline has only `d + 1` nonzero basis functions at any point, so
# evaluation needs a scratch buffer of just `d + 1` entries — not one sized to the
# full knot/control-point vector. `bspline_nonzero_coefficients` computes those
# values into an immutable static vector for degrees up to `BSPLINE_STACK_MAXLEN - 1`;
# callers fall back to the heap `spline_coefficients!` for larger degrees, which
# essentially never occur.
const BSPLINE_STACK_MAXLEN = 16

@inline function _static_setindex(N::SVector{L, T}, x, idx) where {L, T}
    return SVector{L, T}(ntuple(j -> ifelse(j == idx, convert(T, x), N[j]), Val(L)))
end

# Returns `(vals, offset, m)`: `vals[l]` is the basis weight of control point
# `offset + l` for `l in 1:m`. `ncp` is the number of control points (needed only to
# place the single nonzero weight at the right boundary). Mirrors the locator and
# recurrence of `spline_coefficients!`, but writes into a local window indexed `1:m`
# instead of absolute knot indices.
@inline function bspline_nonzero_coefficients(d::Integer, k, u::T, ncp::Integer) where {T}
    # The recurrence divides knot differences, which can produce non-integer
    # values even when `u` and `k` are integer-valued, so the scratch buffer's
    # element type must be the promotion of `T` and `eltype(k)`, not `T` alone.
    T2 = promote_type(T, eltype(k))
    N = zero(SVector{BSPLINE_STACK_MAXLEN, T2})
    if u == k[1]
        N = _static_setindex(N, one(T2), 1)
        return N, 0, 1
    elseif u == k[end]
        N = _static_setindex(N, one(T2), 1)
        return N, ncp - 1, 1
    end
    i = searchsortedlast(k, u)
    # For out-of-range points, extend the boundary polynomial span (mirrors
    # the locator in `spline_coefficients!`).
    if i == 0
        # u < k[1]: use first span
        i = findfirst(j -> k[j + 1] > k[1], 1:(length(k) - 1))::Int
    elseif i == length(k)
        # u > k[end]: use last span
        i = findlast(j -> k[j] < k[end], 1:length(k))::Int
    end
    # Local index of global knot index `g` is `g + off` (so `i - d → 1`, `i → d + 1`).
    off = d + 1 - i
    N = _static_setindex(N, one(T2), i + off)
    @inbounds begin
        for deg in 1:d
            N = _static_setindex(
                N,
                (k[i + 1] - u) / (k[i + 1] - k[i - deg + 1]) *
                    N[i - deg + 1 + off],
                i - deg + off,
            )
            for j in (i - deg + 1):(i - 1)
                N = _static_setindex(
                    N,
                    (u - k[j]) / (k[j + deg] - k[j]) * N[j + off] +
                        (k[j + deg + 1] - u) / (k[j + deg + 1] - k[j + 1]) *
                        N[j + 1 + off],
                    j + off,
                )
            end
            N = _static_setindex(N, (u - k[i]) / (k[i + deg] - k[i]) * N[i + off], i + off)
        end
    end
    return N, i - d - 1, d + 1
end

# Hager's estimate of `‖inv(A)‖₁` from an existing factorization: a handful of solves
# against `F` and `F'`, so O(n²) on top of the factorization rather than the O(n³) an
# explicit inverse would cost. This is what LAPACK's `gecon` does internally.
function norm_inv_1_estimate(F, n)
    x = fill(one(eltype(F)) / n, n)
    est = zero(real(eltype(F)))
    for _ in 1:5
        y = F \ x
        est = norm(y, 1)
        z = F' \ map(yᵢ -> yᵢ < zero(yᵢ) ? -one(yᵢ) : one(yᵢ), y)
        j = argmax(abs.(z))
        abs(z[j]) <= dot(z, x) && break
        fill!(x, zero(eltype(x)))
        x[j] = one(eltype(x))
    end
    return est
end

# A `:Uniform` knot vector spaces the interior knots by `1/(n - d)` while the data
# sites are spaced `1/(n - 1)`, so the collocation points drift away from the Greville
# abscissae of the basis functions they are paired with — by up to `(d - 1)/2` knot
# spans, independent of `n`. Past half a span the collocation system's condition number
# grows exponentially in `n`, and the interpolant diverges between the data points
# while still passing through them, so nothing about the fit looks wrong (#567).
# `:Average` knots are the standard pairing for interpolation and stay well conditioned.
function bspline_collocation_factorization(sc, n, d, knotVecType)
    F = lu(sc; check = false)
    LinearAlgebra.issuccess(F) || error(
        "BSplineInterpolation: the collocation system for degree $d with " *
            "`knotVecType = :$knotVecType` and $n points is numerically singular." *
            ill_conditioned_advice(d, knotVecType)
    )
    warn_if_ill_conditioned(F, sc, n, d, knotVecType)
    return F
end

# Only degree 3 and up: the drift peaks at `(d - 1)/2` knot spans, so it first crosses
# the half-span stability threshold at `d = 3`. Degrees 1 and 2 are sound with
# `:Uniform` knots, and a failure there is caused by something else — duplicate data
# sites, say — which this advice would misattribute.
function ill_conditioned_advice(d, knotVecType)
    (knotVecType == :Uniform && d >= 3) || return ""
    return " A `:Uniform` knot vector is unsuitable for interpolation at degree $d; " *
        "use `knotVecType = :Average` instead."
end

function warn_if_ill_conditioned(F, sc, n, d, knotVecType)
    κ = opnorm(sc, 1) * norm_inv_1_estimate(F, n)
    κ <= 1 / sqrt(eps(float(real(eltype(sc))))) && return nothing
    @warn "BSplineInterpolation: the collocation system for degree $d with " *
        "`knotVecType = :$knotVecType` and $n points is ill-conditioned (estimated " *
        "1-norm condition number $(round(κ, sigdigits = 3))). The interpolant still " *
        "passes through the data but may deviate from it by orders of magnitude in " *
        "between, most visibly near the ends of the domain." *
        ill_conditioned_advice(d, knotVecType)
    return nothing
end

# Minimum number of data points required to construct this interpolation type.
# Defaults to 1; types whose fit formula needs more (e.g. a quadratic needs at
# least 3 points to be well-defined) override this method.
min_number_of_points(::Type{<:AbstractInterpolation}) = 1

min_number_of_points(::Type{LinearInterpolation}) = 2
min_number_of_points(::Type{QuadraticInterpolation}) = 3
min_number_of_points(::Type{AkimaInterpolation}) = 2
min_number_of_points(::Type{SmoothedConstantInterpolation}) = 2
min_number_of_points(::Type{QuadraticSpline}) = 2
min_number_of_points(::Type{CubicSpline}) = 3
min_number_of_points(::Type{CubicHermiteSpline}) = 2
min_number_of_points(::Type{QuinticHermiteSpline}) = 2

# Below `min_number_of_points`, a type's fit formula is underdetermined and errors
# somewhere down in its internals with an uninformative `BoundsError` or similar.
function check_min_length(name, n_min::Integer, n::Integer)
    if n < n_min
        throw(
            ArgumentError(
                "`$name` needs at least $n_min point" * (n_min == 1 ? "" : "s") *
                    ", but only $n " * (n == 1 ? "was" : "were") * " given."
            )
        )
    end
    return nothing
end

check_min_length(name, n_min::Integer, t::AbstractVector) =
    check_min_length(name, n_min, length(t))

check_min_length(T::Type, t::AbstractVector) =
    check_min_length(nameof(T), min_number_of_points(T), length(t))

# Duplicate time points make the collocation system singular
function check_no_duplicate_t(name, t::AbstractVector)
    if any(i -> t[i] == t[i + 1], 1:(length(t) - 1))
        throw(
            ArgumentError(
                "The time points `t` must be unique for `$name`, but duplicate values were found."
            )
        )
    end
    return nothing
end

check_no_duplicate_t(T::Type, t::AbstractVector) = check_no_duplicate_t(nameof(T), t)

function quadratic_spline_params(t::AbstractVector, sc::AbstractVector)
    check_no_duplicate_t(QuadraticSpline, t)
    check_min_length(QuadraticSpline, t)

    # Create knot vector
    # Don't use x[end-1] as knot to match number of degrees of freedom with data
    k = zeros(eltype(t), length(t) + 3)
    k[1:3] .= t[1]
    k[(end - 2):end] .= t[end]
    k[4:(end - 3)] .= t[2:(end - 2)]

    # Create linear system Ac = u, where:
    # - A consists of basis function evaluations in t
    # - c are 1D control points
    n = length(t)
    dtype_sc = typeof(one(eltype(t)) / one(eltype(t)))

    diag = Vector{dtype_sc}(undef, n)
    diag_hi = Vector{dtype_sc}(undef, n - 1)
    diag_lo = Vector{dtype_sc}(undef, n - 1)

    # The locator is non-decreasing in `i` (both `t` and `k` sorted), so a
    # running pointer gives the index in amortised O(1) — O(n) overall.
    nk = length(k)
    d = 2
    fill!(sc, zero(dtype_sc))
    locator = 1
    for (i, tᵢ) in enumerate(t)
        if tᵢ == k[1] || tᵢ == k[end]
            # Only fires at the endpoints (i == 1 and i == n) by construction.
            on_first = tᵢ == k[1]
            diag[i] = (on_first && i == 1) || (!on_first && i == length(sc)) ?
                one(dtype_sc) : zero(dtype_sc)
            (i > 1) && (diag_lo[i - 1] = zero(dtype_sc))
            (i < n) && (diag_hi[i] = zero(dtype_sc))
            continue
        end
        while locator < nk && k[locator + 1] <= tᵢ
            locator += 1
        end
        _spline_coefficients_body!(sc, d, k, tᵢ, locator)
        diag[i] = sc[i]
        (i > 1) && (diag_lo[i - 1] = sc[i - 1])
        (i < n) && (diag_hi[i] = sc[i + 1])
        # Re-zero the body's write window for the next iteration.
        for j in (locator - d):locator
            sc[j] = zero(dtype_sc)
        end
    end

    A = Tridiagonal(diag_lo, diag, diag_hi)

    return k, A
end

# helper function for data manipulation
function munge_data(
        u::AbstractVector, t::AbstractVector;
        check_sorted = t, sorted_arg_name = ("second", "t")
    )
    length(t) == length(u) ||
        throw(ArgumentError("`u`, `t` length mismatch: length(t) ≠ length(u)"))

    Tu = nonmissingtype(eltype(u))
    Tt = nonmissingtype(eltype(t))

    if Tu === eltype(u) && Tt === eltype(t)
        if !issorted(check_sorted; by = ForwardDiff.value)
            # there is likely an user error
            msg = "The $(sorted_arg_name[1]) argument (`$(sorted_arg_name[2])`), which is used for the interpolation domain, is not sorted."
            if issorted(u)
                msg *= "\nIt looks like the arguments `u` and `$(sorted_arg_name[2])` were inversed, make sure you used the arguments in the correct order."
            end
            throw(ArgumentError(msg))
        end

        return u, t
    end

    non_missing_mask = map((ui, ti) -> !ismissing(ui) && !ismissing(ti), u, t)
    u = convert(AbstractVector{Tu}, u[non_missing_mask])
    t = convert(AbstractVector{Tt}, t[non_missing_mask])

    return u, t
end

function munge_data(U::AbstractMatrix, t::AbstractVector)
    length(t) == size(U, 2) ||
        throw(ArgumentError("`u`, `t` length mismatch: length(t) ≠ size(U, 2)"))

    TU = nonmissingtype(eltype(U))
    Tt = nonmissingtype(eltype(t))
    if TU === eltype(U) && Tt === eltype(t)
        if !issorted(t; by = ForwardDiff.value)
            throw(
                ArgumentError(
                    "The second argument (`t`), which is used for the interpolation domain, is not sorted."
                )
            )
        end
        return U, t
    end

    non_missing_mask = map(
        (uis, ti) -> !any(ismissing, uis) && !ismissing(ti), eachcol(U), t
    )
    U = convert(AbstractMatrix{TU}, U[:, non_missing_mask])
    t = convert(AbstractVector{Tt}, t[non_missing_mask])

    return U, t
end

function munge_data(U::AbstractArray{T, N}, t) where {T, N}
    length(t) == size(U, N) ||
        throw(ArgumentError("`u`, `t` length mismatch: length(t) ≠ size(U, N)"))

    TU = nonmissingtype(eltype(U))
    Tt = nonmissingtype(eltype(t))
    if TU === eltype(U) && Tt === eltype(t)
        if !issorted(t; by = ForwardDiff.value)
            throw(
                ArgumentError(
                    "The second argument (`t`), which is used for the interpolation domain, is not sorted."
                )
            )
        end
        return U, t
    end

    non_missing_mask = map(
        (uis, ti) -> !any(ismissing, uis) && !ismissing(ti), eachslice(U; dims = N), t
    )
    U = convert(AbstractArray{TU, N}, copy(selectdim(U, N, non_missing_mask)))
    t = convert(AbstractVector{Tt}, t[non_missing_mask])

    return U, t
end

# Resolve the search `StrategyKind` once at construction; stored as the
# non-parametric `kind::StrategyKind` cache field. The props-aware form
# reuses an already-computed `SearchProperties` instead of re-probing `t`.
@inline _resolve_strategy_kind(t::AbstractVector) = FindFirstFunctions.Auto(t).kind
@inline _resolve_strategy_kind(t::AbstractVector, props::FindFirstFunctions.SearchProperties) =
    FindFirstFunctions.Auto(t, props).kind

function get_idx(
        A::AbstractInterpolation, t, iguess::Integer; lb = 1,
        ub_shift = -1, idx_shift = 0, side = :last
    )
    tvec = A.t
    ub = length(tvec) + ub_shift
    raw = _dispatch_search(A, tvec, t, iguess, side)
    return clamp(raw + idx_shift, lb, ub)
end

function get_idx(
        A::AbstractInterpolation, t, iguess::Guesser; lb = 1,
        ub_shift = -1, idx_shift = 0, side = :last
    )
    tvec = A.t
    ub = length(tvec) + ub_shift
    # `iguess(t)` gives a linear-extrapolation hint when `t` looks linear and
    # falls back to the cached `idx_prev` otherwise.
    hint = iguess(t)
    raw = _dispatch_search(A, tvec, t, hint, side)
    idx = clamp(raw + idx_shift, lb, ub)
    iguess.idx_prev[] = idx
    return idx
end

# `KIND_UNIFORM_STEP` needs the props for its closed form, so reconstruct the
# (isbits) `Auto` from `A.t_props`; other kinds dispatch on the bare enum. The
# branch sits at the call so each arm has a concrete first arg (a hoisted
# `Union{Auto,StrategyKind}` would break inference); both return `Int`.
@inline function _dispatch_search(A, tvec, t, hint, side)
    if A.kind === FindFirstFunctions.KIND_UNIFORM_STEP
        auto = FindFirstFunctions.Auto(A.t_props)
        return side == :last ?
            FindFirstFunctions.searchsorted_last(auto, tvec, t, hint) :
            side == :first ?
            FindFirstFunctions.searchsorted_first(auto, tvec, t, hint) :
            error("side must be :first or :last")
    else
        return side == :last ?
            FindFirstFunctions.searchsorted_last(A.kind, tvec, t, hint) :
            side == :first ?
            FindFirstFunctions.searchsorted_first(A.kind, tvec, t, hint) :
            error("side must be :first or :last")
    end
end

cumulative_integral(::AbstractInterpolation, ::Bool) = nothing

function _cumulative_integral(A, cache_parameters::Bool)
    Base.require_one_based_indexing(A.u)
    if cache_parameters
        return cumsum(
            _integral(A, idx, t1, t2)
                for (idx, t1, t2) in
                zip(
                    1:(length(A.t) - 1), @view(A.t[begin:(end - 1)]),
                    @view(A.t[(begin + 1):end])
                )
        )
    end
    length(A.t) < 2 && return cumsum(
        _integral(A, idx, t1, t2) for (idx, t1, t2) in zip(1:0, A.t, A.t)
    )
    # `cumsum` over an empty generator isn't guaranteed to infer a concrete element
    # type without evaluating the body (it doesn't for e.g. `CubicSpline`, giving
    # `Vector{Union{}}`), so compute one sample to fix the type instead, mirroring
    # the "compute once to infer types" pattern used by the parameter caches below.
    sample = _integral(A, 1, A.t[1], A.t[2])
    return typeof(sample)[]
end

function cumulative_integral(A::AbstractInterpolation{<:Number}, cache_parameters::Bool)
    return _cumulative_integral(A, cache_parameters)
end

# Not every interpolation type defines `_integral` for `u::AbstractVector{<:AbstractVector}`
# (e.g. `LagrangeInterpolation` doesn't, since it has no analytic antiderivative at all).
# Rather than hardcoding the list of
# types that do, check whether a matching `_integral` method actually exists, so that
# construction only builds the cache (and gives `A.I` a concrete, non-`Nothing` element
# type) for interpolations that genuinely support it — and so this keeps working as-is
# for any future type that gains `_integral` support for this `u` shape.
function cumulative_integral(
        A::AbstractInterpolation{<:AbstractVector{<:Number}}, cache_parameters::Bool
    )
    Tt = eltype(A.t)
    return if hasmethod(_integral, Tuple{typeof(A), Int, Tt, Tt})
        _cumulative_integral(A, cache_parameters)
    else
        nothing
    end
end

function get_parameters(A::LinearInterpolation, idx)
    return if A.cache_parameters
        A.p.slope[idx]
    else
        linear_interpolation_parameters(A.u, A.t, idx)
    end
end

function get_parameters(A::SmoothedConstantInterpolation, idx)
    return if A.cache_parameters
        d_lower = A.p.d[idx]
        d_upper = A.p.d[idx + 1]
        c_lower = A.p.c[idx]
        c_upper = A.p.c[idx + 1]
        d_lower, d_upper, c_lower, c_upper
    else
        d_lower,
            c_lower = smoothed_constant_interpolation_parameters(
            A.u, A.t, A.d_max, idx, A.extrapolation_left, A.extrapolation_right
        )
        d_upper,
            c_upper = smoothed_constant_interpolation_parameters(
            A.u, A.t, A.d_max, idx + 1, A.extrapolation_left, A.extrapolation_right
        )
        d_lower, d_upper, c_lower, c_upper
    end
end

function get_parameters(A::QuadraticInterpolation, idx)
    return if A.cache_parameters
        A.p.α[idx], A.p.β[idx]
    else
        quadratic_interpolation_parameters(A.u, A.t, idx, A.mode)
    end
end

function get_parameters(A::QuadraticSpline, idx)
    return if A.cache_parameters
        A.p.α[idx], A.p.β[idx]
    else
        quadratic_spline_parameters(A.u, A.t, A.k, A.c, idx)
    end
end

function get_parameters(A::CubicSpline, idx)
    return if A.cache_parameters
        A.p.c₁[idx], A.p.c₂[idx]
    else
        cubic_spline_parameters(A.u, A.h, A.z, idx)
    end
end

@inline function get_parameters(A::CubicHermiteSpline, idx)
    return if A.cache_parameters
        A.p.c₁[idx], A.p.c₂[idx]
    else
        cubic_hermite_spline_parameters(A.du, A.u, A.t, idx)
    end
end

function get_parameters(A::QuinticHermiteSpline, idx)
    return if A.cache_parameters
        A.p.c₁[idx], A.p.c₂[idx], A.p.c₃[idx]
    else
        quintic_hermite_spline_parameters(A.ddu, A.du, A.u, A.t, idx)
    end
end

function du_PCHIP(u::AbstractVector{<:Number}, t)
    h = diff(t)
    δ = diff(u) ./ h
    s = sign.(δ)

    # Special handling of the slope at the endpoints, see
    # Cleve Moler, Numerical Computing with MATLAB, Chap 3.6 (file pchiptx.m, function pchipend())
    # `ifelse`/`&`, not `if`/`&&`, so `u` (and hence `δ`) may hold symbolic entries.
    function _edge_case(h₁, h₂, δ₁, δ₂)
        d = ((2 * h₁ + h₂) * δ₁ - h₁ * δ₂) / (h₁ + h₂)
        return ifelse(
            sign(d) != sign(δ₁),
            zero(eltype(δ)),
            ifelse((sign(δ₁) != sign(δ₂)) & (abs(d) > 3 * abs(δ₁)), 3 * δ₁, d)
        )
    end

    function _du(k)
        sₖ₋₁, sₖ = if k == 1
            s[1], s[2]
        elseif k == lastindex(t)
            s[end - 1], s[end]
        else
            s[k - 1], s[k]
        end

        # `k` is a concrete `Int`, so branching on it directly is safe; only the
        # branches on the (possibly symbolic) signs `sₖ₋₁`, `sₖ` need `ifelse`.
        same_sign_branch = if k == 1
            _edge_case(h[1], h[2], δ[1], δ[2])
        elseif k == lastindex(t)
            _edge_case(h[end], h[end - 1], δ[end], δ[end - 1])
        else
            w₁ = 2h[k] + h[k - 1]
            w₂ = h[k] + 2h[k - 1]
            (w₁ + w₂) / (w₁ / δ[k - 1] + w₂ / δ[k])
        end

        diff_sign_branch = if k == 1
            _edge_case(h[1], h[2], δ[1], δ[2])
        elseif k == lastindex(t)
            _edge_case(h[end], h[end - 1], δ[end], δ[end - 1])
        else
            zero(eltype(δ))
        end

        return ifelse(
            (sₖ₋₁ == 0) & (sₖ == 0),
            zero(eltype(δ)),
            ifelse(sₖ₋₁ == sₖ, same_sign_branch, diff_sign_branch)
        )
    end

    return _du.(eachindex(t))
end

# Knot slopes of `MonotonicMakimaInterpolation`: makima slopes, followed by a sign pass
# and the square Fritsch–Carlson limiter. See the docstring of
# `MonotonicMakimaInterpolation` for the precise algorithm.
function du_monotonic_makima(u::AbstractVector{<:Number}, t)
    n = length(t)
    T = typeof(oneunit(eltype(u)) / oneunit(eltype(t)))
    du = Vector{T}(undef, n)
    # `m[k + 2]` is the secant of segment `k`, see `_akima_slopes!`.
    m = Vector{T}(undef, n + 3)
    _akima_slopes!(du, m, u, t, Val(true))
    # `ifelse`/`&`, not `if`/`&&`, so `u` may hold symbolic entries.
    @inbounds begin
        # Sign pass: keep a slope only if it has the same (nonzero) sign as every
        # adjacent secant, so local extrema and flat segments get a zero slope.
        for i in 1:n
            sₗ = m[i + ifelse(i > 1, 1, 2)]
            sᵣ = m[i + ifelse(i < n, 2, 1)]
            keep = (sign(du[i]) == sign(sₗ)) & (sign(du[i]) == sign(sᵣ))
            du[i] = ifelse(keep, du[i], zero(T))
        end
        # Square Fritsch–Carlson limiter, segment by segment from left to right: if
        # `max(α, β) > 3`, scale both end slopes by `3 / max(α, β)`. A slope shared with
        # the previous segment can only shrink here, which keeps that segment's `(α, β)`
        # inside the square.
        for k in 1:(n - 1)
            s = m[k + 2]
            nonzero = s != 0
            s_safe = ifelse(nonzero, s, oneunit(s))
            α = du[k] / s_safe
            β = du[k + 1] / s_safe
            αβ_max = ifelse(α > β, α, β)
            limit = nonzero & (αβ_max > 3)
            # One factor `r = 3 / max(α, β)` for both end slopes; the larger scaled slope
            # is then `3s` up to rounding (a few ulps), not exactly `3s`. Since `r ≤ 1`, a
            # scaled slope never grows.
            r = 3 / ifelse(limit, αβ_max, one(αβ_max))
            # If a slope/secant ratio overflowed, normalize by the dominant slope
            # first; the common multiplier `r` would otherwise be exactly zero.
            dmax = max(abs(du[k]), abs(du[k + 1]))
            dmax_safe = ifelse(limit, dmax, oneunit(dmax))
            overflow = !isfinite(αβ_max)
            dₗ = ifelse(overflow, (du[k] / dmax_safe) * (3 * abs(s)), r * du[k])
            dᵣ = ifelse(overflow, (du[k + 1] / dmax_safe) * (3 * abs(s)), r * du[k + 1])
            du[k] = ifelse(limit, dₗ, du[k])
            du[k + 1] = ifelse(limit, dᵣ, du[k + 1])
        end
    end
    return du
end

# Builds each dimension's knot slopes independently, by reusing a scalar slope kernel
# `du_fn(u, t)` (e.g. `du_PCHIP`) on a length-`n` scalar slice per leading index (row of
# a Matrix, component of a Vector{Vector}, ...), matching the `AkimaInterpolation` pattern.
function _du_per_dimension(du_fn, u::AbstractArray{T, N}, t) where {T, N}
    n = length(t)
    dims = size(u)[1:(end - 1)]
    # Match the scalar kernel: division and the time type can promote the slopes.
    S = typeof(oneunit(T) / oneunit(eltype(t)))
    du = Array{S}(undef, dims..., n)
    u_flat = reshape(u, :, n)
    du_flat = reshape(du, :, n)
    for i in axes(u_flat, 1)
        du_flat[i, :] .= du_fn(u_flat[i, :], t)
    end
    return du
end

function _du_per_dimension(du_fn, u::AbstractVector{<:AbstractVector{T}}, t) where {T}
    dim = length(u[1])
    S = typeof(oneunit(T) / oneunit(eltype(t)))
    du = [Vector{S}(undef, dim) for _ in eachindex(u)]
    for j in 1:dim
        u_j = [u_[j] for u_ in u]
        du_j = du_fn(u_j, t)
        for i in eachindex(t)
            du[i][j] = du_j[i]
        end
    end
    return du
end

du_PCHIP(u::AbstractArray, t) = _du_per_dimension(du_PCHIP, u, t)
du_PCHIP(u::AbstractVector{<:AbstractVector}, t) = _du_per_dimension(du_PCHIP, u, t)
du_monotonic_makima(u::AbstractArray, t) = _du_per_dimension(du_monotonic_makima, u, t)
function du_monotonic_makima(u::AbstractVector{<:AbstractVector}, t)
    return _du_per_dimension(du_monotonic_makima, u, t)
end

function integrate_cubic_polynomial(t1, t2, offset, a, b, c, d)
    if (t1 isa FixedWidthInteger && t2 isa FixedWidthInteger) ||
            (offset isa FixedWidthInteger && (t1 isa FixedWidthInteger || t2 isa FixedWidthInteger))
        return _integrate_cubic_checked(t1, t2, offset, a, b, c, d)
    end

    t1_rel = t1 - offset
    t2_rel = t2 - offset
    t_sum = t1_rel + t2_rel
    t_sq_sum = t1_rel^2 + t2_rel^2
    Δt = t2 - t1
    return Δt * (a + t_sum * (b / 2 + d * t_sq_sum / 4) + c * (t_sq_sum + t1_rel * t2_rel) / 3)
end

@inline _checked_cubic_op(op, checked, x, y) = op(x, y), false
@inline _checked_cubic_op(op, checked, x::T, y::T) where {T <: FixedWidthInteger} = checked(x, y)

@inline function _checked_cubic_op(op, checked, x::FixedWidthInteger, y::FixedWidthInteger)
    T = promote_type(typeof(x), typeof(y))
    if typemin(T) <= x <= typemax(T) && typemin(T) <= y <= typemax(T)
        return checked(T(x), T(y))
    end
    return zero(T), true
end

function _integrate_cubic_checked(t1, t2, offset, a, b, c, d)
    x, x_overflow = _checked_cubic_op(-, Base.Checked.sub_with_overflow, t1, offset)
    y, y_overflow = _checked_cubic_op(-, Base.Checked.sub_with_overflow, t2, offset)
    Δt, width_overflow = _checked_cubic_op(-, Base.Checked.sub_with_overflow, t2, t1)
    if !(x_overflow | y_overflow | width_overflow)
        t_sum, sum_overflow = _checked_cubic_op(+, Base.Checked.add_with_overflow, x, y)
        x², x_sq_overflow = _checked_cubic_op(*, Base.Checked.mul_with_overflow, x, x)
        y², y_sq_overflow = _checked_cubic_op(*, Base.Checked.mul_with_overflow, y, y)
        t_sq_sum, sq_sum_overflow = _checked_cubic_op(+, Base.Checked.add_with_overflow, x², y²)
        xy, product_overflow = _checked_cubic_op(*, Base.Checked.mul_with_overflow, x, y)
        quadratic, quadratic_overflow = _checked_cubic_op(+, Base.Checked.add_with_overflow, t_sq_sum, xy)
        if !(sum_overflow | x_sq_overflow | y_sq_overflow | sq_sum_overflow | product_overflow | quadratic_overflow)
            return Δt * (a + t_sum * (b / 2 + d * t_sq_sum / 4) + c * quadratic / 3)
        end
    end

    x = _widened_difference(t1, offset)
    y = _widened_difference(t2, offset)
    Δt = _widened_difference(t2, t1)
    return _cubic_integral_factored.(x, y, Δt, a, b, c, d)
end

@inline function _cubic_integral_factored(x, y, Δt, a, b, c, d)
    # Multiply by a coefficient before multiplying offsets together.
    cx = x * c
    quadratic = x * cx + y * (cx + y * c)
    cubic = x * (x * d) + y * (y * d)
    linear_and_cubic = b / 2 + cubic / 4
    return Δt * (a + x * linear_and_cubic + y * linear_and_cubic + quadratic / 3)
end

function integrate_quintic_polynomial(t1, t2, offset, a, b, c, d, e, f)
    t1_rel = t1 - offset
    t2_rel = t2 - offset
    t_sum = t1_rel + t2_rel
    t_sq_sum = t1_rel^2 + t2_rel^2
    t_cb_sum = t1_rel^3 + t2_rel^3
    Δt = t2 - t1
    cube_diff_factor = t_sq_sum + t1_rel * t2_rel
    return Δt * (
        a + t_sum * (b / 2 + d * t_sq_sum / 4) +
            cube_diff_factor * (c / 3 + f * t_cb_sum / 6)
    ) +
        e * (t2_rel^5 - t1_rel^5) / 5
end

function munge_extrapolation(extrapolation, extrapolation_left, extrapolation_right)
    return if extrapolation == ExtrapolationType.None
        extrapolation_left, extrapolation_right
    else
        extrapolation, extrapolation
    end
end

function transformation_periodic(A, t)
    Δt = _extrapolation_difference(A, last(A.t), first(A.t))
    n, t_ = fldmod(_extrapolation_difference(A, t, first(A.t)), Δt)
    t_ += first(A.t)
    (n > 0) && (n -= 1)
    return t_, n
end

function transformation_reflective(A, t)
    Δt = _extrapolation_difference(A, last(A.t), first(A.t))
    n, t_ = fldmod(_extrapolation_difference(A, t, first(A.t)), Δt)
    t_ = isodd(n) ? last(A.t) - t_ : first(A.t) + t_
    (n > 0) && (n -= 1)
    return t_, n
end

typed_nan(::AbstractArray{T}) where {T <: AbstractFloat} = T(NaN)
typed_nan(::AbstractArray{T}) where {T <: Integer} = zero(T)

# Should be replaceable by LinearAlgebra function soon: https://github.com/JuliaLang/LinearAlgebra.jl/pull/1234
function euclidean(x::AbstractArray, y::AbstractArray)
    return sqrt(mapreduce((xi, yi) -> abs2(yi - xi), +, x, y))
end

function smooth_arc_length_params_1!(Δu, u, d, j)
    uⱼ = view(u, :, j)
    uⱼ₊₁ = view(u, :, j + 1)
    dⱼ = view(d, :, j)
    dⱼ₊₁ = view(d, :, j + 1)
    @. Δu = uⱼ₊₁ - uⱼ
    d_inner = dot(dⱼ, dⱼ₊₁)
    return uⱼ, uⱼ₊₁, dⱼ, dⱼ₊₁, d_inner
end

function smooth_arc_length_params_2(u_int, uⱼ, uⱼ₊₁)
    dist₁ = euclidean(u_int, uⱼ)
    dist₂ = euclidean(u_int, uⱼ₊₁)
    Δt_line_seg = abs(dist₂ - dist₁)
    short_side_left = false
    δⱼ = if dist₁ < dist₂
        short_side_left = true
        dist₁
    else
        dist₂
    end
    return δⱼ, short_side_left, Δt_line_seg
end

function get_transition_ts(A::SmoothedConstantInterpolation)
    out = similar(A.t, 3 * length(A.t) - 2)

    for idx in 1:(length(A.t) - 1)
        d_lower, d_upper, _, _ = get_parameters(A, idx)
        if idx == 1
            out[1] = A.t[1]
            out[2] = A.t[1] + d_lower
        else
            out[3idx - 3] = A.t[idx] - d_upper
            out[3idx - 2] = A.t[idx]
            out[3idx - 1] = A.t[idx] + d_lower
        end
    end

    d_lower, _, _, _ = get_parameters(A, 1)
    out[end - 1] = A.t[end] - d_lower
    out[end] = A.t[end]

    return out
end

get_transition_ts(A::AbstractInterpolation) = A.t

# Data points sit in the last dimension of `u`, unless `u` holds one value per
# data point. `_u_view` aliases `u` and is meant for expressions that build a new
# result from it; `_u_point` returns what `_interpolate` would, so it is safe to
# hand back to the caller.
_u_view(u::AbstractVector, idx) = u[idx]
_u_view(u::AbstractArray, idx) = selectdim(u, ndims(u), idx)

_widened_difference(x, y) = x - y

_signed_widen(x) = signed(widen(x))
_signed_widen(x::Bool) = Int(x)

@inline function _widened_difference(x::FixedWidthInteger, y::FixedWidthInteger)
    if x isa Union{Int128, UInt128} || y isa Union{Int128, UInt128}
        return _difference_128(x, y)
    end
    return _signed_widen(x) - _signed_widen(y)
end

function _difference_128(x, y)
    if typemin(Int128) <= x <= typemax(Int128) && typemin(Int128) <= y <= typemax(Int128)
        difference, overflow = Base.Checked.sub_with_overflow(Int128(x), Int128(y))
        overflow || return difference
    elseif x >= 0 && y >= 0
        negative = x < y
        magnitude = negative ? UInt128(y) - UInt128(x) : UInt128(x) - UInt128(y)
        if magnitude <= UInt128(typemax(Int128))
            return negative ? -Int128(magnitude) : Int128(magnitude)
        end
        negative && magnitude == UInt128(typemax(Int128)) + 1 && return typemin(Int128)
    end
    return big(x) - big(y)
end

function _widened_difference(x::AbstractArray{<:Integer}, y::AbstractArray{<:Integer})
    return _widened_difference.(x, y)
end

_square_or_nothing(h) = h * h

@inline function _square_or_nothing(h::FixedWidthInteger)
    square, overflow = Base.Checked.mul_with_overflow(h, h)
    return overflow ? nothing : square
end

_divide_by_square(x, h, square) = x / square
_divide_by_square(x, h, ::Nothing) = x / h / h

_extrapolation_difference(A, x, y) = x - y
function _extrapolation_difference(::Union{AkimaInterpolation, CubicHermiteSpline}, x, y)
    return _widened_difference(x, y)
end

_u_point(u::AbstractVector, idx) = u[idx]
_u_point(u::AbstractArray, idx) = copy(_u_view(u, idx))

_first(u::AbstractVector) = first(u)
_first(u::AbstractArray) = _u_view(u, firstindex(u, ndims(u)))

_last(u::AbstractVector) = last(u)
_last(u::AbstractArray) = _u_view(u, lastindex(u, ndims(u)))
