using DataInterpolations
using FindFirstFunctions: FindFirstFunctions, GuesserHint
using StableRNGs
using CurveFit, NonlinearSolve, ForwardDiff
using BenchmarkTools
using Unitful
using LinearAlgebra
using Symbolics
using StaticArrays: SVector, @SVector
using OffsetArrays: OffsetArray

function test_interpolation_type(T)
    @test T <: DataInterpolations.AbstractInterpolation
    @test hasfield(T, :u)
    @test hasfield(T, :t)
    @test hasfield(T, :extrapolation_right)
    @test hasfield(T, :extrapolation_left)
    @test hasfield(T, :iguesser)
    @test !isempty(methods(DataInterpolations._interpolate, (T, Any, Number)))
    @test !isempty(methods(DataInterpolations._integral, (T, Number, Number, Number)))
    return @test !isempty(methods(DataInterpolations._derivative, (T, Any, Number)))
end

function test_cached_index(A)
    for t in range(first(A.t), last(A.t); length = 2 * length(A.t) - 1)
        A(t)
        idx = FindFirstFunctions.searchsorted_first(GuesserHint(A.iguesser), A.t, t)
        @test abs(
            A.iguesser.idx_prev[] -
                FindFirstFunctions.searchsorted_first(GuesserHint(A.iguesser), A.t, t)
        ) <= 2
    end
    return
end

mutable struct SearchProbeCountingVector{T} <: AbstractVector{T}
    data::Vector{T}
    reads::Int
end

Base.size(t::SearchProbeCountingVector) = size(t.data)
Base.IndexStyle(::Type{<:SearchProbeCountingVector}) = IndexLinear()
function Base.getindex(t::SearchProbeCountingVector, i::Int)
    value = t.data[i]
    t.reads += 1
    return value
end

@testset "Reuse supplied search properties" begin
    knots = collect(1.0:1024.0)
    t = SearchProbeCountingVector(knots, 0)
    u = sin.(knots)
    props = FindFirstFunctions.SearchProperties(knots)
    computed = @inferred LinearInterpolation(u, t)
    default_reads = t.reads

    t.reads = 0
    reused = @inferred LinearInterpolation(u, t; search_properties = props)
    @test default_reads - t.reads >= length(t)

    queries = [first(knots), 3.25, 1022.5, last(knots)]
    @test reused.(queries) == computed.(queries)
    @test_throws ArgumentError LinearInterpolation(Float64[], Float64[]; search_properties = props)
    @test_throws ArgumentError LinearInterpolation(u, reverse(knots); search_properties = props)
end

@testset "Linear Interpolation" begin
    test_interpolation_type(LinearInterpolation)

    for t in (1.0:10.0, 1.0collect(1:10))
        u = 2.0collect(1:10)
        A = @inferred(
            LinearInterpolation(
                u, t; extrapolation = ExtrapolationType.Extension
            )
        )

        for (_t, _u) in zip(t, u)
            @test A(_t) == _u
        end
        @test A(0) == 0.0
        @test A(5.5) == 11.0
        @test A(11) == 22
        @test @inferred(output_dim(A)) == 0
        @test @inferred(output_size(A)) == ()

        u = vcat(2.0collect(1:10)', 3.0collect(1:10)')
        @test @inferred(
            LinearInterpolation(
                u, t; extrapolation = ExtrapolationType.Extension
            )
        ) isa LinearInterpolation skip = VERSION < v"1.11"
        A = LinearInterpolation(
            u, t; extrapolation = ExtrapolationType.Extension
        )

        for (_t, _u) in zip(t, eachcol(u))
            @test A(_t) == _u
        end
        @test A(0) == [0.0, 0.0]
        @test A(5.5) == [11.0, 16.5]
        @test A(11) == [22, 33]
        @test @inferred(output_dim(A)) == 1
        @test @inferred(output_size(A)) == (2,)

        x = 1:10
        y = 2:4
        u_ = x' .* y
        u = [u_[:, i] for i in 1:size(u_, 2)]
        @test @inferred(
            LinearInterpolation(
                u, t; extrapolation = ExtrapolationType.Extension
            )
        ) isa LinearInterpolation skip = VERSION < v"1.11"
        A = LinearInterpolation(
            u, t; extrapolation = ExtrapolationType.Extension
        )
        @test A(0) == [0.0, 0.0, 0.0]
        @test A(5.5) == [11.0, 16.5, 22.0]
        @test A(11) == [22.0, 33.0, 44.0]
        @test @inferred(output_dim(A)) == 1
        @test @inferred(output_size(A)) == (3,)

        # Test allocation-free interpolation with StaticArrays
        u_s = [convert(SVector{length(y), eltype(u_)}, i) for i in u]
        @test @inferred(
            LinearInterpolation(
                u_s, t; extrapolation = ExtrapolationType.Extension
            )
        ) isa LinearInterpolation
        A_s = LinearInterpolation(u_s, t; extrapolation = ExtrapolationType.Extension)
        for x in (0, 5.5, 11)
            @test A(x) == A_s(x)
        end
        @test A_s(0) isa SVector{length(y)}
    end

    x = 1:10
    y = 2:4
    u_ = x' .* y
    u = [u_[:, i:(i + 1)] for i in 1:2:10]
    t = 1.0collect(2:2:10)
    @test @inferred(
        LinearInterpolation(
            u, t; extrapolation = ExtrapolationType.Extension
        )
    ) isa LinearInterpolation
    A = LinearInterpolation(u, t; extrapolation = ExtrapolationType.Extension)

    @test A(0) == [-2.0 0.0; -3.0 0.0; -4.0 0.0]
    @test A(3) == [4.0 6.0; 6.0 9.0; 8.0 12.0]
    @test A(5) == [8.0 10.0; 12.0 15.0; 16.0 20.0]
    test_cached_index(A)
    @test @inferred(output_dim(A)) == 2
    @test @inferred(output_size(A)) == (3, 2)

    # with NaNs (#113)
    u = [NaN, 1.0, 2.0, 3.0]
    t = 1:4
    A = @inferred(LinearInterpolation(u, t; extrapolation = ExtrapolationType.Extension))
    @test isnan(A(1.0))
    @test A(2.0) == 1.0
    @test A(2.5) == 1.5
    @test A(3.0) == 2.0
    @test A(4.0) == 3.0
    @test @inferred(output_dim(A)) == 0
    @test @inferred(output_size(A)) == ()

    u = [0.0, NaN, 2.0, 3.0]
    A = @inferred(LinearInterpolation(u, t; extrapolation = ExtrapolationType.Extension))
    @test A(1.0) == 0.0
    @test isnan(A(2.0))
    @test isnan(A(2.5))
    @test A(3.0) == 2.0
    @test A(4.0) == 3.0
    @test @inferred(output_dim(A)) == 0
    @test @inferred(output_size(A)) == ()

    u = [0.0, 1.0, NaN, 3.0]
    A = @inferred(LinearInterpolation(u, t; extrapolation = ExtrapolationType.Extension))
    @test A(1.0) == 0.0
    @test A(2.0) == 1.0
    @test isnan(A(2.5))
    @test isnan(A(3.0))
    @test A(4.0) == 3.0
    @test @inferred(output_dim(A)) == 0
    @test @inferred(output_size(A)) == ()

    u = [0.0, 1.0, 2.0, NaN]
    A = @inferred(LinearInterpolation(u, t; extrapolation = ExtrapolationType.Extension))
    @test A(1.0) == 0.0
    @test A(2.0) == 1.0
    @test A(3.0) == 2.0
    @test isnan(A(3.5))
    @test isnan(A(4.0))
    @test @inferred(output_dim(A)) == 0
    @test @inferred(output_size(A)) == ()

    u = [0.0, 1.0, 2.0, NaN]
    A = @inferred(LinearInterpolation(u, t; extrapolation = ExtrapolationType.Extension))
    @test A(1.0) == 0.0
    @test A(2.0) == 1.0
    @test A(3.0) == 2.0
    @test isnan(A(3.5))
    @test isnan(A(4.0))
    @test @inferred(output_dim(A)) == 0
    @test @inferred(output_size(A)) == ()

    # Test type stability
    u = Float32.(1:5)
    t = Float32.(1:5)
    A1 = @inferred(LinearInterpolation(u, t; extrapolation = ExtrapolationType.Extension))
    u = 1:5
    t = 1:5
    A2 = @inferred(LinearInterpolation(u, t; extrapolation = ExtrapolationType.Extension))
    u = [1 // i for i in 1:5]
    t = (1:5)
    A3 = @inferred(LinearInterpolation(u, t; extrapolation = ExtrapolationType.Extension))
    u = [1 // i for i in 1:5]
    t = [1 // (6 - i) for i in 1:5]
    A4 = @inferred(LinearInterpolation(u, t; extrapolation = ExtrapolationType.Extension))

    F32 = Float32(1)
    F64 = Float64(1)
    I32 = Int32(1)
    I64 = Int64(1)
    R32 = Int32(1) // Int32(1)
    R64 = 1 // 1
    for A in Any[A1, A2, A3, A4]
        @test @inferred(A(F32)) === A(F32)
        @test @inferred(A(F64)) === A(F64)
        @test @inferred(A(I32)) === A(I32)
        @test @inferred(A(I64)) === A(I64)
        @test @inferred(A(R32)) === A(R32)
        @test @inferred(A(R64)) === A(R64)
    end

    # NaN time value for Unitful arrays: issue #365
    t = (0:3)u"s" # Unitful quantities
    u = [0, -2, -1, -2]u"m"
    A = @inferred(LinearInterpolation(u, t; extrapolation = ExtrapolationType.Extension))
    @test isnan(A(NaN * u"s"))
    @test @inferred(output_dim(A)) == 0
    @test @inferred(output_size(A)) == ()

    # Nan time value:
    t = 0.0:3  # Floats
    u = [0, -2, -1, -2]
    A = @inferred(LinearInterpolation(u, t; extrapolation = ExtrapolationType.Extension))
    dA = t -> ForwardDiff.derivative(A, t)
    @test isnan(dA(NaN))
    @test @inferred(output_dim(A)) == 0
    @test @inferred(output_size(A)) == ()

    t = 0:3  # Integers
    u = [0, -2, -1, -2]
    A = @inferred(LinearInterpolation(u, t; extrapolation = ExtrapolationType.Extension))
    dA = t -> ForwardDiff.derivative(A, t)
    @test isnan(dA(NaN))
    @test @inferred(output_dim(A)) == 0
    @test @inferred(output_size(A)) == ()

    # Test derivative at point gives derivative to the right (except last is to left):
    ts = t[begin:(end - 1)]
    @test dA.(ts) == dA.(ts .+ 0.5)
    # Test last derivative is to the left:
    @test dA(last(t)) == dA(last(t) - 0.5)

    # Test array-valued interpolation
    u = collect.(2.0collect(1:10))
    t = 1.0collect(1:10)
    A = @inferred(LinearInterpolation(u, t; extrapolation = ExtrapolationType.Extension))
    @test A(0) == fill(0.0)
    @test A(5.5) == fill(11.0)
    @test A(11) == fill(22)
    @test @inferred(output_dim(A)) == 0 # values are 0-dimensional arrays!
    @test @inferred(output_size(A)) == ()

    # Test constant -Inf interpolation
    u = [-Inf, -Inf]
    t = [0.0, 1.0]
    A = @inferred(LinearInterpolation(u, t))
    @test A(0.0) == -Inf
    @test A(0.5) == -Inf

    # Test extrapolation
    u = 2.0collect(1:10)
    t = 1.0collect(1:10)
    A = @inferred(LinearInterpolation(u, t; extrapolation = ExtrapolationType.Extension))
    @test A(-1.0) == -2.0
    @test A(11.0) == 22.0
    A = @inferred(LinearInterpolation(u, t))
    @test_throws DataInterpolations.LeftExtrapolationError A(-1.0)
    @test_throws DataInterpolations.RightExtrapolationError A(11.0)
    @test_throws DataInterpolations.LeftExtrapolationError A([-1.0, 11.0])

    # ForwardDiff gradient w.r.t. t with duplicate time points (issue #510)
    test_tvals = [0.0, 1.0, 1.0, 5.0]
    test_uvals = [1.0, 2.0, 4.0, 8.0]
    f(tvals) = LinearInterpolation(test_uvals, tvals)(3.5)
    @test_nowarn ForwardDiff.gradient(f, test_tvals)

    # Differentiate through both values and knots simultaneously with 15+ knots,
    # which promotes the knot vector to ForwardDiff.Dual and exercises the
    # SearchProperties linearity probe (regression for the v9.0.0 breakage;
    # fixed upstream in FindFirstFunctions 3.2).
    test_tvals = collect(0.0:14.0)
    test_uvals = test_tvals .+ 1.0
    parameters = vcat(test_uvals, test_tvals)
    function f_all(parameters)
        uvals = parameters[1:15]
        tvals = parameters[16:30]
        return LinearInterpolation(uvals, tvals)(2.5)
    end
    expected_gradient = zeros(30)
    expected_gradient[3:4] .= 0.5
    expected_gradient[18:19] .= -0.5
    @test ForwardDiff.gradient(f_all, parameters) == expected_gradient

    @testset "Sorted-batch evaluator" begin
        u_b = [0.0, 2.0, 1.0, 3.0, 2.0, 6.0, 5.5, 5.5, 2.7, 5.1, 3.0]
        t_b = collect(0.0:10.0)

        # Each fast-path extrapolation mode matches the per-point path
        for el in (
                    ExtrapolationType.Constant,
                    ExtrapolationType.Linear,
                    ExtrapolationType.Extension,
                ),
                er in (
                    ExtrapolationType.Constant,
                    ExtrapolationType.Linear,
                    ExtrapolationType.Extension,
                )

            A_b = LinearInterpolation(
                u_b, t_b; extrapolation_left = el, extrapolation_right = er
            )
            tt = collect(-2.0:0.4:12.0)
            out = similar(tt)
            A_b(out, tt)
            for k in eachindex(tt)
                @test out[k] ≈ A_b(tt[k])
            end
        end

        # Periodic/Reflective fall back to map!
        for ext in (ExtrapolationType.Periodic, ExtrapolationType.Reflective)
            A_b = LinearInterpolation(u_b, t_b; extrapolation = ext)
            tt = collect(-3.0:0.5:13.0)
            out = similar(tt)
            A_b(out, tt)
            for k in eachindex(tt)
                @test out[k] ≈ A_b(tt[k])
            end
        end

        # ExtrapolationType.None throws on out-of-range
        A_none = LinearInterpolation(u_b, t_b)
        @test_throws DataInterpolations.LeftExtrapolationError A_none(
            similar([-1.0, 5.0]), [-1.0, 5.0]
        )
        @test_throws DataInterpolations.RightExtrapolationError A_none(
            similar([5.0, 11.0]), [5.0, 11.0]
        )

        # Unsorted falls back to map!
        A_b = LinearInterpolation(u_b, t_b; extrapolation = ExtrapolationType.Constant)
        tt_u = [3.1, 7.7, 0.2, 5.5, 9.9]
        out_u = similar(tt_u)
        A_b(out_u, tt_u)
        for k in eachindex(tt_u)
            @test out_u[k] ≈ A_b(tt_u[k])
        end

        # Sparse n >> m case: this is where the FindFirstFunctions path
        # kicks in. Verify both correctness and that it doesn't error.
        rng = StableRNG(1)
        n, m = 4096, 4
        t_big = sort!(rand(rng, n) .* 10.0)
        u_big = rand(rng, n)
        tt_sparse = sort!(rand(rng, m) .* 10.0)
        A_big = LinearInterpolation(
            u_big, t_big; extrapolation = ExtrapolationType.Constant
        )
        out_sparse = similar(tt_sparse)
        A_big(out_sparse, tt_sparse)
        for k in eachindex(tt_sparse)
            @test out_sparse[k] ≈ A_big(tt_sparse[k])
        end

        # DimensionMismatch
        @test_throws DimensionMismatch LinearInterpolation(u_b, t_b)(
            zeros(3), [1.0, 2.0]
        )
    end

    @testset "Uniform-grid fast path parity" begin
        # The uniform lerp differs from the slope form by a few ulps; the
        # realistic bound is `length(t) * eps * max(|u|)`.
        function slope_form_eval(A, q)
            idx = DataInterpolations.get_idx(A, q, A.iguesser)
            t1 = A.t[idx]
            u1 = A.u[idx]
            slope = DataInterpolations.get_parameters(A, idx)
            return u1 + slope * (q - t1)
        end

        rng = StableRNG(0xfacefeed)
        n = 1001
        t_r = range(0.0, 10.0; length = n)   # Range knots (static path)
        t_v = collect(t_r)                   # uniform Vector knots (runtime path)
        u = randn(rng, n)

        for t in (t_r, t_v)
            A = LinearInterpolation(u, t)
            @test A.t_props.is_uniform
            @test A.kind === FindFirstFunctions.KIND_UNIFORM_STEP

            tol = n * eps(Float64) * maximum(abs, u)
            qs = sort!(rand(rng, 5000) .* 9.999)
            for q in qs
                @test isapprox(A(q), slope_form_eval(A, q); atol = tol, rtol = 0)
            end
        end

        # Non-uniform: slope path, exact match.
        t_nu = sort!(rand(StableRNG(0xcafef00d), n)) .* 10.0
        A_nu = LinearInterpolation(u, t_nu)
        @test !A_nu.t_props.is_uniform
        @test A_nu.kind !== FindFirstFunctions.KIND_UNIFORM_STEP
        qs_nu = sort!(rand(StableRNG(0x0b0bcafe), 5000)) .* (last(t_nu) - first(t_nu)) .+
            first(t_nu)
        for q in qs_nu
            @test A_nu(q) == slope_form_eval(A_nu, q)
        end

        # Uniform at the sampled probe points but jittered between them:
        # must not be classified uniform (a false positive corrupts the lerp).
        t_trick = collect(1.0:101.0)
        t_trick[52:60] .= range(54.5, 60.0, length = 9)
        A_trick = LinearInterpolation(randn(StableRNG(0xdeadbeef), 101), t_trick)
        @test !A_trick.t_props.is_uniform
        @test A_trick.kind !== FindFirstFunctions.KIND_UNIFORM_STEP

        # Extension extrapolation: t far outside the span pushes the float
        # index past typemax(Int); the kernel must clamp before truncating.
        A_ext = LinearInterpolation(
            u, t_v; extrapolation = ExtrapolationType.Extension
        )
        for q in (1.0e300, -1.0e300)
            @test isapprox(A_ext(q), slope_form_eval(A_ext, q); rtol = 1.0e-10)
        end

        # push! leaves t_props/kind stale; the fast path must detect the
        # changed spacing against the live knots and fall back.
        t_m = collect(0.0:1.0:10.0)
        A_m = LinearInterpolation(sin.(t_m), t_m)
        @test A_m.kind === FindFirstFunctions.KIND_UNIFORM_STEP
        push!(A_m, -0.3, 10.5)   # breaks the uniform spacing (1.0 → 0.5)
        # mutated region falls back (exact); untouched region keeps the lerp.
        for q in (10.1, 10.25, 10.4)
            @test A_m(q) == slope_form_eval(A_m, q)
        end
        for q in (5.5, 0.3)
            @test isapprox(A_m(q), slope_form_eval(A_m, q); atol = 1.0e-12)
        end
    end
    # Too few points throw an informative error
    @test_throws ArgumentError LinearInterpolation([1.0], [1.0])
    @test_throws ArgumentError LinearInterpolation(rand(2, 1), [1.0])
    @test_throws ArgumentError LinearInterpolation([rand(2)], [1.0])

    # Repeated knots encode jumps (issue #610): the zero-width segment is the
    # discontinuity, and at the knot itself the value is right-continuous (the
    # post-jump value, like `ConstantInterpolation` with `dir = :left`).
    @testset "Repeated knots (jumps)" begin
        u = [1.0, 2.0, 1.0, 0.0, 1.0, 1.0]
        t = [0.0, 1.0, 1.0, 2.0, 2.0, 3.0]
        for A in (
                LinearInterpolation(u, t),
                LinearInterpolation(u, t; cache_parameters = true),
            )
            # Segments between jumps interpolate normally
            @test A(0.5) ≈ 1.5
            @test A(1.5) ≈ 0.5
            @test A(2.5) ≈ 1.0
            # The left/right limits straddle each jump
            @test A(1.0 - eps()) ≈ 2.0
            @test A(1.0 + eps()) ≈ 1.0
            @test isapprox(A(2.0 - eps()), 0.0; atol = 1.0e-14)
            @test A(2.0 + eps()) ≈ 1.0
            # At the knot itself: post-jump value
            @test A(1.0) == 1.0
            @test A(2.0) == 1.0
            # `derivative` is documented as the left derivative at a knot
            @test DataInterpolations.derivative(A, 1.0) == 1.0
            @test DataInterpolations.derivative(A, 2.0) == -1.0
            # Sorted-batch evaluator picks the same (post-jump) segment as `A(t)`
            tt = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
            out = similar(tt)
            A(out, tt)
            @test out ≈ A.(tt)
            # Zero-width segments contribute nothing to the integral
            @test DataInterpolations.integral(A, 3.0) ≈ 3.0
        end

        # Matrix- and vector-of-vectors-valued data take the same code paths
        u_vov = [[ui, -ui] for ui in u]
        A_vov = LinearInterpolation(u_vov, t)
        @test A_vov(1.0) == [1.0, -1.0]
        @test A_vov(0.5) ≈ [1.5, -1.5]
        u_mat = reduce(hcat, u_vov)
        A_mat = LinearInterpolation(u_mat, t)
        @test A_mat(1.0) == [1.0, -1.0]
        @test A_mat(0.5) ≈ [1.5, -1.5]

        # Long knot vector: exercises the `searchsortedlast!` batch branch
        # (`32 * n_interior < n`) at a repeated knot.
        t_big = sort!([collect(0.0:199.0); 50.0])
        u_big = collect(1.0:201.0)
        A_big = LinearInterpolation(u_big, t_big)
        tt_big = [49.5, 50.0, 50.5]
        out_big = similar(tt_big)
        A_big(out_big, tt_big)
        @test out_big ≈ A_big.(tt_big)
        @test A_big(50.0) == 52.0
    end
end

@testset "Quadratic Interpolation" begin
    test_interpolation_type(QuadraticInterpolation)

    u = [1.0, 4.0, 9.0, 16.0]
    t = [1.0, 2.0, 3.0, 4.0]
    A = @inferred(QuadraticInterpolation(u, t; extrapolation = ExtrapolationType.Extension))

    for (_t, _u) in zip(t, u)
        @test A(_t) == _u
    end
    @test A(0.0) == 0.0
    @test A(1.5) == 2.25
    @test A(2.5) == 6.25
    @test A(3.5) == 12.25
    @test A(5.0) == 25
    test_cached_index(A)
    @test @inferred(output_dim(A)) == 0
    @test @inferred(output_size(A)) == ()

    # backward-looking interpolation
    u = [1.0, 4.0, 9.0, 16.0]
    t = [1.0, 2.0, 3.0, 4.0]
    A = @inferred(
        QuadraticInterpolation(
            u, t, :Backward; extrapolation = ExtrapolationType.Extension
        )
    )

    for (_t, _u) in zip(t, u)
        @test A(_t) == _u
    end
    @test A(0.0) == 0.0
    @test A(1.5) == 2.25
    @test A(2.5) == 6.25
    @test A(3.5) == 12.25
    @test A(5.0) == 25
    test_cached_index(A)

    # Test both forward and backward-looking quadratic interpolation
    u = [1.0, 4.5, 6.0, 2.0]
    t = [1.0, 2.0, 3.0, 4.0]
    A_f = @inferred(QuadraticInterpolation(u, t, :Forward))
    A_b = @inferred(QuadraticInterpolation(u, t, :Backward))

    for (_t, _u) in zip(t, u)
        @test A_f(_t) == _u
        @test A_b(_t) == _u
    end
    l₀, l₁, l₂ = 0.375, 0.75, -0.125
    # In the first subinterval they're the same (no other option)
    @test A_f(1.5) ≈ l₀ * u[1] + l₁ * u[2] + l₂ * u[3]
    @test A_b(1.5) ≈ l₀ * u[1] + l₁ * u[2] + l₂ * u[3]
    # In the second subinterval they should be different
    @test A_f(2.5) ≈ l₀ * u[2] + l₁ * u[3] + l₂ * u[4]
    @test A_b(2.5) ≈ l₂ * u[1] + l₁ * u[2] + l₀ * u[3]
    # In the last subinterval they should be the same again
    @test A_f(3.5) ≈ l₂ * u[2] + l₁ * u[3] + l₀ * u[4]
    @test A_b(3.5) ≈ l₂ * u[2] + l₁ * u[3] + l₀ * u[4]

    test_cached_index(A_f)
    test_cached_index(A_b)

    # Matrix interpolation test
    u = [1.0 4.0 9.0 16.0; 1.0 4.0 9.0 16.0]
    @test @inferred(
        QuadraticInterpolation(
            u, t; extrapolation = ExtrapolationType.Extension
        )
    ) isa QuadraticInterpolation skip = VERSION < v"1.11"
    A = QuadraticInterpolation(u, t; extrapolation = ExtrapolationType.Extension)

    for (_t, _u) in zip(t, eachcol(u))
        @test A(_t) == _u
    end
    @test A(0.0) == [0.0, 0.0]
    @test A(1.5) == [2.25, 2.25]
    @test A(2.5) == [6.25, 6.25]
    @test A(3.5) == [12.25, 12.25]
    @test A(5.0) == [25.0, 25.0]
    @test @inferred(output_dim(A)) == 1
    @test @inferred(output_size(A)) == (2,)

    # Vector{Vector} interpolation test
    u_ = [1.0, 4.0, 9.0, 16.0]' .* ones(5)
    u = [u_[:, i] for i in 1:size(u_, 2)]
    A = @inferred(QuadraticInterpolation(u, t; extrapolation = ExtrapolationType.Extension))
    @test A(0) == zeros(5)
    @test A(1.5) == 2.25 * ones(5)
    @test A(2.5) == 6.25 * ones(5)
    @test A(3.5) == 12.25 * ones(5)
    @test A(5.0) == 25.0 * ones(5)
    @test @inferred(output_dim(A)) == 1
    @test @inferred(output_size(A)) == (5,)
    # Vector{Vector} integral
    A_scalar = QuadraticInterpolation(u_[1, :], t; extrapolation = ExtrapolationType.Extension)
    @test DataInterpolations.integral(A, t[1], t[end])[1] ≈
        DataInterpolations.integral(A_scalar, t[1], t[end])
    A_cached = QuadraticInterpolation(
        u, t; extrapolation = ExtrapolationType.Extension, cache_parameters = true
    )
    @test DataInterpolations.integral(A_cached, t[1], t[end]) ≈
        DataInterpolations.integral(A, t[1], t[end])
    # Test allocation-free interpolation with Vector{StaticArrays.SVector}
    u_s = [convert(SVector{length(u[1])}, i) for i in u]
    @test @inferred(
        QuadraticInterpolation(
            u_s, t; extrapolation = ExtrapolationType.Extension
        )
    ) isa QuadraticInterpolation
    A_s = QuadraticInterpolation(u_s, t; extrapolation = ExtrapolationType.Extension)
    for x in (0, 1.5, 2.5, 3.5, 5.0)
        @test A(x) == A_s(x)
    end
    @test A_s(0) isa SVector{length(u[1])}

    # Vector{Matrix} interpolation test
    u = [repeat(u[i], 1, 3) for i in 1:4]
    @test @inferred(
        QuadraticInterpolation(
            u, t; extrapolation = ExtrapolationType.Extension
        )
    ) isa QuadraticInterpolation
    A = QuadraticInterpolation(u, t; extrapolation = ExtrapolationType.Extension)
    @test A(0) == zeros(5, 3)
    @test A(1.5) == 2.25 * ones(5, 3)
    @test A(2.5) == 6.25 * ones(5, 3)
    @test A(3.5) == 12.25 * ones(5, 3)
    @test A(5.0) == 25.0 * ones(5, 3)
    @test @inferred(output_dim(A)) == 2
    @test @inferred(output_size(A)) == (5, 3)

    # Test extrapolation
    u = [1.0, 4.5, 6.0, 2.0]
    t = [1.0, 2.0, 3.0, 4.0]
    A = @inferred(QuadraticInterpolation(u, t; extrapolation = ExtrapolationType.Extension))
    @test A(0.0) == -4.5
    @test A(5.0) == -7.5
    A = @inferred(QuadraticInterpolation(u, t))
    @test_throws DataInterpolations.LeftExtrapolationError A(0.0)
    @test_throws DataInterpolations.RightExtrapolationError A(5.0)

    # Duplicate time points throw an informative error instead of silently
    # producing NaN across the segments touching the duplicate (#475)
    @test_throws ArgumentError QuadraticInterpolation(
        [1.0, 2.0, 3.0, 4.0, 5.0], [0.0, 1.0, 1.0, 2.0, 3.0]
    )
    @test_throws ArgumentError QuadraticInterpolation(
        rand(2, 5), [0.0, 1.0, 1.0, 2.0, 3.0]
    )
    @test_throws ArgumentError QuadraticInterpolation(
        [rand(2) for _ in 1:5], [0.0, 1.0, 1.0, 2.0, 3.0]
    )
    # Too few points throw an informative error
    @test_throws ArgumentError QuadraticInterpolation([1.0, 2.0], [1.0, 2.0])
    @test_throws ArgumentError QuadraticInterpolation(rand(2, 2), [1.0, 2.0])
    @test_throws ArgumentError QuadraticInterpolation([rand(2), rand(2)], [1.0, 2.0])
end

@testset "Lagrange Interpolation" begin
    test_interpolation_type(LagrangeInterpolation)

    u = [1.0, 4.0, 9.0]
    t = [1.0, 2.0, 3.0]
    A = @inferred(LagrangeInterpolation(u, t))

    @test A(2.0) == 4.0
    @test A(1.5) == 2.25
    @test @inferred(output_dim(A)) == 0
    @test @inferred(output_size(A)) == ()

    u = [1.0, 8.0, 27.0, 64.0]
    t = [1.0, 2.0, 3.0, 4.0]
    A = @inferred(LagrangeInterpolation(u, t))

    @test A(2.0) == 8.0
    @test A(1.5) ≈ 3.375
    @test A(3.5) ≈ 42.875

    u = [1.0 4.0 9.0 16.0; 1.0 4.0 9.0 16.0]
    A = @inferred(LagrangeInterpolation(u, t))

    @test A(2.0) == [4.0, 4.0]
    @test A(1.5) ≈ [2.25, 2.25]
    @test A(3.5) ≈ [12.25, 12.25]
    @test @inferred(output_dim(A)) == 1
    @test @inferred(output_size(A)) == (2,)

    u_ = [1.0, 4.0, 9.0]' .* ones(4)
    u = [u_[:, i] for i in 1:size(u_, 2)]
    t = [1.0, 2.0, 3.0]
    A = @inferred(LagrangeInterpolation(u, t))

    @test A(2.0) == 4.0 * ones(4)
    @test A(1.5) == 2.25 * ones(4)
    @test @inferred(output_dim(A)) == 1
    @test @inferred(output_size(A)) == (4,)

    u_ = [1.0, 8.0, 27.0, 64.0]' .* ones(4)
    u = [u_[:, i] for i in 1:size(u_, 2)]
    t = [1.0, 2.0, 3.0, 4.0]
    A = @inferred(LagrangeInterpolation(u, t))

    @test A(2.0) == 8.0 * ones(4)
    @test A(1.5) ≈ 3.375 * ones(4)
    @test A(3.5) ≈ 42.875 * ones(4)
    @test @inferred(output_dim(A)) == 1
    @test @inferred(output_size(A)) == (4,)

    u = [repeat(u[i], 1, 3) for i in 1:4]
    A = @inferred(LagrangeInterpolation(u, t))

    @test A(2.0) == 8.0 * ones(4, 3)
    @test A(1.5) ≈ 3.375 * ones(4, 3)
    @test A(3.5) ≈ 42.875 * ones(4, 3)
    @test @inferred(output_dim(A)) == 2
    @test @inferred(output_size(A)) == (4, 3)

    # Test extrapolation
    u = [1.0, 4.0, 9.0]
    t = [1.0, 2.0, 3.0]
    A = @inferred(LagrangeInterpolation(u, t; extrapolation = ExtrapolationType.Extension))
    @test A(0.0) == 0.0
    @test A(4.0) ≈ 16.0
    A = @inferred(LagrangeInterpolation(u, t))
    @test_throws DataInterpolations.LeftExtrapolationError A(-1.0)
    @test_throws DataInterpolations.RightExtrapolationError A(4.0)

    # Duplicate time points throw an informative error instead of silently
    # producing NaN across (almost) the entire domain (#475)
    @test_throws ArgumentError LagrangeInterpolation(
        [1.0, 2.0, 3.0, 4.0, 5.0], [0.0, 1.0, 1.0, 2.0, 3.0]
    )
    @test_throws ArgumentError LagrangeInterpolation(
        rand(2, 5), [0.0, 1.0, 1.0, 2.0, 3.0]
    )
    @test_throws ArgumentError LagrangeInterpolation(
        [rand(2) for _ in 1:5], [0.0, 1.0, 1.0, 2.0, 3.0]
    )
end

@testset "Akima Interpolation" begin
    test_interpolation_type(AkimaInterpolation)

    u = [0.0, 2.0, 1.0, 3.0, 2.0, 6.0, 5.5, 5.5, 2.7, 5.1, 3.0]
    t = collect(0.0:10.0)
    A = @inferred(AkimaInterpolation(u, t))

    @test A(0.0) ≈ 0.0
    @test A(0.5) ≈ 1.375
    @test A(1.0) ≈ 2.0
    @test A(1.5) ≈ 1.5
    @test A(2.5) ≈ 1.953125
    @test A(3.5) ≈ 2.484375
    @test A(4.5) ≈ 4.1363636363636366866103344
    @test A(5.1) ≈ 5.9803623910336236590978842
    @test A(6.5) ≈ 5.5067291516462386624652936
    @test A(7.2) ≈ 5.2031367459745245795943447
    @test A(8.6) ≈ 4.1796554159017080820603951
    @test A(9.9) ≈ 3.4110386597938129327189927
    @test A(10.0) ≈ 3.0
    test_cached_index(A)
    @test @inferred(output_dim(A)) == 0
    @test @inferred(output_size(A)) == ()

    # Test extrapolation
    A = @inferred(AkimaInterpolation(u, t; extrapolation = ExtrapolationType.Extension))
    @test A(-1.0) ≈ -5.0
    @test A(11.0) ≈ -3.924742268041234
    A = @inferred(AkimaInterpolation(u, t))
    @test_throws DataInterpolations.LeftExtrapolationError A(-1.0)
    @test_throws DataInterpolations.RightExtrapolationError A(11.0)

    # Two points: the straight line through them
    for modified in (false, true)
        A2 = AkimaInterpolation([1.0, 3.0], [0.0, 2.0]; modified)
        @test A2.b == [1.0, 1.0]
        @test A2.(0.0:0.25:2.0) ≈ 1.0 .+ (0.0:0.25:2.0)
    end

    # Modified Akima (makima) — same struct, different b computation
    @testset "Modified Akima (makima)" begin
        A_makima = @inferred(AkimaInterpolation(u, t; modified = true))
        # Interpolates the data points exactly
        for i in eachindex(t)
            @test A_makima(t[i]) ≈ u[i]
        end
        # Differs from standard Akima on this data set
        A_std = AkimaInterpolation(u, t)
        @test any(
            !isapprox(A_makima(ti), A_std(ti); atol = 1.0e-12)
                for ti in 0.5:1.0:9.5
        )

        # Compare against a direct vectorized implementation of the makima formula
        n = length(t)
        dt_vec = diff(t)
        m = Array{eltype(u)}(undef, n + 3)
        m[3:(end - 2)] = diff(u) ./ dt_vec
        m[2] = 2m[3] - m[4]
        m[1] = 2m[2] - m[3]
        m[end - 1] = 2m[end - 2] - m[end - 3]
        m[end] = 2m[end - 1] - m[end - 2]
        w1 = abs.(m[4:end] .- m[3:(end - 1)]) .+
            abs.(m[4:end] .+ m[3:(end - 1)]) ./ 2
        w2 = abs.(m[2:(end - 2)] .- m[1:(end - 3)]) .+
            abs.(m[2:(end - 2)] .+ m[1:(end - 3)]) ./ 2
        b_ref = (w1 .* m[2:(end - 2)] .+ w2 .* m[3:(end - 1)]) ./ (w1 .+ w2)
        @test A_makima.b ≈ b_ref

        # Makima avoids the w1 + w2 == 0 division-by-zero edge case
        # that the original Akima formula explicitly works around: a
        # constant-then-constant signal produces zero forward and backward
        # slope differences at the transition.
        u_flat = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0]
        t_flat = collect(0.0:5.0)
        A_flat = @inferred(AkimaInterpolation(u_flat, t_flat; modified = true))
        @test all(isfinite, A_flat.b)
        @test all(isfinite, A_flat.c)
        @test all(isfinite, A_flat.d)
        for i in eachindex(t_flat)
            @test A_flat(t_flat[i]) ≈ u_flat[i]
        end

        # Extrapolation, derivatives and integrals work via the shared struct path
        A_ext = AkimaInterpolation(
            u, t; modified = true, extrapolation = ExtrapolationType.Extension
        )
        @test isfinite(A_ext(-1.0))
        @test isfinite(A_ext(11.0))
        @test isfinite(DataInterpolations.derivative(A_makima, 5.0))
        @test isfinite(DataInterpolations.integral(A_makima, 0.0, 10.0))
    end

    @testset "AbstractMatrix" begin
        t = 0.1:0.1:1.0
        u2d = [sin.(t) cos.(t)]' |> collect
        A = AkimaInterpolation(u2d, t)
        t_test = 0.1:0.05:1.0
        u_test = reduce(hcat, A.(t_test))
        @test isapprox(u_test[1, :], sin.(t_test), atol = 1.0e-3)
        @test isapprox(u_test[2, :], cos.(t_test), atol = 1.0e-3)
        @test @inferred(output_dim(A)) == 1
        @test @inferred(output_size(A)) == (2,)
    end
    @testset "AbstractArray{T, 3}" begin
        f3d(t) = [
            sin(t) cos(t);
            0.0 cos(2t)
        ]
        t = 0.1:0.1:1.0
        u3d = cat(f3d.(t)..., dims = 3)
        A = AkimaInterpolation(u3d, t)
        t_test = 0.1:0.05:1.0
        u_test = reduce(hcat, A.(t_test))
        f_test = reduce(hcat, f3d.(t_test))
        @test isapprox(u_test, f_test, atol = 1.0e-2)
        @test @inferred(output_dim(A)) == 2
        @test @inferred(output_size(A)) == (2, 2)
    end
    @testset "Vector{Vector}" begin
        t = 0.1:0.1:1.0
        u_vec = [[sin(t_), cos(t_)] for t_ in t]
        A = AkimaInterpolation(u_vec, t)
        t_test = 0.1:0.05:1.0
        u_test = reduce(hcat, A.(t_test))
        @test isapprox(u_test[1, :], sin.(t_test), atol = 1.0e-3)
        @test isapprox(u_test[2, :], cos.(t_test), atol = 1.0e-3)
        # derivative and integral share the same code path across shapes
        @test isapprox(
            DataInterpolations.derivative(A, 0.5)[1], cos(0.5), atol = 1.0e-2
        )
        @test isapprox(
            DataInterpolations.integral(A, t[1], t[end])[1],
            DataInterpolations.integral(AkimaInterpolation([u_[1] for u_ in u_vec], t), t[1], t[end]),
            atol = 1.0e-10
        )
    end

    @testset "Sorted-batch evaluator" begin
        u = [0.0, 2.0, 1.0, 3.0, 2.0, 6.0, 5.5, 5.5, 2.7, 5.1, 3.0]
        t = collect(0.0:10.0)

        for modified in (false, true)
            A = AkimaInterpolation(u, t; modified = modified)
            # Sorted query: fast path matches the per-point path
            tt = sort!([0.0, 0.5, 1.0, 2.7, 5.3, 7.9, 10.0])
            out = similar(tt)
            A(out, tt)
            for k in eachindex(tt)
                @test out[k] ≈ A(tt[k])
            end
            # Knot pass-through
            outk = similar(t)
            A(outk, t)
            for k in eachindex(t)
                @test outk[k] ≈ u[k]
            end
            # Unsorted query falls back to per-point and stays consistent
            tt_unsorted = [3.1, 7.7, 0.2, 5.5, 9.9]
            out_u = similar(tt_unsorted)
            A(out_u, tt_unsorted)
            for k in eachindex(tt_unsorted)
                @test out_u[k] ≈ A(tt_unsorted[k])
            end
        end

        # Each fast-path extrapolation mode matches the per-point path
        for el in (
                    ExtrapolationType.Constant,
                    ExtrapolationType.Linear,
                    ExtrapolationType.Extension,
                ),
                er in (
                    ExtrapolationType.Constant,
                    ExtrapolationType.Linear,
                    ExtrapolationType.Extension,
                )

            A = AkimaInterpolation(
                u, t; extrapolation_left = el, extrapolation_right = er
            )
            tt = collect(-2.0:0.4:12.0)
            out = similar(tt)
            A(out, tt)
            for k in eachindex(tt)
                @test out[k] ≈ A(tt[k])
            end
        end

        # Periodic/Reflective fall back to the map! path
        for ext in (ExtrapolationType.Periodic, ExtrapolationType.Reflective)
            A = AkimaInterpolation(u, t; extrapolation = ext)
            tt = collect(-3.0:0.5:13.0)
            out = similar(tt)
            A(out, tt)
            for k in eachindex(tt)
                @test out[k] ≈ A(tt[k])
            end
        end

        # ExtrapolationType.None throws when a sorted query is out of range
        A_none = AkimaInterpolation(u, t)
        @test_throws DataInterpolations.LeftExtrapolationError A_none(
            similar([-1.0, 5.0]), [-1.0, 5.0]
        )
        @test_throws DataInterpolations.RightExtrapolationError A_none(
            similar([5.0, 11.0]), [5.0, 11.0]
        )

        # DimensionMismatch
        A_dim = AkimaInterpolation(u, t)
        @test_throws DimensionMismatch A_dim(zeros(3), [1.0, 2.0])
    end

    # Interpolated values stay continuous where a slope weight crosses the cutoff.
    @testset "Akima small-weight cutoff continuity (#614)" begin
        t = collect(1.0:7.0)
        knots(e) = [
            0.02
            0.02 .+ cumsum(
                [
                    0.001, 0.001 + e, 0.01, 0.01 + 2e, 0.02, 0.022,
                ]
            )
        ]
        lo = 6.333336741333462e-12
        hi = 6.333336741333463e-12
        ulo = knots(lo)
        uhi = knots(hi)
        δ = maximum(abs, uhi .- ulo)

        v_lo = AkimaInterpolation(ulo, t)(2.5)
        v_hi = AkimaInterpolation(uhi, t)(2.5)

        # Bound from the Hermite form at the interval midpoint (unit spacing):
        #   A = (u_i + u_{i+1})/2 + (b_i - b_{i+1})/8
        # ⇒ |ΔA| ≤ δ + (|Δb_i| + |Δb_{i+1}|)/8.
        # Each knot slope is b = (1 - λ)·b_d + λ·b_w with λ = clamp(2w₁₂/tol - 1, 0, 1),
        # fallback b_d (a mean of two slopes) and b_w = m₂ + α(m₁ - m₂), α = w₁/w₁₂, so
        #   |Δb| ≤ max(|Δb_d|, |Δb_w|) + |Δλ|·|b_w - b_d|,
        #   |Δb_w| ≤ |Δm₂| + |Δ(m₁ - m₂)| + |Δα|·|m₁ - m₂|,
        #   |Δα| ≤ (|Δw₁| + |Δw₁₂|) / w_min,
        #   |Δλ| ≤ 2(|Δw₁₂| + r·|Δtol|) / tol_min, r = max w₁₂/tol,
        # and |b_w - b_d| is at most the spread of the four slopes in the stencil.
        # Each classic Akima weight is an absolute slope difference, so
        # |Δw| ≤ |Δm_a| + |Δm_b|. Interior divided differences change by ≤ 2δ;
        # one-step end extrapolation m₂ = 2m₃ - m₄ gives |Δm| ≤ 6δ. The midpoint
        # value at 2.5 only depends on knot slopes at i = 2, 3, whose stencils
        # stay within that amplification. tol = 1e-9·wmax also sees the two-step
        # end slopes (|Δm| ≤ 10δ), so |Δtol| ≤ 1e-9·40δ. w_min, tol_min, r and the
        # slope spreads are read from the two input vectors (not fitted to the
        # output jump).
        function padded_slopes(u, t_)
            n = length(u)
            m = Vector{eltype(u)}(undef, n + 3)
            for i in 1:(n - 1)
                m[i + 2] = (u[i + 1] - u[i]) / (t_[i + 1] - t_[i])
            end
            m[2] = 2 * m[3] - m[4]
            m[1] = 2 * m[2] - m[3]
            m[n + 2] = 2 * m[n + 1] - m[n]
            m[n + 3] = 2 * m[n + 2] - m[n + 1]
            return m
        end
        weight(m, i) = abs(m[i + 3] - m[i + 2]) + abs(m[i + 1] - m[i])
        w_min = tol_min = Inf
        r = diam = spread = 0.0
        for m in (padded_slopes(ulo, t), padded_slopes(uhi, t))
            tol = 1.0e-9 * maximum(i -> weight(m, i), eachindex(t))
            tol_min = min(tol_min, tol)
            for i in (2, 3)
                w12 = weight(m, i)
                @test 2 * w12 > tol
                w_min = min(w_min, w12)
                r = max(r, w12 / tol)
                diam = max(diam, abs(m[i + 1] - m[i + 2]))
                spread = max(spread, maximum(m[i:(i + 3)]) - minimum(m[i:(i + 3)]))
            end
        end
        Δm = 6δ
        Δw = 2 * Δm
        Δα = (Δw + 2 * Δw) / w_min
        Δλ = 2 * (2 * Δw + r * 1.0e-9 * 40δ) / tol_min
        Δb = Δm + 2 * Δm + Δα * diam + Δλ * spread
        bound = δ + Δb / 4

        @test abs(v_hi - v_lo) ≤ bound
    end

    # Zero-weight Duals must follow the fallback slope, not a 0/0 weighted path.
    @testset "Akima zero-weight ForwardDiff gradient (#614)" begin
        u = [1.0, 1.0, 1.0, 1.0, 2.0, 3.0]
        t = collect(1.0:6.0)
        f(x) = AkimaInterpolation(x, t)(2.5)
        g = ForwardDiff.gradient(f, u)
        # Master (tol-cutoff) ForwardDiff values for this input; independently
        # checked by central differences of the textbook formula with branches
        # frozen at the base point's weights (coordinate FD of the nonsmooth map
        # does not match).
        g_ref = [-0.125, 0.8125, 0.25, 0.0625, 0.0, 0.0]
        @test g ≈ g_ref

        function padded_m(x, t_)
            n = length(x)
            m = zeros(n + 3)
            for i in 1:(n - 1)
                m[i + 2] = (x[i + 1] - x[i]) / (t_[i + 1] - t_[i])
            end
            m[2] = 2 * m[3] - m[4]
            m[1] = 2 * m[2] - m[3]
            m[n + 2] = 2 * m[n + 1] - m[n]
            m[n + 3] = 2 * m[n + 2] - m[n + 1]
            return m
        end
        m0 = padded_m(u, t)
        function mid_frozen(x)
            n = length(x)
            m = Vector{eltype(x)}(undef, n + 3)
            for i in 1:(n - 1)
                m[i + 2] = (x[i + 1] - x[i]) / (t[i + 1] - t[i])
            end
            m[2] = 2 * m[3] - m[4]
            m[1] = 2 * m[2] - m[3]
            m[n + 2] = 2 * m[n + 1] - m[n]
            m[n + 3] = 2 * m[n + 2] - m[n + 1]
            b = similar(x)
            for i in 1:n
                w1 = abs(m[i + 3] - m[i + 2])
                w2 = abs(m[i + 1] - m[i])
                use_w = (abs(m0[i + 3] - m0[i + 2]) + abs(m0[i + 1] - m0[i])) > 0
                b[i] = use_w ? (w1 * m[i + 1] + w2 * m[i + 2]) / (w1 + w2) :
                    (m[i + 3] + m[i]) / 2
            end
            return 0.5 * (x[2] + x[3]) + 0.125 * (b[2] - b[3])
        end
        h = 1.0e-6
        g_fd = map(1:6) do j
            xp = copy(u)
            xm = copy(u)
            xp[j] += h
            xm[j] -= h
            return (mid_frozen(xp) - mid_frozen(xm)) / (2h)
        end
        @test g_fd ≈ g_ref rtol = 1.0e-5

        # Nested Duals (Hessian) take the same fallback at the flat knots. Reference
        # from SciML/DataInterpolations.jl@master and from an independent
        # reimplementation of master's tol-cutoff formula.
        H = ForwardDiff.hessian(f, u)
        H_ref = [
            0.0 -0.125 0.25 -0.125 0.0 0.0
            -0.125 0.5 -0.625 0.25 0.0 0.0
            0.25 -0.625 0.5 -0.125 0.0 0.0
            -0.125 0.25 -0.125 0.0 0.0 0.0
            0.0 0.0 0.0 0.0 0.0 0.0
            0.0 0.0 0.0 0.0 0.0 0.0
        ]
        @test all(isfinite, H)
        @test H ≈ H_ref
    end

    # Weights at rounding level must give the fallback slope, not pick a side of a corner.
    @testset "Akima rounding-level weights (#614)" begin
        # Ramp then plateau: at the corner m₁ = m₂ = 1 and m₃ = m₄ = 0, so b₄ is
        # the fallback (1 + 0)/2 and A(4.5) = 3 + (b₄ - b₅)/8 with b₅ = 0.
        t = collect(1.0:7.0)
        u0 = [0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0]
        for j in 0:7
            u = copy(u0)
            j > 0 && (u[j] = nextfloat(u[j]))
            A = AkimaInterpolation(u, t)
            @test A.b[4] ≈ 0.5
            @test A(4.5) ≈ 3 + 0.5 / 8
            g = ForwardDiff.gradient(x -> AkimaInterpolation(x, t)(4.5), u)
            @test maximum(abs, g) ≤ 1
        end

        # Decimal grids: the slopes either side of the corner are exact, the
        # divided differences only up to rounding.
        tt = collect(0.0:0.1:1.0)
        u = 0.7 .* abs.(tt .- 0.5)
        A = AkimaInterpolation(u, tt)
        @test A.b[6] ≈ 0 atol = 1.0e-12
        @test A(0.45) ≈ A(0.55)
        g = ForwardDiff.gradient(x -> AkimaInterpolation(x, tt)(0.55), u)
        @test maximum(abs, g) ≤ 1
        u = 0.3 .* min.(tt, 0.5)
        @test AkimaInterpolation(u, tt).b[6] ≈ 0.15
        g = ForwardDiff.gradient(x -> AkimaInterpolation(x, tt)(0.55), u)
        @test maximum(abs, g) ≤ 1
    end

    @testset "Akima slopes under extreme scaling" begin
        t = collect(1.0:7.0)
        u = [0.0, 1.0, 4.0, 9.0, 16.0, 20.0, 21.0]
        for modified in (false, true)
            b = AkimaInterpolation(u, t; modified).b
            for s in (1.0e300, 1.0e-300)
                @test AkimaInterpolation(s .* u, t; modified).b ./ s ≈ b
            end
        end
    end

    @testset "Akima tolerance" begin
        # Retain the smallest weight for other floating precisions as well.
        for T in (Float32, Float64, BigFloat)
            g, e = floatmin(T), eps(T(0))
            A = AkimaInterpolation(T[-2g, -g, 0, g, 2g - e, 3g - 2e], T.(0:5))
            @test DataInterpolations.derivative(A, T(2)) == g
        end
        g, e = floatmin(Float16), eps(Float16(0))
        probes = (
            (Float16[-2, -1, 0, g, 2g - e, 3g - 2e], Float16.(0:5), 1.75),
            (
                Float16[-2, -1, 0, 1, 2 - 2^-10, 3 - 2^-9],
                Float16[-2, -1, 0, 16384, 32768, 49152], -0.25,
            ),
        )
        for (samples, knots, query) in probes, cached in (false, true),
                layout in (identity, u -> reshape(u, 1, :), u -> [[v] for v in u]),
                options in ((;), (; tol = 1.0e-9))
            A = AkimaInterpolation(layout(samples), knots; cache_parameters = cached, options...)
            @test all(==(1), DataInterpolations.derivative(A, knots[3]))
            @test all(==(-0.25), A(query))
        end
        for cached in (false, true), modified in (false, true),
                layout in (identity, u -> reshape(u, 1, :), u -> [[v] for v in u])
            A = AkimaInterpolation(
                layout(Float16[0, 100]), Float16[0, 2^-10];
                modified, cache_parameters = cached
            )
            @test all(==(50), A(2.0^-11))
            @test all(==(102400), DataInterpolations.derivative(A, 2.0^-11))
            @test all(==(50 * 2.0^-10), DataInterpolations.integral(A, 0.0, 2.0^-10))
            for K in (Float32, Float64)
                D = AkimaInterpolation(
                    layout(Float16[0, 100]), K[0, 2^-10];
                    modified, cache_parameters = cached
                )
                @test eltype(first(D.b)) == K
                @test eltype(D(K(2^-11))) == K
                @test all(==(50), D(K(2^-11)))
                @test all(==(102400), DataInterpolations.derivative(D, K(2^-11)))
            end
            # A nonzero slope that would round to zero also needs wider storage.
            B = AkimaInterpolation(
                layout(Float16[0, eps(Float16(0))]), Float16[0, 2];
                modified, cache_parameters = cached
            )
            @test all(==(Float64(eps(Float16(0))) / 2), DataInterpolations.derivative(B, 1.0))
            C = AkimaInterpolation(layout(Float16[0, 2]), Float16[0, 1]; modified)
            @test eltype(first(C.b)) == Float16
        end
        # Individual weights fit Float16, but their sum exceeds floatmax(Float16).
        s = Float16[0, 0, -16000, 18000, -15000, 18500, 0, 0]
        samples = Float16.(cumsum([0; s]))
        knots = Float16.(0:8)
        for cached in (false, true),
                layout in (identity, u -> permutedims(hcat(u, u)), u -> [[v, v] for v in u]),
                options in ((; tol = 0.5), (;))
            u = layout(samples)
            A = AkimaInterpolation(u, knots; cache_parameters = cached, options...)
            reference = AkimaInterpolation(layout(Float64.(samples)), Float64.(knots); options...)
            @test A.b ≈ reference.b rtol = sqrt(eps(Float16))
        end
        for cached in (false, true),
                u in (
                    Float16[-52, -36, 0, 36, 52],
                    Float16[-52 -36 0 36 52; -52 -36 0 36 52],
                    [Float16[v, v] for v in (-52, -36, 0, 36, 52)],
                )
            t = Float16.(0:4) ./ Float16(1024)
            A = AkimaInterpolation(u, t; tol = 0.5, cache_parameters = cached)
            @test all(==(36864), DataInterpolations.derivative(A, t[3]))
            @test all(==(18), A(2.5 / 1024))
        end
        u, t = [0.0, 0, 0, 0, 2, 5, 8, 100, 100, 100], collect(0.0:9.0)
        # At knot 4 the weights are (1, 0), their global maximum sum is 92,
        # the weighted slope is 0, and the outer-secant mean is 3/2.
        @test AkimaInterpolation(u, t; tol = 0).b[4] == 0
        @test AkimaInterpolation(u, t; tol = 2 / 92).b[4] == 1.5
        @test AkimaInterpolation(u, t; tol = 4 / (3 * 92)).b[4] ≈ 0.75
        for modified in (false, true)
            @test AkimaInterpolation(u, t; modified).b ==
                AkimaInterpolation(u, t; modified, tol = 1.0e-9).b
            for bad in (-1, NaN)
                @test_throws ArgumentError AkimaInterpolation(u, t; modified, tol = bad)
                @test_throws ArgumentError AkimaInterpolation(permutedims(hcat(u, u)), t; modified, tol = bad)
                @test_throws ArgumentError AkimaInterpolation([[v, v] for v in u], t; modified, tol = bad)
            end
            for tol in (0, 1.0e-9)
                # Zero-weight AD uses a secant mean, preserving affine perturbations.
                @test ForwardDiff.derivative(
                    a -> DataInterpolations.derivative(
                        AkimaInterpolation(a .* t, t; modified, tol), 3.0
                    ), 0.0
                ) ≈ 1
                @test ForwardDiff.derivative(
                    a -> AkimaInterpolation(t .+ a .* t .^ 2, t; modified, tol)(2.25), 0.0
                ) ≈ 5.0625
                A = AkimaInterpolation(
                    BigFloat[1, 3], BigFloat[0, 3];
                    modified, tol, extrapolation = ExtrapolationType.Extension
                )
                @test A(big"1.5") ≈ 2
                @test A(big"-3") ≈ -1
                @test DataInterpolations.derivative(A, big"1.5") ≈ BigFloat(2) / 3
            end
            # Normalize before adding weights in exact mode.
            for cutoff in (0, 1.0e-9)
                A = AkimaInterpolation(
                    [0.0, 0.5, 1.0, 0.5, 0.0, 0.5, 1.0] .* 1.0e308, 1.0:7.0;
                    modified, tol = cutoff
                )
                @test A.b[4] ≈ -5.0e307
                @test A(3.5) ≈ 8.125e307
            end
        end
        # A common scale can erase the tiny secant that supplies the only weight.
        A = AkimaInterpolation([2.0e300, 1.0e300, 0.0, 1.0e-300, 1.0e-300], 0:4; tol = 0)
        @test A.b[3] ≈ -1.0e300
        @test DataInterpolations.derivative(A, 2.0) ≈ -1.0e300
        # Divide before doubling in the active blend, whose weights remain finite.
        for (T, scale) in ((Float16, Float16(4096)), (Float64, ldexp(1.0, 1020)))
            u = T.([0; cumsum([0, 0, -4, 4, -4, 0, 4, -4, 4, -3, 0, 0])]) .* scale
            A = AkimaInterpolation(u, T.(0:12); tol = 1)
            @test A.b[5] / scale ≈ -8 / 5 rtol = 4eps(T)
            @test A(T(4.5)) / scale ≈ -23 / 10 rtol = 4eps(T)
        end
        for cached in (false, true), scale in Float16[3072, 4096]
            u = Float16.([0; cumsum([0, 0, -4, 4, -4, 0, 4, -4, 4, -3, 0, 0])]) .* scale
            for samples in (u, reshape(u, 1, :), [[x] for x in u])
                A = AkimaInterpolation(samples, Float16.(0:12); tol = 1, cache_parameters = cached)
                scalar = x -> x isa Number ? x : only(x)
                @test scalar(DataInterpolations.derivative(A, Float16(4))) / scale ≈ -8 / 5 rtol = 4eps(Float16)
                @test scalar(A(Float16(4.5))) / scale ≈ -23 / 10 rtol = 4eps(Float16)
                @test scalar(DataInterpolations.derivative(A, Float16(4.5))) / scale ≈ -29 / 5 rtol = 4eps(Float16)
            end
        end
        for cached in (false, true)
            u = Float16[-40000, -40000, -40000, 0, 40000, 40000, 40000]
            for samples in (u, reshape(u, 1, :), [[x] for x in u])
                A = AkimaInterpolation(samples, Float16.(0:6); tol = 0, cache_parameters = cached)
                scalar = x -> x isa Number ? x : only(x)
                @test scalar(DataInterpolations.derivative(A, Float16(3))) ≈ Float16(40000)
                @test scalar(A(Float16(3.5))) ≈ Float16(22500)
            end
        end
        u = Float32[0, 0, 0, 0, 2.0e-18, 5.0e-18, 8.0e-18, 1.0e35, 1.0e35, 1.0e35]
        @test AkimaInterpolation(u, Float32.(0:9); tol = 1.0e-50).b[4] ≈ 1.5f-18
        @test AkimaInterpolation(u, Float32.(0:9); tol = 0).b[4] == 0
        # Makima's finite weights can overflow while adding the two secants.
        A = AkimaInterpolation(
            [0.0, 4.0e307, 4.0e307, 4.0e307], 0.0:3.0;
            modified = true, tol = 0
        )
        @test A.b[1] ≈ 5.2e307
        @test A(0.5) ≈ 2.65e307

    end

    # Duplicate time points throw an informative error instead of silently
    # producing NaN across the entire domain (#475)
    @test_throws ArgumentError AkimaInterpolation(
        [1.0, 2.0, 3.0, 4.0, 5.0], [0.0, 1.0, 1.0, 2.0, 3.0]
    )
    @test_throws ArgumentError AkimaInterpolation(
        rand(2, 5), [0.0, 1.0, 1.0, 2.0, 3.0]
    )
    @test_throws ArgumentError AkimaInterpolation(
        [rand(2) for _ in 1:5], [0.0, 1.0, 1.0, 2.0, 3.0]
    )
    # Too few points throw an informative error
    @test_throws ArgumentError AkimaInterpolation([1.0], [1.0])
    @test_throws ArgumentError AkimaInterpolation(rand(2, 1), [1.0])
    @test_throws ArgumentError AkimaInterpolation([rand(2)], [1.0])
end

@testset "ConstantInterpolation" begin
    test_interpolation_type(ConstantInterpolation)

    t = [1.0, 2.0, 3.0, 4.0]

    @testset "Vector case" for u in [[1.0, 2.0, 0.0, 1.0], ["B", "C", "A", "B"]]
        A = @inferred(
            ConstantInterpolation(
                u, t, dir = :right; extrapolation = ExtrapolationType.Extension
            )
        )
        @test A(0.5) == u[1]
        @test A(1.0) == u[1]
        @test A(1.5) == u[2]
        @test A(2.0) == u[2]
        @test A(2.5) == u[3]
        @test A(3.0) == u[3]
        @test A(3.5) == u[1]
        @test A(4.0) == u[1]
        @test A(4.5) == u[1]
        test_cached_index(A)
        @test @inferred(output_dim(A)) == 0

        A = @inferred(
            ConstantInterpolation(
                u, t; extrapolation = ExtrapolationType.Extension
            )
        ) # dir=:left is default
        @test A(0.5) == u[1]
        @test A(1.0) == u[1]
        @test A(1.5) == u[1]
        @test A(2.0) == u[2]
        @test A(2.5) == u[2]
        @test A(3.0) == u[3]
        @test A(3.5) == u[3]
        @test A(4.0) == u[1]
        @test A(4.5) == u[1]
        test_cached_index(A)
        @test @inferred(output_dim(A)) == 0
    end

    @testset "Matrix case" for u in [
            [1.0 2.0 0.0 1.0; 1.0 2.0 0.0 1.0],
            ["B" "C" "A" "B"; "B" "C" "A" "B"],
        ]
        A = @inferred(
            ConstantInterpolation(
                u, t, dir = :right; extrapolation = ExtrapolationType.Extension
            )
        )
        @test A(0.5) == u[:, 1]
        @test A(1.0) == u[:, 1]
        @test A(1.5) == u[:, 2]
        @test A(2.0) == u[:, 2]
        @test A(2.5) == u[:, 3]
        @test A(3.0) == u[:, 3]
        @test A(3.5) == u[:, 1]
        @test A(4.0) == u[:, 1]
        @test A(4.5) == u[:, 1]
        test_cached_index(A)
        @test @inferred(output_dim(A)) == 1

        A = @inferred(
            ConstantInterpolation(
                u, t; extrapolation = ExtrapolationType.Extension
            )
        ) # dir=:left is default
        @test A(0.5) == u[:, 1]
        @test A(1.0) == u[:, 1]
        @test A(1.5) == u[:, 1]
        @test A(2.0) == u[:, 2]
        @test A(2.5) == u[:, 2]
        @test A(3.0) == u[:, 3]
        @test A(3.5) == u[:, 3]
        @test A(4.0) == u[:, 1]
        @test A(4.5) == u[:, 1]
        test_cached_index(A)
        @test @inferred(output_dim(A)) == 1
    end

    @testset "Vector of Vectors case" for u in [
            [[1.0, 2.0], [0.0, 1.0], [1.0, 2.0], [0.0, 1.0]],
            [["B", "C"], ["A", "B"], ["B", "C"], ["A", "B"]],
        ]
        A = @inferred(
            ConstantInterpolation(
                u, t, dir = :right; extrapolation = ExtrapolationType.Extension
            )
        )
        @test A(0.5) == u[1]
        @test A(1.0) == u[1]
        @test A(1.5) == u[2]
        @test A(2.0) == u[2]
        @test A(2.5) == u[3]
        @test A(3.0) == u[3]
        @test A(3.5) == u[4]
        @test A(4.0) == u[4]
        @test A(4.5) == u[4]
        test_cached_index(A)
        @test @inferred(output_dim(A)) == 1
        @test @inferred(output_size(A)) == (2,)

        A = @inferred(
            ConstantInterpolation(
                u, t; extrapolation = ExtrapolationType.Extension
            )
        ) # dir=:left is default
        @test A(0.5) == u[1]
        @test A(1.0) == u[1]
        @test A(1.5) == u[1]
        @test A(2.0) == u[2]
        @test A(2.5) == u[2]
        @test A(3.0) == u[3]
        @test A(3.5) == u[3]
        @test A(4.0) == u[4]
        @test A(4.5) == u[4]
        test_cached_index(A)
        @test @inferred(output_dim(A)) == 1
        @test @inferred(output_size(A)) == (2,)

        # Test allocation-free interpolation with StaticArrays
        u_s = [convert(SVector{length(first(u))}, i) for i in u]
        A_s = @inferred(
            ConstantInterpolation(
                u_s, t; extrapolation = ExtrapolationType.Extension
            )
        )
        for x in 0.5:0.5:4.5
            @test A(x) == A_s(x)
        end
        @test A_s(0) isa SVector{length(first(u))}
    end

    @testset "Vector of Vectors integral" begin
        u = [[1.0, 2.0], [0.0, 1.0], [1.0, 2.0], [0.0, 1.0]]
        A = ConstantInterpolation(u, t)
        u_scalar = [u_[1] for u_ in u]
        A_scalar = ConstantInterpolation(u_scalar, t)
        @test DataInterpolations.integral(A, t[1], t[end])[1] ≈
            DataInterpolations.integral(A_scalar, t[1], t[end])
        A_cached = ConstantInterpolation(u, t; cache_parameters = true)
        @test DataInterpolations.integral(A_cached, t[1], t[end]) ≈
            DataInterpolations.integral(A, t[1], t[end])
    end

    @testset "Vector of Matrices case" for u in [
            [[1.0 2.0; 1.0 2.0], [0.0 1.0; 0.0 1.0], [1.0 2.0; 1.0 2.0], [0.0 1.0; 0.0 1.0]],
            [["B" "C"; "B" "C"], ["A" "B"; "A" "B"], ["B" "C"; "B" "C"], ["A" "B"; "A" "B"]],
        ]
        A = @inferred(
            ConstantInterpolation(
                u, t, dir = :right; extrapolation = ExtrapolationType.Extension
            )
        )
        @test A(0.5) == u[1]
        @test A(1.0) == u[1]
        @test A(1.5) == u[2]
        @test A(2.0) == u[2]
        @test A(2.5) == u[3]
        @test A(3.0) == u[3]
        @test A(3.5) == u[4]
        @test A(4.0) == u[4]
        @test A(4.5) == u[4]
        test_cached_index(A)
        @test @inferred(output_dim(A)) == 2
        @test @inferred(output_size(A)) == (2, 2)

        A = @inferred(
            ConstantInterpolation(
                u, t; extrapolation = ExtrapolationType.Extension
            )
        ) # dir=:left is default
        @test A(0.5) == u[1]
        @test A(1.0) == u[1]
        @test A(1.5) == u[1]
        @test A(2.0) == u[2]
        @test A(2.5) == u[2]
        @test A(3.0) == u[3]
        @test A(3.5) == u[3]
        @test A(4.0) == u[4]
        @test A(4.5) == u[4]
        test_cached_index(A)
        @test @inferred(output_dim(A)) == 2
        @test @inferred(output_size(A)) == (2, 2)
    end

    # Test extrapolation
    u = [1.0, 2.0, 0.0, 1.0]
    A = @inferred(ConstantInterpolation(u, t; extrapolation = ExtrapolationType.Extension))
    @test A(-1.0) == 1.0
    @test A(11.0) == 1.0
    A = @inferred(ConstantInterpolation(u, t))
    @test_throws DataInterpolations.LeftExtrapolationError A(-1.0)
    @test_throws DataInterpolations.RightExtrapolationError A(11.0)

    # Test extrapolation with infs with regularly spaced t
    u = [1.67e7, 1.6867e7, 1.7034e7, 1.7201e7, 1.7368e7]
    t = [0.0, 0.1, 0.2, 0.3, 0.4]
    A = @inferred(ConstantInterpolation(u, t; extrapolation = ExtrapolationType.Extension))
    @test A(Inf) == last(u)
    @test A(-Inf) == first(u)

    # Test extrapolation of integer output
    itp = @inferred(
        ConstantInterpolation(
            [2], [0.0]; extrapolation = ExtrapolationType.Constant
        )
    )
    @test itp(1.0) === 2
    @test itp(-1.0) === 2

    # Test output type of vector evaluation (issue #388)
    u = [2, 3]
    t = [0.0, 1.0]
    itp = @inferred(ConstantInterpolation(u, t))
    @test @inferred(itp(t)) == itp.(t)
    @test typeof(itp(t)) === typeof(itp.(t)) === Vector{Int}
end

@testset "Smoothed constant Interpolation" begin
    test_interpolation_type(SmoothedConstantInterpolation)
    u = [0.0, 2.0, 1.0, 3.0]
    t = [1.2, 2.5, 5.7, 8.7]
    d_max = 0.5
    A = SmoothedConstantInterpolation(u, t; d_max)
    test_cached_index(A)

    @test DataInterpolations.get_transition_ts(A) == [
        1.2, 1.7, 2.0, 2.5, 3.0, 5.2, 5.7, 6.2, 8.2, 8.7,
    ]
    @test A(1.9) == u[1]
    @test A(3.1) == u[2]
    @test A(2.5) ≈ (u[1] + u[2]) / 2

    u_ = u' .* ones(5) # [u for i in 1:length(t)]
    uv = [u_[:, i] for i in 1:size(u_, 2)]
    # Test Vector{Vector} interpolation
    A = SmoothedConstantInterpolation(uv, t; d_max)
    @test A(1.9) == uv[1]
    @test A(3.1) == uv[2]
    @test A(2.5) ≈ (uv[1] + uv[2]) / 2
    # Test allocation-free interpolation with Vector{StaticArrays.SVector}
    u_s = [convert(SVector{length(uv[1])}, i) for i in uv]
    @test @inferred(
        SmoothedConstantInterpolation(
            u_s, t; d_max
        )
    ) isa SmoothedConstantInterpolation
    A_s = SmoothedConstantInterpolation(u_s, t; d_max)
    for x in (1.9, 3.1, 2.5)
        @test A(x) == A_s(x)
    end
    @test A_s(1.9) isa SVector{length(uv[1])}
    # Test Vector{Matrix} interpolation
    um = [repeat(uv[i], 1, 3) for i in 1:length(t)]
    A = SmoothedConstantInterpolation(um, t; d_max)
    @test A(1.9) == u[1] * ones(5, 3)
    @test A(3.1) == u[2] * ones(5, 3)
    @test A(2.5) ≈ ((u[1] + u[2]) / 2) * ones(5, 3)
    # Too few points throw an informative error
    @test_throws ArgumentError SmoothedConstantInterpolation([1.0], [1.0])
    @test_throws ArgumentError SmoothedConstantInterpolation(rand(2, 1), [1.0])
    @test_throws ArgumentError SmoothedConstantInterpolation([rand(2)], [1.0])
end

@testset "QuadraticSpline Interpolation" begin
    test_interpolation_type(QuadraticSpline)

    u = [0.0, 1.0, 3.0]
    t = [-1.0, 0.0, 1.0]

    A = @inferred(QuadraticSpline(u, t; extrapolation = ExtrapolationType.Extension))

    # Solution
    P₁ = x -> 0.5 * (x + 1) * (x + 2)

    for (_t, _u) in zip(t, u)
        @test A(_t) == _u
    end
    @test A(-2.0) == P₁(-2.0)
    @test A(-0.5) == P₁(-0.5)
    @test A(0.7) == P₁(0.7)
    @test A(2.0) == P₁(2.0)
    test_cached_index(A)
    @test @inferred(output_dim(A)) == 0
    @test @inferred(output_size(A)) == ()

    # Test Vector{Vector} interpolation
    u_ = [0.0, 1.0, 3.0]' .* ones(4)
    u = [u_[:, i] for i in 1:size(u_, 2)]
    A = QuadraticSpline(u, t; extrapolation = ExtrapolationType.Extension)
    @test A(-2.0) == P₁(-2.0) * ones(4)
    @test A(-0.5) == P₁(-0.5) * ones(4)
    @test A(0.7) == P₁(0.7) * ones(4)
    @test A(2.0) == P₁(2.0) * ones(4)
    @test @inferred(output_dim(A)) == 1
    @test @inferred(output_size(A)) == (4,)
    # Test allocation-free interpolation with Vector{StaticArrays.SVector}
    u_s = [convert(SVector{length(u[1])}, i) for i in u]
    A_s = @inferred(QuadraticSpline(u_s, t; extrapolation = ExtrapolationType.Extension))
    for x in (-2.0, -0.5, 0.7, 2.0)
        @test A(x) == A_s(x)
    end
    @test A_s(0.7) isa SVector{length(u[1])}

    # Test Vector{Matrix} interpolation
    u = [repeat(u[i], 1, 3) for i in 1:3]
    A = @inferred(QuadraticSpline(u, t; extrapolation = ExtrapolationType.Extension))
    @test A(-2.0) == P₁(-2.0) * ones(4, 3)
    @test A(-0.5) == P₁(-0.5) * ones(4, 3)
    @test A(0.7) == P₁(0.7) * ones(4, 3)
    @test A(2.0) == P₁(2.0) * ones(4, 3)
    @test @inferred(output_dim(A)) == 2
    @test @inferred(output_size(A)) == (4, 3)

    @testset "Integral on a non-uniform grid" begin
        # A quadratic polynomial is reproduced exactly by the spline
        f = x -> 1 + 2x - 3x^2
        F = x -> x + x^2 - x^3
        t = [0.0, 0.3, 1.0, 1.4, 3.0]
        u = f.(t)
        for cache_parameters in (false, true)
            A = QuadraticSpline(u, t; cache_parameters)
            for (a, b) in ((0.0, 0.3), (0.3, 1.0), (1.4, 3.0), (0.1, 2.5), (0.0, 3.0))
                @test DataInterpolations.integral(A, a, b) ≈ F(b) - F(a)
            end
            @test DataInterpolations.integral(A, 2.0) ≈ F(2.0) - F(0.0)
            A_ext = QuadraticSpline(
                u, t; extrapolation = ExtrapolationType.Extension, cache_parameters
            )
            @test DataInterpolations.integral(A_ext, -0.5, 3.5) ≈ F(3.5) - F(-0.5)
        end
        A = QuadraticSpline([u u .+ 1]', t)
        @test DataInterpolations.integral(A, 0.1, 2.5) ≈ (F(2.5) - F(0.1)) .+ [0.0, 2.4]

        # Small bounds on a wide segment, and a wide extension past a narrow one,
        # stay exact for a constant spline
        for cache_parameters in (false, true)
            A = QuadraticSpline(
                Rational{Int32}[1, 1], Rational{Int32}[0, 60]; cache_parameters
            )
            @test DataInterpolations.integral(A, Rational{Int32}(1, 1000)) == 1 // 1000
            A = QuadraticSpline(
                Float16[1, 1], Float16[0, 1 / 512];
                extrapolation = ExtrapolationType.Extension, cache_parameters
            )
            @test DataInterpolations.integral(A, Float16(1)) === Float16(1)

            A = QuadraticSpline(
                Float16[1, 1], Float16[0, 1 / 1024];
                extrapolation = ExtrapolationType.Extension, cache_parameters
            )
            @test DataInterpolations.integral(A, Float16(0), Float16(100)) === Float16(100)
            @test DataInterpolations.integral(A, Float16(-100), Float16(0)) === Float16(100)
            A = QuadraticSpline(
                Float16[0, 1 / 1024], Float16[0, 1 / 1024];
                extrapolation = ExtrapolationType.Extension, cache_parameters
            )
            @test DataInterpolations.integral(A, Float16(0), Float16(100)) === Float16(5000)
            A = QuadraticSpline(
                Float16[0, 567, 1156], Float16[0, 1, 2];
                extrapolation = ExtrapolationType.Extension, cache_parameters
            )
            @test DataInterpolations.integral(A, -Float16(77.2), Float16(0)) ===
                Float16(367579225 / 12288)
            h = Float16(1 / 128)
            A = QuadraticSpline(Float16[1024, 1528, 5104], Float16[0, h, 2h]; cache_parameters)
            @test DataInterpolations.integral(A, Float16(0), h) === Float16(7.96875)
            @test DataInterpolations.integral(A, h, Float16(0)) === Float16(-7.96875)

            # Rational integrals stay exact with integer times and narrow intervals
            A = QuadraticSpline([1 // 7, 2 // 7], [0, 1]; cache_parameters)
            @test DataInterpolations.integral(A, 1) === 3 // 14
            # Int64 values keep the summed segment areas in range on 32-bit systems
            A = QuadraticSpline(Rational{Int64}[1, 1], Int32[0, 65537]; cache_parameters)
            @test DataInterpolations.integral(A, Rational{Int32}(1, 32769)) ===
                Rational{Int64}(1, 32769)

            # Large integer times keep the exact interval width
            t0 = 1_700_000_000
            A = QuadraticSpline(Float32[2, 2], [t0, t0 + 65]; cache_parameters)
            @test DataInterpolations.integral(A, t0 + 65) === 130.0f0
            t0 = 1_700_000_000_000_000_000
            A = QuadraticSpline([2.0, 2.0], [t0, t0 + 129]; cache_parameters)
            @test DataInterpolations.integral(A, t0 + 129) === 258.0
            A = QuadraticSpline([1.0, 3.0], [t0, t0 + 1]; cache_parameters)
            @test DataInterpolations.integral(A, t0, t0 + 1) === 2.0
            @test DataInterpolations.integral(A, t0 + 1, t0) === -2.0
            A = QuadraticSpline(
                [0.0, 48.0, 243.0, 432.0],
                Int64[0, 4_000_000_000, 9_000_000_000, 12_000_000_000]; cache_parameters
            )
            @test DataInterpolations.integral(A, 0, 12_000_000_000) ≈ 1.728e12 rtol = 16eps()
            @test DataInterpolations.integral(A, 4_000_000_000, 9_000_000_000) ≈ 6.65e11 rtol = 16eps()
            t0 = Int64(1_700_000_000) // 1
            A = QuadraticSpline([2.0, 2.0], [t0, t0 + 1 // 10_000_000]; cache_parameters)
            @test DataInterpolations.integral(A, t0, t0 + 1 // 10_000_000) ≈ 2.0e-7
            @test DataInterpolations.integral(A, t0 + 1 // 20_000_000) ≈ 1.0e-7
            q = t0 + 1 // 20_000_000
            A = QuadraticSpline([0.0, 1.0], [t0, t0 + 1]; cache_parameters)
            @test ForwardDiff.value(DataInterpolations.integral(A, ForwardDiff.Dual(q, one(q)))) ≈
                1.25e-15
            @test ForwardDiff.derivative(x -> DataInterpolations.integral(A, x), q) ≈ 5.0e-8

            # Mixed signed and unsigned times
            A = QuadraticSpline([1.0, 3.0], [-1, 0]; cache_parameters)
            @test DataInterpolations.integral(A, -1, UInt(0)) === 2.0
            @test DataInterpolations.integral(A, UInt(0), -1) === -2.0
            @test DataInterpolations.integral(A, UInt(0)) === 2.0
            A = QuadraticSpline(
                [1.0, 2.0], UInt64[0, 1]; extrapolation = ExtrapolationType.Extension, cache_parameters
            )
            @test DataInterpolations.integral(A, -1 // 2, 0 // 1) === 0.375
        end
    end

    @testset "AbstractMatrix" begin
        t = 0.1:0.1:1.0
        u2d = [sin.(t) cos.(t)]' |> collect
        A = QuadraticSpline(u2d, t)
        t_test = 0.1:0.05:1.0
        u_test = reduce(hcat, A.(t_test))
        @test isapprox(u_test[1, :], sin.(t_test), atol = 1.0e-3)
        @test isapprox(u_test[2, :], cos.(t_test), atol = 1.0e-3)
        @test @inferred(output_dim(A)) == 1
        @test @inferred(output_size(A)) == (2,)

        A_vec = QuadraticSpline([[sin(t_), cos(t_)] for t_ in t], t)
        @test isapprox(
            DataInterpolations.derivative(A, 0.5), DataInterpolations.derivative(A_vec, 0.5),
            atol = 1.0e-10
        )
        @test isapprox(
            DataInterpolations.integral(A, t[1], t[end]),
            DataInterpolations.integral(A_vec, t[1], t[end]), atol = 1.0e-10
        )
        A_cached = QuadraticSpline(u2d, t; cache_parameters = true)
        @test isapprox(
            DataInterpolations.integral(A_cached, t[1], t[end]),
            DataInterpolations.integral(A, t[1], t[end]), atol = 1.0e-10
        )
    end
    @testset "AbstractArray{T, 3}" begin
        f3d(t) = [
            sin(t) cos(t);
            0.0 cos(2t)
        ]
        t = 0.1:0.1:1.0
        u3d = cat(f3d.(t)..., dims = 3)
        A = QuadraticSpline(u3d, t)
        t_test = 0.1:0.05:1.0
        u_test = reduce(hcat, A.(t_test))
        f_test = reduce(hcat, f3d.(t_test))
        @test isapprox(u_test, f_test, atol = 1.0e-2)
        @test @inferred(output_dim(A)) == 2
        @test @inferred(output_size(A)) == (2, 2)
    end

    # Test extrapolation
    u = [0.0, 1.0, 3.0]
    t = [-1.0, 0.0, 1.0]
    A = @inferred(QuadraticSpline(u, t; extrapolation = ExtrapolationType.Extension))
    @test A(-2.0) == 0.0
    @test A(2.0) == 6.0
    A = @inferred(QuadraticSpline(u, t))
    @test_throws DataInterpolations.LeftExtrapolationError A(-2.0)
    @test_throws DataInterpolations.RightExtrapolationError A(2.0)

    # Two data points degenerate to the linear interpolant
    u = [1.0, 3.0]
    t = [0.0, 1.0]
    A = @inferred(QuadraticSpline(u, t))
    @test A(0.0) == 1.0
    @test A(1.0) == 3.0
    @test A(0.25) == 1.5
    @test DataInterpolations.derivative(A, 0.5) == 2.0
    @test DataInterpolations.integral(A, 0.0, 1.0) == 2.0
    A = QuadraticSpline(u, t; cache_parameters = true)
    @test A(0.25) == 1.5
    A = QuadraticSpline([[1.0, 2.0], [3.0, 6.0]], t)
    @test A(0.5) == [2.0, 4.0]

    # Rational data with t[1] == 0; u = (t + 1)^2 is reproduced exactly
    u = [1 // 1, 4 // 1, 9 // 1]
    t = [0 // 1, 1 // 1, 2 // 1]
    A = QuadraticSpline(u, t)
    @test A(1 // 2) == 9 // 4
    @test A(3 // 2) == 25 // 4

    # Duplicate time points throw an informative error
    @test_throws ArgumentError QuadraticSpline(
        [1.0, 2.0, 3.0, 4.0, 5.0], [0.0, 1.0, 1.0, 2.0, 3.0]
    )
    @test_throws ArgumentError QuadraticSpline([1.0, 2.0, 3.0], [0.0, 0.0, 1.0])
    # Too few points throw an informative error
    @test_throws ArgumentError QuadraticSpline([1.0], [1.0])
    @test_throws ArgumentError QuadraticSpline(rand(2, 1), [1.0])
    @test_throws ArgumentError QuadraticSpline([rand(2)], [1.0])

    # Float32 data must preserve Float32 in knots and evaluation
    t32 = Float32[0, 1, 2, 3, 4]
    u32 = Float32[0, 1, 4, 9, 16]
    A32 = QuadraticSpline(u32, t32)
    @test eltype(A32.k) === Float32
    @test typeof(A32(1.5f0)) === Float32
    @test typeof(DataInterpolations.derivative(A32, 1.5f0)) === Float32
    @test typeof(DataInterpolations.integral(A32, 0.5f0, 2.5f0)) === Float32

    # Large-n: quadratic data is reproduced; cached/uncached agree
    rng = StableRNG(42)
    n = 10_000
    t_big = collect(range(0.0, 1.0; length = n))
    u_big = @. (t_big + 1)^2
    A_big = QuadraticSpline(u_big, t_big)
    A_cached = QuadraticSpline(u_big, t_big; cache_parameters = true)
    ts = rand(rng, 500)
    @test maximum(abs.(A_big.(ts) .- (ts .+ 1) .^ 2)) <= 1.0e-12
    @test A_big.(ts) == A_cached.(ts)
    @test DataInterpolations.derivative.(Ref(A_big), ts) ==
        DataInterpolations.derivative.(Ref(A_cached), ts)
    t1s = rand(rng, 100) .* 0.5
    t2s = t1s .+ 0.5 .* rand(rng, 100)
    @test maximum(
        abs.(
            DataInterpolations.integral.(Ref(A_big), t1s, t2s) .-
                DataInterpolations.integral.(Ref(A_cached), t1s, t2s)
        )
    ) <= 1.0e-12
    # Package-level locator coverage: evaluate at data knots (exact) and at the
    # segment midpoints that `quadratic_spline_parameters` looks up. Boundary
    # knots in `A.k` have multiplicity 3; those sites must still hit `u`.
    @test A_big.(t_big) == u_big
    @test count(==(t_big[1]), A_big.k) == 3
    @test count(==(t_big[end]), A_big.k) == 3
    t_mid = @. (t_big[1:(end - 1)] + t_big[2:end]) / 2
    @test maximum(abs.(A_big.(t_mid) .- (t_mid .+ 1) .^ 2)) <= 1.0e-12
    @test A_cached.(t_mid) == A_big.(t_mid)
end

@testset "CubicSpline Interpolation" begin
    test_interpolation_type(CubicSpline)

    u = [0.0, 1.0, 3.0]
    t = [-1.0, 0.0, 1.0]

    A = @inferred(CubicSpline(u, t; extrapolation = ExtrapolationType.Extension))
    test_cached_index(A)

    # Solution
    P₁ = x -> 1 + 1.5x + 0.75 * x^2 + 0.25 * x^3 # for x ∈ [-1.0, 0.0]
    P₂ = x -> 1 + 1.5x + 0.75 * x^2 - 0.25 * x^3 # for x ∈ [0.0, 1.0]

    for (_t, _u) in zip(t, u)
        @test A(_t) == _u
    end
    for x in (-1.5, -0.5, -0.7)
        @test A(x) ≈ P₁(x)
    end
    for x in (0.3, 0.5, 1.5)
        @test A(x) ≈ P₂(x)
    end
    @test @inferred(output_dim(A)) == 0
    @test @inferred(output_size(A)) == ()

    u_ = [0.0, 1.0, 3.0]' .* ones(4)
    u = [u_[:, i] for i in 1:size(u_, 2)]
    # Test Vector{Vector} interpolation
    @test @inferred(CubicSpline(u, t; extrapolation = ExtrapolationType.Extension)) isa
        CubicSpline
    A = CubicSpline(u, t; extrapolation = ExtrapolationType.Extension)
    for x in (-1.5, -0.5, -0.7)
        @test A(x) ≈ P₁(x) * ones(4)
    end
    for x in (0.3, 0.5, 1.5)
        @test A(x) ≈ P₂(x) * ones(4)
    end
    @test @inferred(output_dim(A)) == 1
    @test @inferred(output_size(A)) == (4,)
    # Test allocation-free interpolation with StaticArrays
    u_s = [convert(SVector{length(first(u))}, i) for i in u]
    @test_broken @inferred(
        CubicSpline(
            u_s, t; extrapolation = ExtrapolationType.Extension
        )
    ) isa CubicSpline
    A_s = CubicSpline(u_s, t; extrapolation = ExtrapolationType.Extension)
    for x in (-1.5, -0.5, -0.7)
        @test A(x) == A_s(x)
    end
    @test A_s(0) isa SVector{length(first(u))}

    # Test Vector{Matrix} interpolation
    u = [repeat(u[i], 1, 3) for i in 1:3]
    @test @inferred(
        CubicSpline(
            u, t; extrapolation = ExtrapolationType.Extension
        )
    ) isa CubicSpline
    A = CubicSpline(u, t; extrapolation = ExtrapolationType.Extension)
    for x in (-1.5, -0.5, -0.7)
        @test A(x) ≈ P₁(x) * ones(4, 3)
    end
    for x in (0.3, 0.5, 1.5)
        @test A(x) ≈ P₂(x) * ones(4, 3)
    end
    @test @inferred(output_dim(A)) == 2
    @test @inferred(output_size(A)) == (4, 3)

    # Test extrapolation
    u = [0.0, 1.0, 3.0]
    t = [-1.0, 0.0, 1.0]
    A = @inferred(CubicSpline(u, t; extrapolation = ExtrapolationType.Extension))
    @test A(-2.0) ≈ -1.0
    @test A(2.0) ≈ 5.0
    A = @inferred(CubicSpline(u, t))
    @test_throws DataInterpolations.LeftExtrapolationError A(-2.0)
    @test_throws DataInterpolations.RightExtrapolationError A(2.0)

    # Duplicate time points throw an informative error (#475)
    @test_throws ArgumentError CubicSpline([1.0, 2.0, 3.0], [1.0, 1.0, 2.0])
    @test_throws ArgumentError CubicSpline(
        [1.0, 2.0, 3.0, 4.0, 5.0], [0.0, 1.0, 1.0, 2.0, 3.0]
    )
    @test_throws ArgumentError CubicSpline(rand(2, 3), [1.0, 1.0, 2.0])
    @test_throws ArgumentError CubicSpline([rand(2) for _ in 1:3], [1.0, 1.0, 2.0])
    # Too few points throw an informative error
    @test_throws ArgumentError CubicSpline([1.0, 2.0], [1.0, 2.0])
    @test_throws ArgumentError CubicSpline(rand(2, 2), [1.0, 2.0])
    @test_throws ArgumentError CubicSpline([rand(2), rand(2)], [1.0, 2.0])

    @testset "AbstractMatrix" begin
        t = 0.1:0.1:1.0
        u = [sin.(t) cos.(t)]' |> collect
        @test_broken @inferred(CubicSpline(u, t)) isa CubicSpline
        c = CubicSpline(u, t)
        t_test = 0.1:0.05:1.0
        u_test = reduce(hcat, c.(t_test))
        @test isapprox(u_test[1, :], sin.(t_test), atol = 1.0e-3)
        @test isapprox(u_test[2, :], cos.(t_test), atol = 1.0e-3)
    end
    @testset "AbstractArray{T, 3}" begin
        f3d(t) = [
            sin(t) cos(t);
            0.0 cos(2t)
        ]
        t = 0.1:0.1:1.0
        u3d = f3d.(t)
        @test @inferred(CubicSpline(u3d, t)) isa CubicSpline
        c = CubicSpline(u3d, t)
        t_test = 0.1:0.05:1.0
        u_test = reduce(hcat, c.(t_test))
        f_test = reduce(hcat, f3d.(t_test))
        @test isapprox(u_test, f_test, atol = 1.0e-2)
    end

    @testset "Sorted-batch evaluator" begin
        u_b = [0.0, 2.0, 1.0, 3.0, 2.0, 6.0, 5.5, 5.5, 2.7, 5.1, 3.0]
        t_b = collect(0.0:10.0)

        for el in (
                    ExtrapolationType.Constant,
                    ExtrapolationType.Linear,
                    ExtrapolationType.Extension,
                ),
                er in (
                    ExtrapolationType.Constant,
                    ExtrapolationType.Linear,
                    ExtrapolationType.Extension,
                )

            A_b = CubicSpline(
                u_b, t_b; extrapolation_left = el, extrapolation_right = er
            )
            tt = collect(-2.0:0.4:12.0)
            out = similar(tt)
            A_b(out, tt)
            for k in eachindex(tt)
                @test out[k] ≈ A_b(tt[k])
            end
        end

        for ext in (ExtrapolationType.Periodic, ExtrapolationType.Reflective)
            A_b = CubicSpline(u_b, t_b; extrapolation = ext)
            tt = collect(-3.0:0.5:13.0)
            out = similar(tt)
            A_b(out, tt)
            for k in eachindex(tt)
                @test out[k] ≈ A_b(tt[k])
            end
        end

        A_none = CubicSpline(u_b, t_b)
        @test_throws DataInterpolations.LeftExtrapolationError A_none(
            similar([-1.0, 5.0]), [-1.0, 5.0]
        )
        @test_throws DataInterpolations.RightExtrapolationError A_none(
            similar([5.0, 11.0]), [5.0, 11.0]
        )

        # cache_parameters=true also works
        A_cache = CubicSpline(
            u_b, t_b; extrapolation = ExtrapolationType.Extension, cache_parameters = true
        )
        tt = collect(-2.0:0.4:12.0)
        out = similar(tt)
        A_cache(out, tt)
        for k in eachindex(tt)
            @test out[k] ≈ A_cache(tt[k])
        end

        # Sparse n >> m
        rng = StableRNG(2)
        n, m = 4096, 4
        t_big = sort!(rand(rng, n) .* 10.0)
        u_big = rand(rng, n)
        tt_sparse = sort!(rand(rng, m) .* 10.0)
        A_big = CubicSpline(
            u_big, t_big; extrapolation = ExtrapolationType.Constant
        )
        out_sparse = similar(tt_sparse)
        A_big(out_sparse, tt_sparse)
        for k in eachindex(tt_sparse)
            @test out_sparse[k] ≈ A_big(tt_sparse[k])
        end

        @test_throws DimensionMismatch CubicSpline(u_b, t_b)(zeros(3), [1.0, 2.0])
    end
end

@testset "BSplines" begin

    # BSpline Interpolation and Approximation
    @testset "BSplineInterpolation" begin
        t = [0, 62.25, 109.66, 162.66, 205.8, 252.3]
        u = [14.7, 11.51, 10.41, 14.95, 12.24, 11.22]
        test_interpolation_type(BSplineInterpolation)
        A = @inferred(BSplineInterpolation(u, t, 2, :Uniform))

        @test [A(25.0), A(80.0)] == [14.411908462307684, 9.99346697254525]
        @test [A(190.0), A(225.0)] == [13.56561617594697, 11.297503333875742]
        @test [A(t[1]), A(t[end])] == [u[1], u[end]]
        test_cached_index(A)
        @test @inferred(output_dim(A)) == 0
        @test @inferred(output_size(A)) == ()

        # Test extrapolation
        A = @inferred(
            BSplineInterpolation(
                u, t, 2, :Uniform; extrapolation = ExtrapolationType.Constant
            )
        )
        @test A(-1.0) == u[1]
        @test A(300.0) == u[end]
        A = @inferred(BSplineInterpolation(u, t, 2, :Uniform))
        @test_throws DataInterpolations.LeftExtrapolationError A(-1.0)
        @test_throws DataInterpolations.RightExtrapolationError A(300.0)

        A = @inferred(BSplineInterpolation(u, t, 2, :Average))

        @test [A(25.0), A(80.0)] ≈ [13.364285794535945, 10.683641750973738]
        @test [A(190.0), A(225.0)] ≈ [13.438136405352909, 11.365386175733823]
        @test [A(t[1]), A(t[end])] ≈ [u[1], u[end]]

        @test_throws ArgumentError("BSplineInterpolation needs at least d + 1, i.e. 4 points.") BSplineInterpolation(
            u[1:3], t[1:3], 3, :Uniform
        )
        @test_throws ArgumentError("BSplineInterpolation needs at least d + 1, i.e. 5 points.") BSplineInterpolation(
            u[1:4], t[1:4], 4, :Average
        )
        @test_nowarn BSplineInterpolation(u[1:3], t[1:3], 2, :Uniform)

        # Test extrapolation
        A = @inferred(
            BSplineInterpolation(
                u, t, 2, :Average; extrapolation = ExtrapolationType.Constant
            )
        )
        @test A(-1.0) == u[1]
        @test A(300.0) == u[end]
        A = @inferred(BSplineInterpolation(u, t, 2, :Average))
        @test_throws DataInterpolations.LeftExtrapolationError A(-1.0)
        @test_throws DataInterpolations.RightExtrapolationError A(300.0)

        @testset "AbstractMatrix" begin
            t = 0.1:0.1:1.0
            u2d = [sin.(t) cos.(t)]' |> collect
            A = @inferred(BSplineInterpolation(u2d, t, 2, :Uniform))
            t_test = 0.1:0.05:1.0
            u_test = reduce(hcat, A.(t_test))
            @test isapprox(u_test[1, :], sin.(t_test), atol = 1.0e-3)
            @test isapprox(u_test[2, :], cos.(t_test), atol = 1.0e-3)
            @test @inferred(output_dim(A)) == 1
            @test @inferred(output_size(A)) == (2,)

            A = @inferred(BSplineInterpolation(u2d, t, 2, :Average))
            u_test = reduce(hcat, A.(t_test))
            @test isapprox(u_test[1, :], sin.(t_test), atol = 1.0e-3)
            @test isapprox(u_test[2, :], cos.(t_test), atol = 1.0e-3)
            @test @inferred(output_dim(A)) == 1
            @test @inferred(output_size(A)) == (2,)
        end
        @testset "Vector{Vector}" begin
            t = 0.1:0.1:1.0
            u_vec = [[sin(t_), cos(t_)] for t_ in t]
            A = @inferred(BSplineInterpolation(u_vec, t, 2, :Uniform))
            t_test = 0.1:0.05:1.0
            u_test = reduce(hcat, A.(t_test))
            @test isapprox(u_test[1, :], sin.(t_test), atol = 1.0e-3)
            @test isapprox(u_test[2, :], cos.(t_test), atol = 1.0e-3)

            A = @inferred(BSplineInterpolation(u_vec, t, 2, :Average))
            u_test = reduce(hcat, A.(t_test))
            @test isapprox(u_test[1, :], sin.(t_test), atol = 1.0e-3)
            @test isapprox(u_test[2, :], cos.(t_test), atol = 1.0e-3)
        end
        @testset "AbstractArray{T, 3}" begin
            f3d(t) = [
                sin(t) cos(t);
                0.0 cos(2t)
            ]
            t = 0.1:0.1:1.0
            u3d = cat(f3d.(t)..., dims = 3)
            A = @inferred(BSplineInterpolation(u3d, t, 2, :Uniform))
            t_test = 0.1:0.05:1.0
            u_test = reduce(hcat, A.(t_test))
            f_test = reduce(hcat, f3d.(t_test))
            @test isapprox(u_test, f_test, atol = 1.0e-2)
            @test @inferred(output_dim(A)) == 2
            @test @inferred(output_size(A)) == (2, 2)

            A = @inferred(BSplineInterpolation(u3d, t, 2, :Average))
            t_test = 0.1:0.05:1.0
            u_test = reduce(hcat, A.(t_test))
            @test isapprox(u_test, f_test, atol = 1.0e-2)
            @test @inferred(output_dim(A)) == 2
            @test @inferred(output_size(A)) == (2, 2)
        end
    end

    # `:Uniform` knots space the interior knots by `1/(n - d)` against a data site
    # spacing of `1/(n - 1)`, so the collocation system becomes exponentially
    # ill-conditioned in `n` for degree 3 and up. The fit still passes through the data,
    # so the only signal the caller gets is the warning (#567).
    @testset "Ill-conditioned collocation systems are reported" begin
        f(x) = sin(x)
        build(n, d, knotVecType) = BSplineInterpolation(
            f.(range(0, 2π, length = n)), collect(range(0, 2π, length = n)),
            d, knotVecType
        )

        @test_logs (:warn, r"ill-conditioned") match_mode = :any build(160, 3, :Uniform)
        @test_logs (:warn, r"ill-conditioned") match_mode = :any build(320, 3, :Uniform)
        @test_logs (:warn, r"ill-conditioned") match_mode = :any build(80, 5, :Uniform)
        # The message has to point somewhere useful.
        @test_logs (:warn, r"knotVecType = :Average") match_mode = :any build(160, 3, :Uniform)

        # `:Average` knots are well conditioned at any degree or size, and small
        # problems with `:Uniform` knots are still fine, so neither may warn.
        @test_nowarn build(160, 3, :Average)
        @test_nowarn build(640, 5, :Average)
        @test_nowarn build(20, 3, :Uniform)
        @test_nowarn build(6, 3, :Uniform)
        # Degrees 1 and 2 never drift past half a knot span, so they stay sound.
        @test_nowarn build(320, 1, :Uniform)
        @test_nowarn build(320, 2, :Uniform)

        # Whether the factorization hits an exact zero pivot at large `n` is
        # BLAS-dependent, so drive the singular branch with duplicate data sites, which
        # give the collocation matrix two identical rows.
        u_dup = [1.0, 2.0, 2.0, 3.0, 5.0, 8.0]
        t_dup = [0.0, 1.0, 1.0, 2.0, 3.0, 4.0]
        @test_throws "numerically singular" BSplineInterpolation(u_dup, t_dup, 2, :Average)
        # Degree 2 is not a knot-vector problem, so it must not be blamed on one.
        err = try
            BSplineInterpolation(u_dup, t_dup, 2, :Uniform)
        catch e
            sprint(showerror, e)
        end
        @test !occursin("knotVecType = :Average", err)

        # `:Average` knots keep the interpolant convergent at the requested order over
        # the range where `:Uniform` diverges, which is the property being protected.
        xq = range(0, 2π, length = 2001)
        maxerr(A) = maximum(abs(A(x) - f(x)) for x in xq)
        errs = map((160, 320)) do n
            maxerr(build(n, 3, :Average))
        end
        @test log2(errs[1] / errs[2]) > 3.5
        @test errs[2] < 1.0e-9
    end

    @testset "BSplineApprox" begin
        test_interpolation_type(BSplineApprox)
        t = [0, 62.25, 109.66, 162.66, 205.8, 252.3]
        u = [14.7, 11.51, 10.41, 14.95, 12.24, 11.22]
        A = BSplineApprox(u, t, 2, 4, :Uniform)

        @test [A(25.0), A(80.0)] ≈ [12.653438633006644, 10.829963801404205]
        @test [A(190.0), A(225.0)] ≈ [13.688412211160633, 12.785204994978452]
        @test [A(t[1]), A(t[end])] ≈ [u[1], u[end]]
        test_cached_index(A)

        @test_throws ArgumentError("BSplineApprox needs at least d + 1, i.e. 3 control points.") BSplineApprox(
            u, t, 2, 2, :Uniform
        )
        @test_throws ArgumentError("BSplineApprox needs at least d + 1, i.e. 4 control points.") BSplineApprox(
            u, t, 3, 3, :Average
        )
        @test_nowarn BSplineApprox(u, t, 2, 3, :Uniform)

        # Test extrapolation
        A = BSplineApprox(
            u, t, 2, 4, :Uniform; extrapolation = ExtrapolationType.Constant
        )
        @test A(-1.0) == u[1]
        @test A(300.0) == u[end]
        A = BSplineApprox(u, t, 2, 4, :Uniform)
        @test_throws DataInterpolations.LeftExtrapolationError A(-1.0)
        @test_throws DataInterpolations.RightExtrapolationError A(300.0)

        @testset "AbstractMatrix" begin
            t = 0.1:0.1:1.0
            u2d = [sin.(t) cos.(t)]' |> collect
            A = BSplineApprox(u2d, t, 2, 5, :Uniform)
            t_test = 0.1:0.05:1.0
            u_test = reduce(hcat, A.(t_test))
            @test isapprox(u_test[1, :], sin.(t_test), atol = 1.0e-3)
            @test isapprox(u_test[2, :], cos.(t_test), atol = 1.0e-3)

            A = BSplineApprox(u2d, t, 2, 5, :Average)
            u_test = reduce(hcat, A.(t_test))
            @test isapprox(u_test[1, :], sin.(t_test), atol = 1.0e-2)
            @test isapprox(u_test[2, :], cos.(t_test), atol = 1.0e-2)
        end
        @testset "Vector{Vector}" begin
            t = 0.1:0.1:1.0
            u_vec = [[sin(t_), cos(t_)] for t_ in t]
            A = BSplineApprox(u_vec, t, 2, 5, :Uniform)
            t_test = 0.1:0.05:1.0
            u_test = reduce(hcat, A.(t_test))
            @test isapprox(u_test[1, :], sin.(t_test), atol = 1.0e-3)
            @test isapprox(u_test[2, :], cos.(t_test), atol = 1.0e-3)

            A = BSplineApprox(u_vec, t, 2, 5, :Average)
            u_test = reduce(hcat, A.(t_test))
            @test isapprox(u_test[1, :], sin.(t_test), atol = 1.0e-2)
            @test isapprox(u_test[2, :], cos.(t_test), atol = 1.0e-2)
        end
        @testset "AbstractArray{T, 3}" begin
            f3d(t) = [
                sin(t) cos(t);
                0.0 cos(2t)
            ]
            t = 0.1:0.1:1.0
            u3d = cat(f3d.(t)..., dims = 3)
            A = BSplineApprox(u3d, t, 2, 6, :Uniform)
            t_test = 0.1:0.05:1.0
            u_test = reduce(hcat, A.(t_test))
            f_test = reduce(hcat, f3d.(t_test))
            @test isapprox(u_test, f_test, atol = 1.0e-2)

            A = BSplineApprox(u3d, t, 2, 7, :Average)
            t_test = 0.1:0.05:1.0
            u_test = reduce(hcat, A.(t_test))
            @test isapprox(u_test, f_test, atol = 1.0e-2)
        end

        @testset "Vector-valued least squares" begin
            t = collect(0.0:(1 / 256):1.0)
            left(x) = max(1 - 2x, 0)
            right(x) = max(2x - 1, 0)
            middle(x) = 1 - left(x) - right(x)
            basis = middle.(t)
            norm_squared = sum(abs2, basis)
            x = 3 / 8

            for T in (Float64, Float32)
                u = T[sin(i * t_j) + cos((i + 1) * t_j) for i in 1:4, t_j in t]
                # With one free coefficient, each output is a scalar projection
                # of the residual onto the middle hat function.
                expected = map(axes(u, 1)) do i
                    terms = (
                        basis[j] * T(u[i, j] - left(t[j]) * u[i, 1] - right(t[j]) * u[i, end])
                            for j in 2:(length(t) - 1)
                    )
                    rhs = T(foldl(+, terms; init = 0.0))
                    T(rhs / norm_squared)
                end
                predicted = left(x) .* u[:, 1] .+ middle(x) .* expected .+ right(x) .* u[:, end]

                for data in (u, map(collect, eachcol(u)), reshape(u, 2, 2, :))
                    A = BSplineApprox(data, t, 1, 3, :Uniform)
                    coeffs = A.c isa AbstractVector ? stack(A.c) : reshape(A.c, 4, :)
                    if T === Float32
                        @test coeffs[:, 2] == expected
                    else
                        @test coeffs[:, 2] ≈ expected rtol = 2eps(T)
                    end
                    @test vec(A(x)) ≈ predicted rtol = 8eps(T)

                    A = BSplineApprox(data, t, 1, 2, :Uniform)
                    @test vec(A(0.5)) == (Float64.(u[:, 1]) .+ u[:, end]) ./ 2
                    @test_throws ArgumentError BSplineApprox(data, t, 1, 1, :Uniform)
                end
            end
        end
    end
end

@testset "Cubic Hermite Spline" begin
    test_interpolation_type(CubicHermiteSpline)

    du = [-0.047, -0.058, 0.054, 0.012, -0.068, 0.0]
    u = [14.7, 11.51, 10.41, 14.95, 12.24, 11.22]
    t = [0.0, 62.25, 109.66, 162.66, 205.8, 252.3]
    A = @inferred(CubicHermiteSpline(du, u, t; extrapolation = ExtrapolationType.Extension))
    @test A.(t) ≈ u
    @test A(100.0) ≈ 10.10677 rtol = 1.0e-5
    @test A(300.0) ≈ 9.901542 rtol = 1.0e-5
    @test @inferred(output_dim(A)) == 0
    @test @inferred(output_size(A)) == ()
    test_cached_index(A)
    push!(u, 1.0)
    @test_throws AssertionError CubicHermiteSpline(du, u, t)

    deleteat!(u, lastindex(u))
    @testset "Vector of Vectors case" begin
        u2 = [[u[i], u[i] + 1] for i in eachindex(u)]
        du2 = [[du[i], du[i]] for i in eachindex(du)]
        A2 = CubicHermiteSpline(du2, u2, t; extrapolation = ExtrapolationType.Extension)
        @test u2 ≈ A2.(t)
        @test A2(100.0) ≈ repeat([10.10677], 2) + [0, 1] rtol = 1.0e-5
        @test A2(300.0) ≈ repeat([9.901542], 2) + [0, 1] rtol = 1.0e-5
        # Test allocation-free interpolation with Vector{StaticArrays.SVector}
        u2_s = [convert(SVector{length(u2[1])}, i) for i in u2]
        du2_s = [convert(SVector{length(du2[1])}, i) for i in du2]
        A2_s = @inferred(CubicHermiteSpline(du2_s, u2_s, t; extrapolation = ExtrapolationType.Extension))
        @test A2_s(100.0) == A2(100.0)
        @test A2_s(300.0) == A2(300.0)
        @test A2_s(0.7) isa SVector{length(u2[1])}
    end
    @testset "Vector of Matrices case" begin
        u3 = [[u[i] u[i] + 1] for i in eachindex(u)]
        du3 = [[du[i] du[i]] for i in eachindex(du)]
        @test length(u3) == length(du3)
        A3 = CubicHermiteSpline(du3, u3, t)
        @test u3 ≈ A3.(t)
    end
    @testset "AbstractMatrix" begin
        u2d = [u u .+ 1]'
        du2d = [du du]'
        A = CubicHermiteSpline(du2d, u2d, t)
        @test reduce(hcat, A.(t)) ≈ u2d
        A_vec = CubicHermiteSpline(
            [[du[i], du[i]] for i in eachindex(du)],
            [[u[i], u[i] + 1] for i in eachindex(u)], t
        )
        @test isapprox(
            DataInterpolations.derivative(A, 100.0),
            DataInterpolations.derivative(A_vec, 100.0), atol = 1.0e-10
        )
        @test isapprox(
            DataInterpolations.integral(A, t[1], t[end]),
            DataInterpolations.integral(A_vec, t[1], t[end]), atol = 1.0e-10
        )
        A_cached = CubicHermiteSpline(du2d, u2d, t; cache_parameters = true)
        @test isapprox(
            DataInterpolations.integral(A_cached, t[1], t[end]),
            DataInterpolations.integral(A, t[1], t[end]), atol = 1.0e-10
        )
    end

    # Duplicate time points throw an informative error instead of silently
    # producing NaN through `integral` (and sometimes through evaluation at
    # a duplicated node) (#475)
    @test_throws ArgumentError CubicHermiteSpline(
        [0.5, 0.5, 0.5, 0.5, 0.5], [1.0, 2.0, 3.0, 4.0, 5.0], [0.0, 1.0, 1.0, 2.0, 3.0]
    )
    @test_throws ArgumentError CubicHermiteSpline(
        rand(2, 5), rand(2, 5), [0.0, 1.0, 1.0, 2.0, 3.0]
    )
    @test_throws ArgumentError CubicHermiteSpline(
        [rand(2) for _ in 1:5], [rand(2) for _ in 1:5], [0.0, 1.0, 1.0, 2.0, 3.0]
    )
    # Too few points throw an informative error
    @test_throws ArgumentError CubicHermiteSpline([1.0], [1.0], [1.0])
    @test_throws ArgumentError CubicHermiteSpline(rand(2, 1), rand(2, 1), [1.0])
    @test_throws ArgumentError CubicHermiteSpline([rand(2)], [rand(2)], [1.0])
end

@testset "PCHIPInterpolation" begin
    u = [14.7, 11.51, 10.41, 14.95, 12.24, 11.22]
    t = [0.0, 62.25, 109.66, 162.66, 205.8, 250.0]
    A = @inferred(PCHIPInterpolation(u, t))
    @test A isa CubicHermiteSpline
    ts = 0.0:0.1:250.0
    us = A(ts)
    @test all(minimum(u) .<= us)
    @test all(maximum(u) .>= us)
    @test all(A.du[3:4] .== 0.0)
    @test @inferred(output_dim(A)) == 0
    @test @inferred(output_size(A)) == ()

    # Duplicate time points throw an informative error (#475)
    @test_throws ArgumentError PCHIPInterpolation(
        [1.0, 2.0, 3.0, 4.0, 5.0], [0.0, 1.0, 1.0, 2.0, 3.0]
    )
    # Too few points throw an informative error
    @test_throws ArgumentError PCHIPInterpolation([1.0, 1.0], [1.0, 2.0])
    @test_throws ArgumentError PCHIPInterpolation([1.0], [1.0])
    @test_throws ArgumentError PCHIPInterpolation(rand(2, 2), [1.0, 2.0])
    @test_throws ArgumentError PCHIPInterpolation([rand(2), rand(2)], [1.0, 2.0])

    @testset "AbstractMatrix" begin
        t = 0.1:0.1:1.0
        u2d = [sin.(t) cos.(t)]' |> collect
        A = PCHIPInterpolation(u2d, t)
        t_test = 0.1:0.05:1.0
        u_test = reduce(hcat, A.(t_test))
        @test isapprox(u_test[1, :], sin.(t_test), atol = 1.0e-3)
        @test isapprox(u_test[2, :], cos.(t_test), atol = 1.0e-3)
        @test output_dim(A) == 1
        @test output_size(A) == (2,)
    end
    @testset "Vector{Vector}" begin
        t = 0.1:0.1:1.0
        u_vec = [[sin(t_), cos(t_)] for t_ in t]
        A = PCHIPInterpolation(u_vec, t)
        t_test = 0.1:0.05:1.0
        u_test = reduce(hcat, A.(t_test))
        @test isapprox(u_test[1, :], sin.(t_test), atol = 1.0e-3)
        @test isapprox(u_test[2, :], cos.(t_test), atol = 1.0e-3)
        @test output_dim(A) == 1
        @test output_size(A) == (2,)
    end
end

@testset "MonotonicMakimaInterpolation" begin
    # `true` if `v` is non-decreasing up to floating-point rounding of the cubic evaluation
    nondecreasing(v) = all(diff(v) .>= -8 * eps(maximum(abs, v)))

    @testset "Monotone data gives a monotone interpolant" begin
        rng = StableRNG(13)
        for _ in 1:5
            n = rand(rng, 4:12)
            t = cumsum(rand(rng, n))
            u = cumsum(rand(rng, n) .^ 3)
            tt = range(t[1], t[end]; length = 1001)
            @test nondecreasing(MonotonicMakimaInterpolation(u, t).(tt))
            @test nondecreasing(-MonotonicMakimaInterpolation(-u, t).(tt))
        end
        # Plain makima overshoots on this data, the monotone variant does not
        u = [0.0, 0.05, 1.0, 1.05, 1.1]
        t = [0.0, 1.0, 1.1, 2.1, 3.1]
        tt = range(t[1], t[end]; length = 3001)
        @test !nondecreasing(AkimaInterpolation(u, t; modified = true).(tt))
        @test nondecreasing(MonotonicMakimaInterpolation(u, t).(tt))
    end

    @testset "Equal to makima where the limiter is inactive" begin
        t = collect(0.1:0.1:1.0)
        u = exp.(t)
        A = @inferred(MonotonicMakimaInterpolation(u, t))
        @test A isa CubicHermiteSpline
        @test A.du == AkimaInterpolation(u, t; modified = true).b
    end

    @testset "Flat segments stay flat" begin
        u = [0.0, 1.0, 1.0, 1.0, 2.0, 3.0, 3.0]
        t = collect(0.0:6.0)
        A = MonotonicMakimaInterpolation(u, t)
        @test all(A.(range(1.0, 3.0; length = 101)) .== 1.0)
        @test all(A.(range(5.0, 6.0; length = 101)) .== 3.0)
        @test nondecreasing(A.(range(0.0, 6.0; length = 601)))
    end

    @testset "Limiter scaling" begin
        # Makima slopes [-3.5, 4.76, ...]: the sign pass zeroes the first one (opposite
        # sign to the secant), the limiter scales the second one to 3 s₁.
        u = [0.0, 0.05, 1.0, 1.05, 1.1]
        t = [0.0, 1.0, 1.1, 2.1, 3.1]
        B = AkimaInterpolation(u, t; modified = true)
        A = MonotonicMakimaInterpolation(u, t)
        @test A.du[1] == 0
        @test A.du[2] ≈ 3 * 0.05
        @test A.du[3:end] == B.b[3:end]

        # A shallow segment between two steep ones: both end slopes are multiplied by
        # r = 3 / max(α, β), so the larger goes to 3s (up to rounding) and the ratio is kept
        u = [0.0, 1.0, 2.0, 2.1, 2.6, 3.1]
        t = collect(0.0:5.0)
        B = AkimaInterpolation(u, t; modified = true)
        A = MonotonicMakimaInterpolation(u, t)
        s = (u[4] - u[3]) / (t[4] - t[3])
        r = 3 / (max(B.b[3], B.b[4]) / s)
        @test r < 1
        @test A.du[3] ≈ r * B.b[3]
        @test A.du[4] ≈ r * B.b[4]
        @test max(A.du[3], A.du[4]) ≈ 3s
        @test A.du[[1, 2, 5, 6]] == B.b[[1, 2, 5, 6]]
    end

    @testset "Promoted array slopes" begin
        u, t = [0, 1, 4, 9], [0.0, 1.0, 2.0, 3.0]
        g = ForwardDiff.gradient(tt -> MonotonicMakimaInterpolation(float.(u), tt)(0.5), t)
        for shape in (x -> reshape(x, 1, :), x -> [[v] for v in x])
            @test only(MonotonicMakimaInterpolation(shape(u), Int.(t))(0.5)) ≈ 0.3125
            @test ForwardDiff.gradient(
                tt -> only(MonotonicMakimaInterpolation(shape(float.(u)), tt)(0.5)), t
            ) ≈ g
        end
    end

    @testset "Unitful slopes" begin
        for u in ([0.0, 1.0, 4.0, 9.0], zeros(4))
            A = MonotonicMakimaInterpolation(u * u"m", [0.0, 1.0, 2.0, 3.0]u"s")
            reference = MonotonicMakimaInterpolation(u, [0.0, 1.0, 2.0, 3.0])(0.5)
            @test A(0.5u"s") ≈ reference * u"m"
        end
    end

    @testset "2-point tables" begin
        A = MonotonicMakimaInterpolation([1.0, 3.0], [0.0, 2.0])
        @test A.du == [1.0, 1.0]
        @test A.(0.0:0.25:2.0) ≈ 1.0 .+ (0.0:0.25:2.0)
        @test MonotonicMakimaInterpolation([1.0, 1.0], [0.0, 2.0]).du == [0.0, 0.0]
    end

    @testset "Extrapolation and caching" begin
        u = [0.0, 0.05, 1.0, 1.05, 1.1]
        t = [0.0, 1.0, 1.1, 2.1, 3.1]
        A = MonotonicMakimaInterpolation(u, t)
        @test_throws DataInterpolations.LeftExtrapolationError A(-1.0)
        A_lin = MonotonicMakimaInterpolation(u, t; extrapolation = ExtrapolationType.Linear)
        @test A_lin(4.0) ≈ u[end] + 0.9 * A.du[end]
        A_cached = MonotonicMakimaInterpolation(u, t; cache_parameters = true)
        tt = range(t[1], t[end]; length = 101)
        @test A_cached.(tt) ≈ A.(tt)
    end
end

@testset "Quintic Hermite Spline" begin
    test_interpolation_type(QuinticHermiteSpline)

    ddu = [0.0, -0.00033, 0.0051, -0.0067, 0.0029, 0.0]
    du = [-0.047, -0.058, 0.054, 0.012, -0.068, 0.0]
    u = [14.7, 11.51, 10.41, 14.95, 12.24, 11.22]
    t = [0.0, 62.25, 109.66, 162.66, 205.8, 252.3]
    A = @inferred(
        QuinticHermiteSpline(
            ddu, du, u, t; extrapolation = ExtrapolationType.Extension
        )
    )
    @test A.(t) ≈ u
    @test A(100.0) ≈ 10.107996 rtol = 1.0e-5
    @test A(300.0) ≈ 11.364162 rtol = 1.0e-5
    test_cached_index(A)
    @test @inferred(output_dim(A)) == 0
    @test @inferred(output_size(A)) == ()
    push!(u, 1.0)
    @test_throws AssertionError QuinticHermiteSpline(ddu, du, u, t)
    @test @inferred(output_dim(A)) == 0
    @test @inferred(output_size(A)) == ()

    deleteat!(u, lastindex(u))
    @testset "Vector of Vectors case" begin
        u2 = [[u[i], u[i] + 1] for i in eachindex(u)]
        du2 = [[du[i], du[i]] for i in eachindex(du)]
        ddu2 = [[ddu[i], ddu[i]] for i in eachindex(ddu)]
        A2 = QuinticHermiteSpline(
            ddu2, du2, u2, t; extrapolation = ExtrapolationType.Extension
        )
        @test u2 ≈ A2.(t)
        @test A2(100.0) ≈ repeat([10.107996], 2) + [0, 1] rtol = 1.0e-5
        @test A2(300.0) ≈ repeat([11.364162], 2) + [0, 1] rtol = 1.0e-5
        # Test allocation-free interpolation with Vector{StaticArrays.SVector}
        u2_s = [convert(SVector{length(u2[1])}, i) for i in u2]
        du2_s = [convert(SVector{length(du2[1])}, i) for i in du2]
        ddu2_s = [convert(SVector{length(du2[1])}, i) for i in ddu2]
        A2_s = @inferred(
            QuinticHermiteSpline(
                ddu2_s, du2_s, u2_s, t; extrapolation = ExtrapolationType.Extension
            )
        )
        @test A2_s(100.0) == A2(100.0)
        @test A2_s(300.0) == A2(300.0)
        @test A2_s(0.7) isa SVector{length(u2[1])}
    end
    @testset "Vector of Matrices case" begin
        u3 = [[u[i] u[i] + 1] for i in eachindex(u)]
        du3 = [[du[i] du[i]] for i in eachindex(du)]
        ddu3 = [[ddu[i] ddu[i]] for i in eachindex(ddu)]
        A3 = QuinticHermiteSpline(ddu3, du3, u3, t)
        @test u3 ≈ A3.(t)
    end
    @testset "AbstractMatrix" begin
        u2d = [u u .+ 1]'
        du2d = [du du]'
        ddu2d = [ddu ddu]'
        A = QuinticHermiteSpline(ddu2d, du2d, u2d, t)
        @test reduce(hcat, A.(t)) ≈ u2d
        A_vec = QuinticHermiteSpline(
            [[ddu[i], ddu[i]] for i in eachindex(ddu)],
            [[du[i], du[i]] for i in eachindex(du)],
            [[u[i], u[i] + 1] for i in eachindex(u)], t
        )
        @test isapprox(
            DataInterpolations.derivative(A, 100.0),
            DataInterpolations.derivative(A_vec, 100.0), atol = 1.0e-10
        )
        @test isapprox(
            DataInterpolations.integral(A, t[1], t[end]),
            DataInterpolations.integral(A_vec, t[1], t[end]), atol = 1.0e-10
        )
        A_cached = QuinticHermiteSpline(ddu2d, du2d, u2d, t; cache_parameters = true)
        @test isapprox(
            DataInterpolations.integral(A_cached, t[1], t[end]),
            DataInterpolations.integral(A, t[1], t[end]), atol = 1.0e-10
        )
    end

    # Duplicate time points throw an informative error instead of silently
    # producing NaN through `integral` (#475)
    @test_throws ArgumentError QuinticHermiteSpline(
        [0.1, 0.1, 0.1, 0.1, 0.1], [0.5, 0.5, 0.5, 0.5, 0.5],
        [1.0, 2.0, 3.0, 4.0, 5.0], [0.0, 1.0, 1.0, 2.0, 3.0]
    )
    @test_throws ArgumentError QuinticHermiteSpline(
        rand(2, 5), rand(2, 5), rand(2, 5), [0.0, 1.0, 1.0, 2.0, 3.0]
    )
    @test_throws ArgumentError QuinticHermiteSpline(
        [rand(2) for _ in 1:5], [rand(2) for _ in 1:5],
        [rand(2) for _ in 1:5], [0.0, 1.0, 1.0, 2.0, 3.0]
    )
    # Too few points throw an informative error
    @test_throws ArgumentError QuinticHermiteSpline([1.0], [1.0], [1.0], [1.0])
    @test_throws ArgumentError QuinticHermiteSpline(
        rand(2, 1), rand(2, 1), rand(2, 1), [1.0]
    )
    @test_throws ArgumentError QuinticHermiteSpline(
        [rand(2)], [rand(2)], [rand(2)], [1.0]
    )
end

@testset "Smooth Arc Length Interpolation" begin
    # Directly from data (assuming line intersections exist)
    u = [0.0 0.0 0.0; 1.0 1.0 1.0]
    d = [0.0 0.0 1.0; inv(sqrt(2)) inv(sqrt(2)) 0.0]
    A = SmoothArcLengthInterpolation(u', d', Val{false}())
    @test isnothing(A.shape_itp)
    @test only(A.Δt_circle_segment) ≈ π / 2
    @test only(A.Δt_line_segment) ≈ sqrt(2) - 1
    @test A.center ≈ [inv(sqrt(2)), inv(sqrt(2)), 0]
    @test only(A.radius) ≈ 1
    @test A.dir_1 ≈ [-inv(sqrt(2)), -inv(sqrt(2)), 0]
    @test A.dir_2 ≈ [0.0, 0.0, 1.0]
    @test only(A.short_side_left)

    # From interpolation object
    u = [0.3 -1.5 3.1; -0.2 0.2 -1.5; 0.0 0.0 0.0]
    A = SmoothArcLengthInterpolation(u'; m = 25)
    L = sum(norm.(diff(A.shape_itp(range(0, A.shape_itp.t[end]; length = 1_000_000)))))
    @test A.t[end] ≈ L rtol = 1.0e-4
    @test all(
        t_ -> A(prevfloat(t_)) ≈ A(nextfloat(t_)), A.t[2:(end - 1)]
    )
    # A single point silently produced a degenerate 1-point object instead of an
    # error, when `interpolation_type` needed fewer points than the arc-length fit
    # itself does (needs at least one segment, independent of `interpolation_type`).
    # Checked independently in every constructor entry point, not just delegated.
    @test_throws ArgumentError SmoothArcLengthInterpolation(
        reshape([1.0, 2.0], 2, 1); interpolation_type = LagrangeInterpolation
    )
    @test_throws ArgumentError SmoothArcLengthInterpolation(
        [[1.0, 2.0]]; interpolation_type = LagrangeInterpolation
    )
    @test_throws ArgumentError SmoothArcLengthInterpolation(
        LagrangeInterpolation([1.0], [1.0])
    )
    @test_throws ArgumentError SmoothArcLengthInterpolation(
        reshape([1.0, 2.0], 2, 1), reshape([1.0, 0.0], 2, 1)
    )
    @test_throws ArgumentError SmoothArcLengthInterpolation(
        [[1.0, 2.0]], [[1.0, 0.0]]
    )
    @test_throws ArgumentError SmoothArcLengthInterpolation(
        reshape([1.0, 2.0], 2, 1), reshape([1.0, 0.0], 2, 1), Val(true)
    )
    @test_throws ArgumentError SmoothArcLengthInterpolation(
        reshape([1.0, 2.0], 2, 1), reshape([1.0, 0.0], 2, 1), Val(false)
    )

    # Explicit duplicate `t` throws an informative error naming
    # `SmoothArcLengthInterpolation`, regardless of `interpolation_type` (some, like
    # `ConstantInterpolation`, don't reject duplicates themselves).
    u_dup = [0.0 1.0 2.0 3.0; 0.0 1.0 0.0 -1.0]
    t_dup = [0.0, 1.0, 1.0, 2.0]
    @test_throws ArgumentError SmoothArcLengthInterpolation(u_dup; t = t_dup)
    @test_throws ArgumentError SmoothArcLengthInterpolation(
        u_dup; t = t_dup, interpolation_type = ConstantInterpolation
    )
end

@testset "Curvefit" begin
    # Curvefit Interpolation
    rng = StableRNG(12345)
    model(x, p) = @. p[1] / (1 + exp(x - p[2]))
    t = range(-10, stop = 10, length = 40)
    u = model(t, [1.0, 2.0]) + 0.01 * randn(rng, length(t))
    p0 = [0.5, 0.5]

    A = Curvefit(u, t, model, p0, LevenbergMarquardt())

    ts = [-7.0, -2.0, 0.0, 2.5, 5.0]
    vs = [
        1.0013468217936277,
        0.9836755196317837,
        0.8833959853995836,
        0.3810348276782708,
        0.048062978598861855,
    ]
    us = A.(ts)
    @test vs ≈ us
    @test @inferred(output_dim(A)) == 0
    @test @inferred(output_size(A)) == ()

    # Test extrapolation
    A = Curvefit(u, t, model, p0, LevenbergMarquardt(); extrapolate = true)
    @test A(15.0) == model(15.0, A.pmin)
    A = Curvefit(u, t, model, p0, LevenbergMarquardt())
    @test_throws DataInterpolations.ExtrapolationError A(15.0)

    # With lb, ub
    A = Curvefit(u, t, model, p0, LevenbergMarquardt(), false, [0.0, 0.0], [1.0, 1.0])
    @test all(0.0 .<= A.pmin .<= 1.0)
end

@testset "Type of vector returned" begin
    # Issue https://github.com/SciML/DataInterpolations.jl/issues/253
    ut1 = Float32[0.1, 0.2, 0.3, 0.4, 0.5]
    ut2 = Float64[0.1, 0.2, 0.3, 0.4, 0.5]
    for u in (ut1, ut2), t in (ut1, ut2)
        interp = @inferred(LinearInterpolation(ut1, ut2))
        for xs in (u, t)
            ys = @inferred(interp(xs))
            @test ys isa Vector{typeof(interp(first(xs)))}
            @test all(y == interp(x) for (x, y) in zip(xs, ys))
        end
    end
end

@testset "Plugging vector timepoints" begin
    # Issue https://github.com/SciML/DataInterpolations.jl/issues/267
    t = Float64[1.0, 2.0, 3.0, 4.0, 5.0]
    x = Float64[1.3, 2.2, 4.1]
    @testset "utype - Vectors" begin
        interp = LinearInterpolation(rand(5), t)
        y = interp(x)
        @test y isa Vector{Float64}
        @test length(y) == 3
    end
    @testset "utype - Vector of Vectors" begin
        interp = LinearInterpolation([rand(2) for _ in 1:5], t)
        y = interp(x)
        @test y isa Vector{Vector{Float64}}
        @test length(y) == 3
        @test all(length(yi) == 2 for yi in y)
    end
    @testset "utype - Matrix" begin
        interp = LinearInterpolation(rand(2, 5), t)
        y = interp(x)
        @test y isa Matrix{Float64}
        @test size(y) == (2, 3)
    end
    @testset "utype - Array" begin
        interp = LinearInterpolation(rand(2, 3, 4, 5), t)
        y = interp(x)
        @test y isa Array{Float64, 4}
        @test size(y) == (2, 3, 4, 3)
    end
end

@testset "OffsetArray batch safety" begin
    t = collect(1.0:10.0)
    u = sin.(t)
    mk = (
        LinearInterpolation = (u, t) -> LinearInterpolation(u, t),
        QuadraticInterpolation = (u, t) -> QuadraticInterpolation(u, t),
        AkimaInterpolation = (u, t) -> AkimaInterpolation(u, t),
        ConstantInterpolation = (u, t) -> ConstantInterpolation(u, t),
        QuadraticSpline = (u, t) -> QuadraticSpline(u, t),
        CubicSpline = (u, t) -> CubicSpline(u, t),
        CubicHermiteSpline = (u, t) -> CubicHermiteSpline(cos.(t), u, t),
        QuinticHermiteSpline = (u, t) -> QuinticHermiteSpline(-u, cos.(t), u, t),
    )
    q_sorted = [1.5, 2.5, 3.5]
    q_unsorted = [3.5, 1.5, 2.5]
    for (name, f) in pairs(mk)
        A = f(u, t)
        @testset "$name" begin
            for q in (q_sorted, q_unsorted)
                ref = A.(q)
                out1 = zeros(3)
                A(out1, OffsetArray(copy(q), 1))
                @test out1 ≈ ref
                out2 = OffsetArray(zeros(3), 1)
                A(out2, q)
                @test collect(out2) ≈ ref
                out3 = OffsetArray(zeros(3), 1)
                A(out3, OffsetArray(copy(q), 1))
                @test collect(out3) ≈ ref

                sentinel = 999.0
                padded = fill(sentinel, length(q) + 2)
                out_view = OffsetArray(view(padded, 2:(length(q) + 1)), -1)
                A(out_view, OffsetArray(copy(q), 1))
                @test collect(out_view) ≈ ref
                @test first(padded) == last(padded) == sentinel
            end
            out = zeros(3)
            A(out, q_sorted)
            @test out ≈ A.(q_sorted)
        end
    end
end

# missing values handling tests
u = [1.0, 4.0, 9.0, 16.0, 25.0, missing, missing]
t = [1.0, 2.0, 3.0, 4.0, missing, 6.0, missing]
A = QuadraticInterpolation(u, t)

@test A(2.0) == 4.0
@test A(1.5) == 2.25
@test A(3.5) == 12.25
@test A(2.5) == 6.25

u = copy(hcat(u, u)')
A = QuadraticInterpolation(u, t)

@test A(2.0) == [4.0, 4.0]
@test A(1.5) == [2.25, 2.25]
@test A(3.5) == [12.25, 12.25]
@test A(2.5) == [6.25, 6.25]

# ForwardDiff compatibility with respect to coefficients

function square(INTERPOLATION_TYPE, c)  # elaborate way to write f(x) = x²
    xs = -4.0:2.0:4.0
    ys = [c^2 + x for x in xs]
    itp = INTERPOLATION_TYPE(ys, xs)
    return itp(0.0)
end

# generate versions of this function with different interpolators
f_quadratic_spline = c -> square(QuadraticSpline, c)
f_cubic_spline = c -> square(CubicSpline, c)

@test ForwardDiff.derivative(f_quadratic_spline, 2.0) ≈ 4.0
@test ForwardDiff.derivative(f_quadratic_spline, 4.0) ≈ 8.0
@test ForwardDiff.derivative(f_cubic_spline, 2.0) ≈ 4.0
@test ForwardDiff.derivative(f_cubic_spline, 4.0) ≈ 8.0

@testset "munge_data" begin
    t0 = [0.1, 0.2, 0.3]
    u0 = ["A", "B", "C"]
    iszero_allocations(u, t) = iszero(@allocated(DataInterpolations.munge_data(u, t)))

    for T in (String, Union{String, Missing}), dims in 1:3

        _u0 = convert(Array{T}, reshape(u0, ntuple(i -> i == dims ? 3 : 1, dims)))

        u, t = @inferred(DataInterpolations.munge_data(_u0, t0))
        @test u isa Array{String, dims}
        @test t isa Vector{Float64}
        if T === String
            @test iszero_allocations(_u0, t0)
            @test u === _u0
            @test t === t
        end
    end
end

@testset "munge_data rejects unsorted t for matrix/N-d u" begin
    # The vector `munge_data` method already rejects unsorted `t`; the matrix and
    # N-d methods silently accepted it and returned wrong values
    # (https://github.com/SciML/DataInterpolations.jl, candidate 5).
    us = [1.0, 2.0, 3.0, 4.0]
    ts = [1.0, 3.0, 2.0, 4.0]
    @test_throws ArgumentError LinearInterpolation([us'; us'], ts)
    @test_throws ArgumentError LinearInterpolation(reshape(vcat(us, us), 2, 1, 4), ts)
end

@testset "user error" begin
    @test_throws ArgumentError LinearInterpolation(rand(10), rand(10))
    @test_throws ArgumentError LinearInterpolation(1:10, rand(10))
    @test_throws ArgumentError LinearInterpolation(1:3, 1:5)
end

struct CountingInterpolation{U, T, I} <: DataInterpolations.AbstractInterpolation{Float64}
    u::U
    t::T
    iguesser::I
    extrapolation_left::DataInterpolations.ExtrapolationType.T
    extrapolation_right::DataInterpolations.ExtrapolationType.T
    calls::Base.RefValue{Int}
end

function DataInterpolations._interpolate(A::CountingInterpolation, t::Number, iguess)
    A.calls[] += 1
    fraction = (t - first(A.t)) / (last(A.t) - first(A.t))
    return @. (1 - fraction) * A.u[:, 1] + fraction * A.u[:, 2]
end
function DataInterpolations._derivative(A::CountingInterpolation, t::Number, iguess)
    A.calls[] += 1
    return (A.u[:, 2] - A.u[:, 1]) ./ (last(A.t) - first(A.t))
end

@testset "Symbolic interpolation" begin
    rng = StableRNG(50225)

    t = 0.01:0.01:1.0
    @variables x[1:100]

    ci = ConstantInterpolation(x, t)
    li = LinearInterpolation(x, t)

    @test isequal(ci(0.425), x[42])
    @test isequal(li(0.425), x[42] + 0.5 * (x[43] - x[42]))

    xvals = rand(rng, 100)
    @test Symbolics.substitute(ci(0.425), Dict(x => xvals)) == xvals[42]
    @test Symbolics.substitute(li(0.425), Dict(x => xvals)) ==
        xvals[42] + 0.5 * (xvals[43] - xvals[42])

    @variables dx[1:100]
    @variables ddx[1:100]
    @test_nowarn chs = CubicHermiteSpline(dx, x, t)
    @test_nowarn qi = QuadraticInterpolation(x, t)
    @test_nowarn li = LagrangeInterpolation(x, t)
    @test_nowarn cs = CubicSpline(x, t)
    @test_nowarn qhs = QuinticHermiteSpline(ddx, dx, x, t)
    @test_nowarn sci = SmoothedConstantInterpolation(x, t)
    @test_nowarn bsa = BSplineApprox(x, t, 3, 20, :Average)
    @test_nowarn ai = AkimaInterpolation(x, t)
    @test_nowarn pc = PCHIPInterpolation(x, t)
    @test_nowarn mmi = MonotonicMakimaInterpolation(x, t)
    @test_nowarn bsi = BSplineInterpolation(x, t, 3, :Average)
    @test_nowarn qs = QuadraticSpline(x, t)
    cs_sym = CubicSpline(x, t)
    qs_sym = QuadraticSpline(x, t)
    cs_num = CubicSpline(xvals, t)
    qs_num = QuadraticSpline(xvals, t)
    @test isapprox(
        Symbolics.value(Symbolics.substitute(cs_sym(0.425), Dict(x => xvals))),
        cs_num(0.425); rtol = 1.0e-10
    )
    @test isapprox(
        Symbolics.value(
            Symbolics.substitute(DataInterpolations.derivative(cs_sym, 0.425), Dict(x => xvals))
        ),
        DataInterpolations.derivative(cs_num, 0.425); rtol = 1.0e-10
    )
    @test isapprox(
        Symbolics.value(Symbolics.substitute(qs_sym(0.425), Dict(x => xvals))),
        qs_num(0.425); rtol = 1.0e-10
    )
    @test isapprox(
        Symbolics.value(
            Symbolics.substitute(DataInterpolations.derivative(qs_sym, 0.425), Dict(x => xvals))
        ),
        DataInterpolations.derivative(qs_num, 0.425); rtol = 1.0e-10
    )
    # `SmoothArcLengthInterpolation` fits circle/line segments, which requires branching on
    # the concrete shape of the data (not just its sign) and can't be resolved symbolically.
    @variables xm[1:2, 1:10]
    @test_throws Exception SmoothArcLengthInterpolation(collect(xm); m = 2)
end

@testset "Symbolic interpolation output shape" begin
    # A vector- or array-valued interpolation called at symbolic time must keep the
    # output shape of the numeric result so that its components can be indexed (#666).
    @variables τ

    interp = LinearInterpolation([1 2; 3 4; 5 6]', [0, 1, 2])
    sym = interp(τ)
    @test sym isa AbstractArray
    @test size(sym) == output_size(interp) == (2,)
    @test axes(sym) == (Base.OneTo(2),)
    @test sym[2] isa Symbolics.Num
    f = Symbolics.build_function(sym, τ; expression = Val{false})
    @test f(0.5) == interp(0.5) == [2.0, 3.0]
    @test f(0.5)[2] == 3.0
    f_component = Symbolics.build_function(sym[2], τ; expression = Val{false})
    @test f_component(0.5) == interp(0.5)[2] == 3.0
    f_expression = Symbolics.build_function(sym, τ; expression = Val{true})
    @test f_expression isa Expr
    @test Base.invokelatest(Core.eval(@__MODULE__, f_expression), 0.5) ==
        interp(0.5)

    f_oop = Symbolics.build_function(
        sym, τ; expression = Val(false), iip_config = (true, false)
    )
    @test f_oop(0.5) == interp(0.5)
    out = similar(interp(0.5))
    f_iip = Symbolics.build_function(
        sym, τ; expression = Val(false), iip_config = (false, true)
    )
    f_iip(out, 0.5)
    @test out == interp(0.5)
    scaled_sym = 2 * sym
    f_scaled_iip = Symbolics.build_function(
        scaled_sym, τ; expression = Val(false), iip_config = (false, true)
    )
    f_scaled_iip(out, 0.5)
    @test out == 2 .* interp(0.5)

    tensor_interp = LinearInterpolation(reshape(collect(1.0:12.0), 2, 2, 3), [0.0, 1.0, 2.0])
    tensor_sym = tensor_interp(τ)
    @test size(tensor_sym) == output_size(tensor_interp) == (2, 2)
    @test tensor_sym[1, 2] isa Symbolics.Num
    f_tensor = Symbolics.build_function(tensor_sym, τ; expression = Val{false})
    @test f_tensor(0.5) == tensor_interp(0.5)

    svector_interp = LinearInterpolation(
        [SVector(0.0, 0.0), SVector(2.0, 2.0)], [0.0, 2.0]
    )
    svector_sym = svector_interp(τ)
    @test size(svector_sym) == (2,)
    f_svector = Symbolics.build_function(svector_sym, τ; expression = Val{false})
    @test f_svector(1.0) == svector_interp(1.0) == [1.0, 1.0]
    f_svector_component = Symbolics.build_function(
        svector_sym[2], τ; expression = Val{false}
    )
    @test f_svector_component(1.0) == 1.0

    scalar_interp = LinearInterpolation([1.0, 2.0], [0.0, 1.0])
    @test scalar_interp(τ) isa Symbolics.Num
    f_scalar = Symbolics.build_function(
        scalar_interp(τ), τ; expression = Val{false}
    )
    @test f_scalar(0.5) == scalar_interp(0.5)

    @variables int_time::Int
    integer_interp = LinearInterpolation([0.0 1.0; 0.5 1.5], [0, 2])
    integer_sym = integer_interp(int_time)
    @test integer_sym isa AbstractArray
    @test Symbolics.SymbolicUtils.symtype(Symbolics.unwrap(integer_sym[1])) === Real
    f_integer_component = Symbolics.build_function(
        integer_sym[1], int_time; expression = Val{false}
    )
    @test f_integer_component(1) isa Float64
    @test f_integer_component(1) ≈ 0.5
    f_integer = Symbolics.build_function(integer_sym, int_time; expression = Val{false})
    @test f_integer(1) ≈ [0.5, 1.0]
end

@testset "Symbolic interpolation differentiation" begin
    @variables τ

    interp = LinearInterpolation([0.0 1.0; 0.5 1.5], [0, 2])
    derivative = Symbolics.expand_derivatives(Symbolics.Differential(τ)(interp(τ)))
    f = Symbolics.build_function(derivative, τ; expression = Val(false))
    @test f(1.0) ≈ [0.5, 0.5]

    component_derivative = Symbolics.expand_derivatives(
        Symbolics.Differential(τ)(interp(τ)[2])
    )
    f_component = Symbolics.build_function(component_derivative, τ; expression = Val(false))
    @test f_component(1.0) ≈ 0.5

    scalar_interp = LinearInterpolation([0.0, 1.0], [0.0, 2.0])
    scalar_derivative = Symbolics.expand_derivatives(
        Symbolics.Differential(τ)(scalar_interp(τ))
    )
    f_scalar = Symbolics.build_function(scalar_derivative, τ; expression = Val(false))
    @test f_scalar(1.0) ≈ 0.5

    quadratic_interp = QuadraticInterpolation(
        [0.0 1.0 4.0; 0.0 3.0 12.0], [0.0, 1.0, 2.0]
    )
    D = Symbolics.Differential(τ)
    first_derivative = Symbolics.expand_derivatives(D(quadratic_interp(τ)))
    second_derivative = Symbolics.expand_derivatives(D(D(quadratic_interp(τ))))
    f_first = Symbolics.build_function(first_derivative, τ; expression = Val(false))
    @test f_first(1.0) ≈ [2.0, 6.0]
    f_second = Symbolics.build_function(second_derivative, τ; expression = Val(false))
    @test f_second(1.0) ≈ [2.0, 6.0]

    component_first = Symbolics.expand_derivatives(D(quadratic_interp(τ)[2]))
    component_second = Symbolics.expand_derivatives(D(D(quadratic_interp(τ)[2])))
    f_component_first = Symbolics.build_function(component_first, τ; expression = Val(false))
    @test f_component_first(1.0) ≈ 6.0
    f_component_second = Symbolics.build_function(
        component_second, τ; expression = Val(false)
    )
    @test f_component_second(1.0) ≈ 6.0

    # Differentiating with respect to a different variable exercises the
    # component-wise fallback of SymbolicInterpolationArray.
    @variables ω
    other_derivative = Symbolics.expand_derivatives(
        Symbolics.Differential(ω)(interp(τ))
    )
    f_other = Symbolics.build_function(other_derivative, τ; expression = Val(false))
    @test f_other(1.0) == [0, 0]

    # Fractional derivatives are rejected before the component fallback runs.
    @test_throws ArgumentError Symbolics.Differential(τ, 3 // 2)(interp(τ))

    scaled = 2 * interp(τ)
    scaled_derivative = Symbolics.expand_derivatives(Symbolics.Differential(τ)(scaled))
    f_scaled_derivative = Symbolics.build_function(
        scaled_derivative, τ; expression = Val(false)
    )
    @test f_scaled_derivative(1.0) ≈ [1.0, 1.0]

    right_scaled = interp(τ) * 2
    f_right_scaled = Symbolics.build_function(right_scaled, τ; expression = Val(false))
    @test f_right_scaled(1.0) ≈ [1.0, 2.0]

    @variables q s
    substituted = Symbolics.substitute(interp(s), Dict(s => q))
    substituted_derivative = Symbolics.expand_derivatives(
        Symbolics.Differential(q)(substituted)
    )
    f_substituted = Symbolics.build_function(
        substituted_derivative, q; expression = Val(false)
    )
    @test f_substituted(1.0) ≈ [0.5, 0.5]

    folded = Symbolics.substitute(interp(s), Dict(s => q); fold = Val(true))
    folded_derivative = Symbolics.expand_derivatives(
        Symbolics.Differential(q)(folded)
    )
    f_folded = Symbolics.build_function(
        folded_derivative, q; expression = Val(false)
    )
    @test f_folded(1.0) ≈ [0.5, 0.5]

    composed = quadratic_interp(2q)
    composed_second = Symbolics.expand_derivatives(
        Symbolics.Differential(q)(Symbolics.Differential(q)(composed))
    )
    f_composed_second = Symbolics.build_function(
        composed_second, q; expression = Val(false)
    )
    @test f_composed_second(0.5) ≈ [8.0, 24.0]

    Dq = Symbolics.Differential(q)
    nested_product = Symbolics.expand_derivatives(Dq(q^2) * interp(q))
    f_nested_product = Symbolics.build_function(
        nested_product, q; expression = Val(false)
    )
    @test f_nested_product(0.5) ≈ [0.25, 0.75]

    nested_time = Symbolics.expand_derivatives(interp(Dq(q^2)))
    f_nested_time = Symbolics.build_function(nested_time, q; expression = Val(false))
    @test f_nested_time(0.5) ≈ [0.5, 1.0]

    scaled_nested = Symbolics.expand_derivatives(Dq(q^2) * interp(Dq(q^2)))
    f_scaled_nested = Symbolics.build_function(scaled_nested, q; expression = Val(false))
    @test f_scaled_nested(1.0) ≈ [2.0, 3.0]

    divided = interp(τ) / 2
    divided_derivative = Symbolics.expand_derivatives(Symbolics.Differential(τ)(divided))
    f_divided = Symbolics.build_function(divided, τ; expression = Val(false))
    f_divided_derivative = Symbolics.build_function(
        divided_derivative, τ; expression = Val(false)
    )
    @test f_divided(1.0) ≈ [0.25, 0.5]
    @test f_divided_derivative(1.0) ≈ [0.25, 0.25]

    chained = 2 * (3 * interp(τ))
    chained_derivative = Symbolics.expand_derivatives(Symbolics.Differential(τ)(chained))
    f_chained = Symbolics.build_function(chained, τ; expression = Val(false))
    f_chained_derivative = Symbolics.build_function(
        chained_derivative, τ; expression = Val(false)
    )
    @test f_chained(1.0) ≈ [3.0, 6.0]
    @test f_chained_derivative(1.0) ≈ [3.0, 3.0]

    weighted = interp(τ) / (1 + τ)
    weighted_derivative = Symbolics.expand_derivatives(
        Symbolics.Differential(τ)(weighted)
    )
    f_weighted = Symbolics.build_function(weighted, τ; expression = Val(false))
    f_weighted_derivative = Symbolics.build_function(
        weighted_derivative, τ; expression = Val(false)
    )
    @test f_weighted(1.0) ≈ [0.25, 0.5]
    @test f_weighted_derivative(1.0) ≈ [0.125, 0.0]

    scaled_weighted = (2 * interp(τ)) / (1 + τ)
    scaled_weighted_derivative = Symbolics.expand_derivatives(
        Symbolics.Differential(τ)(scaled_weighted)
    )
    f_scaled_weighted = Symbolics.build_function(
        scaled_weighted, τ; expression = Val(false)
    )
    f_scaled_weighted_derivative = Symbolics.build_function(
        scaled_weighted_derivative, τ; expression = Val(false)
    )
    @test f_scaled_weighted(1.0) ≈ [0.5, 1.0]
    @test f_scaled_weighted_derivative(1.0) ≈ [0.25, 0.0]

    x = interp(q)
    y = interp(s)
    for fold in (Val(false), Val(true))
        whole = Symbolics.substitute(x, Dict(x => y); fold = fold)
        f_whole = Symbolics.build_function(whole, q, s; expression = Val(false))
        @test f_whole(1.0, 1.5) ≈ [0.75, 1.25]

        scaled = Symbolics.substitute(2 * x, Dict(x => y); fold = fold)
        f_scaled = Symbolics.build_function(scaled, q, s; expression = Val(false))
        @test f_scaled(1.0, 1.5) ≈ [1.5, 2.5]

        leaf = Symbolics.substitute(x, Dict(q => s); fold = fold)
        f_leaf = Symbolics.build_function(leaf, q, s; expression = Val(false))
        @test f_leaf(1.0, 1.5) ≈ [0.75, 1.25]
    end
end

@testset "Symbolic interpolation substitution options" begin
    @variables q s r V[1:2] W[1:2]
    interp = LinearInterpolation([0.0 1.0; 0.5 1.5], [0.0, 2.0])
    other = LinearInterpolation([2.0 3.0; 2.5 3.5], [0.0, 2.0])

    # The wrappers follow the Symbolics.Arr key protocol for substitution.
    @test isequal(interp(q), interp(q))
    @test !isequal(interp(q), other(s))

    # Array-valued rules must not discard the caller's filter or the fixpoint
    # iteration in the ordinary substitution operations.
    filtered = Symbolics.substitute(
        interp(q), Dict{Any, Any}(q => s, V => W); filterer = Returns(false)
    )
    f_filtered = Symbolics.build_function(filtered, q, s; expression = Val(false))
    @test f_filtered(1.0, 1.5) ≈ [0.5, 1.0]

    filtered_wrapper = Symbolics.substitute(
        interp(q), Dict{Any, Any}(q => s, other(s) => 2 * interp(s));
        filterer = Returns(false)
    )
    f_filtered_wrapper = Symbolics.build_function(
        filtered_wrapper, q, s; expression = Val(false)
    )
    @test f_filtered_wrapper(1.0, 1.5) ≈ [0.5, 1.0]

    replaced = Symbolics.substitute(
        interp(q), Dict{Any, Any}(interp(q) => other(s))
    )
    f_replaced = Symbolics.build_function(replaced, q, s; expression = Val(false))
    @test f_replaced(1.0, 1.5) ≈ other(1.5)

    # Rules keyed by an interpolation must also match while traversing a
    # container or a reusable Substituter.
    scaled_term = 2 * interp(q)
    protected_filter = expr -> !isequal(expr, Symbolics.unwrap(scaled_term))
    for fold in (Val(false), Val(true))
        replaced_container = only(
            Symbolics.substitute(
                [scaled_term], Dict{Any, Any}(interp(q) => other(s)); fold = fold
            )
        )
        f_container = Symbolics.build_function(
            replaced_container, q, s; expression = Val(false)
        )
        @test f_container(1.0, 1.5) ≈ 2 .* other(1.5)

        protected_container = only(
            Symbolics.substitute(
                [scaled_term], Dict{Any, Any}(interp(q) => other(s));
                fold = fold, filterer = protected_filter
            )
        )
        f_protected = Symbolics.build_function(
            protected_container, q, s; expression = Val(false)
        )
        @test f_protected(1.0, 1.5) ≈ [1.0, 2.0]
    end
    for fold in (false, true)
        substituter = SymbolicUtils.Substituter{fold}(
            Dict{Any, Any}(interp(q) => other(s))
        )
        replaced_direct = substituter(scaled_term)
        f_direct = Symbolics.build_function(
            replaced_direct, q, s; expression = Val(false)
        )
        @test f_direct(1.0, 1.5) ≈ 2 .* other(1.5)

        replaced_whole = substituter(interp(q))
        f_whole = Symbolics.build_function(replaced_whole, q, s; expression = Val(false))
        @test f_whole(1.0, 1.5) ≈ other(1.5)

        replaced_container = only(substituter([scaled_term]))
        f_container = Symbolics.build_function(
            replaced_container, q, s; expression = Val(false)
        )
        @test f_container(1.0, 1.5) ≈ 2 .* other(1.5)

        filtered_substituter = SymbolicUtils.Substituter{fold}(
            Dict{Any, Any}(interp(q) => other(s)), protected_filter
        )
        protected_scaled = filtered_substituter(scaled_term)
        f_protected = Symbolics.build_function(
            protected_scaled, q, s; expression = Val(false)
        )
        @test f_protected(1.0, 1.5) ≈ [1.0, 2.0]
    end

    fixed = Symbolics.fixpoint_sub(
        interp(q), Dict{Any, Any}(q => s, s => r, V => W)
    )
    f_fixed = Symbolics.build_function(fixed, q, s, r; expression = Val(false))
    @test f_fixed(1.0, 1.5, 2.0) ≈ [1.0, 1.5]

    fixed_wrapper = Symbolics.fixpoint_sub(
        interp(q), Dict{Any, Any}(q => s, s => r, other(r) => 2 * interp(r))
    )
    f_fixed_wrapper = Symbolics.build_function(
        fixed_wrapper, q, s, r; expression = Val(false)
    )
    @test f_fixed_wrapper(1.0, 1.5, 2.0) ≈ [1.0, 1.5]

    fixed_scalar = Symbolics.fixpoint_sub(interp(q), Dict(q => s, s => r))
    f_fixed_scalar = Symbolics.build_function(
        fixed_scalar, q, s, r; expression = Val(false)
    )
    @test f_fixed_scalar(1.0, 1.5, 2.0) ≈ [1.0, 1.5]

    # Rule collections are materialized before substitution so single-pass
    # iterators are not consumed by normalization.
    for rules in (
            Dict(q => s),
            [q => s],
            Iterators.Stateful([q => s]),
        )
        leaf = Symbolics.substitute(interp(q), rules)
        f_leaf = Symbolics.build_function(leaf, q, s; expression = Val(false))
        @test f_leaf(1.0, 1.5) ≈ [0.75, 1.25]
    end
    iterative_fixpoint = Symbolics.fixpoint_sub(
        interp(q), Iterators.Stateful([q => s, s => r])
    )
    f_iterative_fixpoint = Symbolics.build_function(
        iterative_fixpoint, q, s, r; expression = Val(false)
    )
    @test f_iterative_fixpoint(1.0, 1.5, 2.0) ≈ [1.0, 1.5]
end

@testset "Symbolic interpolation whole-value fallbacks" begin
    @variables τ

    offset_interp = LinearInterpolation(
        [OffsetArray([0.0, 0.5], 2:3), OffsetArray([1.0, 1.5], 2:3)], [0.0, 2.0]
    )
    @test offset_interp(τ) isa Symbolics.Num
    for checkbounds in (false, true)
        generated = Symbolics.build_function(
            offset_interp(τ), τ; expression = Val(false), checkbounds = checkbounds
        )
        f_offset = generated isa Tuple ? first(generated) : generated
        offset_values = f_offset(1.0)
        @test axes(offset_values) == (2:3,)
        @test collect(offset_values) ≈ [0.5, 1.0]
    end

    ragged_interp = ConstantInterpolation([[1.0], [2.0, 3.0, 4.0]], [0.0, 2.0])
    @test ragged_interp(τ) isa Symbolics.Num
    generated = Symbolics.build_function(ragged_interp(τ), τ; expression = Val(false))
    f_ragged = generated isa Tuple ? first(generated) : generated
    @test f_ragged(2.0) == ragged_interp(2.0) == [2.0, 3.0, 4.0]

    reversed_ragged = ConstantInterpolation([[2.0, 3.0, 4.0], [1.0]], [0.0, 2.0])
    generated = Symbolics.build_function(reversed_ragged(τ), τ; expression = Val(false))
    f_reversed = generated isa Tuple ? first(generated) : generated
    @test f_reversed(2.0) == reversed_ragged(2.0) == [1.0]

    zero_dim_interp = LinearInterpolation([fill(0.0), fill(1.0)], [0.0, 2.0])
    @test zero_dim_interp(τ) isa Symbolics.Num
    generated = Symbolics.build_function(zero_dim_interp(τ), τ; expression = Val(false))
    f_zero_dim = generated isa Tuple ? first(generated) : generated
    @test f_zero_dim(1.0) == fill(0.5)

    empty_interp = LinearInterpolation(ones(0, 2), [0.0, 2.0])
    @test empty_interp(τ) isa Symbolics.Num
    generated = Symbolics.build_function(empty_interp(τ), τ; expression = Val(false))
    f_empty = generated isa Tuple ? first(generated) : generated
    empty_values = f_empty(1.0)
    @test empty_values isa Vector{Float64}
    @test isempty(empty_values)
    @test_throws DataInterpolations.RightExtrapolationError f_empty(3.0)
    @test_throws DataInterpolations.RightExtrapolationError empty_interp(3.0)

    # An abstractly typed sample array cannot prove a common static shape, so it
    # keeps the whole-value fallback as well.
    abstract_values = ConstantInterpolation(Any[[1.0, 2.0], [3.0, 4.0]], [0.0, 1.0])
    @test abstract_values(τ) isa Symbolics.Num
    generated = Symbolics.build_function(abstract_values(τ), τ; expression = Val(false))
    f_abstract = generated isa Tuple ? first(generated) : generated
    @test f_abstract(0.5) == abstract_values(0.5) == [1.0, 2.0]

    complex_interp = LinearInterpolation([im 2 + 2im; 1.0 3.0], [0.0, 2.0])
    @test complex_interp(τ) isa Symbolics.Num
    generated = Symbolics.build_function(complex_interp(τ), τ; expression = Val(false))
    f_complex = generated isa Tuple ? first(generated) : generated
    expected_complex = complex_interp(1.0)
    @test expected_complex == [1.0 + 1.5im, 2.0]
    @test f_complex(1.0) ≈ expected_complex
end

@testset "Symbolic interpolation input arguments" begin
    @variables τ σ
    interp = LinearInterpolation([0.0 1.0; 0.5 1.5], [0, 2])

    @variables raw_string::String
    @test_throws AssertionError interp(raw_string)

    @variables times[1:2]
    @test_throws AssertionError interp(Symbolics.unwrap(times))
    times_batch = interp(times)
    generated_times_batch = Symbolics.build_function(times_batch, times; expression = Val(false))
    f_times_batch = generated_times_batch isa Tuple ? first(generated_times_batch) :
        generated_times_batch
    @test f_times_batch([1.0, 2.0]) ≈ [0.5 1.0; 1.0 1.5]

    batch = interp([τ, σ])
    @test size(batch) == (2, 2)
    generated_batch = Symbolics.build_function(batch, τ, σ; expression = Val(false))
    f_batch = generated_batch isa Tuple ? first(generated_batch) : generated_batch
    @test f_batch(1.0, 2.0) ≈ [0.5 1.0; 1.0 1.5]

    scalar_interp = LinearInterpolation([0.0, 0.5], [0, 2])
    scalar_batch = scalar_interp([τ, σ])
    @test scalar_batch isa AbstractVector
    generated_scalar_batch = Symbolics.build_function(
        scalar_batch, τ, σ; expression = Val(false)
    )
    f_scalar_batch = generated_scalar_batch isa Tuple ? first(generated_scalar_batch) :
        generated_scalar_batch
    @test f_scalar_batch(1.0, 2.0) ≈ [0.25, 0.5]

    scalar_times_batch = scalar_interp(times)
    @test scalar_times_batch isa AbstractVector
    generated_scalar_times_batch = Symbolics.build_function(
        scalar_times_batch, times; expression = Val(false)
    )
    f_scalar_times_batch = generated_scalar_times_batch isa Tuple ?
        first(generated_scalar_times_batch) : generated_scalar_times_batch
    @test f_scalar_times_batch([1.0, 2.0]) ≈ [0.25, 0.5]
end

@testset "Symbolic interpolation evaluates the whole array once" begin
    @variables τ
    u = [0.0 1.0; 2.0 3.0]
    t = [0.0, 2.0]
    calls = Ref(0)
    counted = CountingInterpolation(
        u, t, FindFirstFunctions.Guesser(t),
        DataInterpolations.ExtrapolationType.None,
        DataInterpolations.ExtrapolationType.None, calls
    )
    counted_symbol = counted(τ)
    @test size(counted_symbol) == (2,)
    f_counted = Symbolics.build_function(counted_symbol, τ; expression = Val(false))
    calls[] = 0
    @test f_counted(1.0) == [0.5, 2.5]
    @test calls[] == 1

    scaled_symbol = 2 * counted(τ)
    @test size(scaled_symbol) == (2,)
    f_scaled = Symbolics.build_function(scaled_symbol, τ; expression = Val(false))
    calls[] = 0
    @test f_scaled(1.0) == [1.0, 5.0]
    @test calls[] == 1

    weighted_symbol = cos(τ) * counted(τ)
    f_weighted = Symbolics.build_function(weighted_symbol, τ; expression = Val(false))
    calls[] = 0
    @test f_weighted(1.0) ≈ cos(1.0) .* [0.5, 2.5]
    @test calls[] == 1

    divided_symbol = counted(τ) / 2
    f_divided = Symbolics.build_function(divided_symbol, τ; expression = Val(false))
    calls[] = 0
    @test f_divided(1.0) == [0.25, 1.25]
    @test calls[] == 1

    chained_symbol = 2 * (3 * counted(τ))
    f_chained = Symbolics.build_function(chained_symbol, τ; expression = Val(false))
    calls[] = 0
    @test f_chained(1.0) == [3.0, 15.0]
    @test calls[] == 1

    divided_derivative = Symbolics.expand_derivatives(
        Symbolics.Differential(τ)(divided_symbol)
    )
    f_divided_derivative = Symbolics.build_function(
        divided_derivative, τ; expression = Val(false)
    )
    calls[] = 0
    @test f_divided_derivative(1.0) ≈ [0.25, 0.25]
    @test calls[] == 1

    chained_derivative = Symbolics.expand_derivatives(
        Symbolics.Differential(τ)(chained_symbol)
    )
    f_chained_derivative = Symbolics.build_function(
        chained_derivative, τ; expression = Val(false)
    )
    calls[] = 0
    @test f_chained_derivative(1.0) ≈ [3.0, 3.0]
    @test calls[] == 1

    weighted_symbol = counted(τ) / (1 + τ)
    f_weighted = Symbolics.build_function(weighted_symbol, τ; expression = Val(false))
    calls[] = 0
    @test f_weighted(1.0) == [0.25, 1.25]
    @test calls[] == 1

    weighted_symbol_derivative = Symbolics.expand_derivatives(
        Symbolics.Differential(τ)(weighted_symbol)
    )
    f_weighted_derivative = Symbolics.build_function(
        weighted_symbol_derivative, τ; expression = Val(false)
    )
    calls[] = 0
    @test f_weighted_derivative(1.0) ≈ [0.125, -0.375]
    # The quotient rule uses both the value and the derivative of the
    # interpolation; each is evaluated once.
    @test calls[] == 2
end

@testset "Symbolic interpolation keeps distinct instances" begin
    @variables τ
    t = [0.0, 1.0]
    u = [1.0 2.0; 3.0 4.0]
    first_interp = LinearInterpolation(copy(u), t)
    second_interp = LinearInterpolation(copy(u), t)
    f_first = Symbolics.build_function(first_interp(τ), τ; expression = Val(false))
    f_second = Symbolics.build_function(second_interp(τ), τ; expression = Val(false))
    f_first_derivative = Symbolics.build_function(
        Symbolics.expand_derivatives(Symbolics.Differential(τ)(first_interp(τ))),
        τ; expression = Val(false)
    )
    f_second_derivative = Symbolics.build_function(
        Symbolics.expand_derivatives(Symbolics.Differential(τ)(second_interp(τ))),
        τ; expression = Val(false)
    )

    second_interp.u[1, 2] += 10.0

    @test f_first(0.5) == first_interp(0.5) == [1.5, 3.5]
    @test f_second(0.5) == second_interp(0.5) == [6.5, 3.5]
    @test f_first_derivative(0.5) ≈ [1.0, 1.0]
    @test f_second_derivative(0.5) ≈ [11.0, 1.0]
end
