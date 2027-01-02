using DataInterpolations, Test
using ForwardDiff
using QuadGK
using StaticArrays: MMatrix, SArray, SVector
using Unitful

function test_extrapolation(method, u, t)
    @testset "Extrapolation errors" begin
        A = method(u, t)
        @test A.extrapolation_right == ExtrapolationType.None
        @test A.extrapolation_left == ExtrapolationType.None
        for (error_type, t_eval) in zip(
                (
                    DataInterpolations.LeftExtrapolationError,
                    DataInterpolations.RightExtrapolationError,
                ),
                (first(t) - 1, last(t) + 1)
            )
            @test_throws error_type A(t_eval)
            @test_throws error_type DataInterpolations.derivative(
                A, t_eval
            )
            @test_throws error_type DataInterpolations.derivative(
                A, t_eval, 2
            )
            @test_throws error_type DataInterpolations.integral(
                A, t_eval
            )
        end
    end

    for extrapolation_type in instances(ExtrapolationType.T)
        (extrapolation_type == ExtrapolationType.None) && continue
        @testset "extrapolation type $extrapolation_type" begin
            A = method(u, t; extrapolation = extrapolation_type)

            t_eval = first(t) - 1.5
            @test DataInterpolations.derivative(A, t_eval) ≈
                ForwardDiff.derivative(A, t_eval)

            t_eval = last(t) + 1.5
            @test DataInterpolations.derivative(A, t_eval) ≈
                ForwardDiff.derivative(A, t_eval)

            T = last(A.t) - first(A.t)
            t1 = first(t) - 2.5T
            t2 = last(t) + 3.5T
            @test DataInterpolations.integral(A, t1, t2) ≈
                quadgk(A, t1, t2; atol = 1.0e-12, rtol = 1.0e-12)[1]
        end
    end
    return
end

@testset "Constant Interpolation with Unitful" begin
    t_un = [1.0, 2.0]u"s"
    u_un = [1.0, 2.0]u"m"

    for extrapolation_type in [ExtrapolationType.Constant, ExtrapolationType.Linear]
        # Left extrapolation
        A = ConstantInterpolation(u_un, t_un; extrapolation_left = extrapolation_type)
        t_eval = 0.0u"s"
        @test @inferred(A(t_eval)) == 1.0u"m"
        @test @inferred(A([t_eval])) == [1.0u"m"]
        @test A([t_eval]) isa Vector{typeof(1.0u"m")}

        # Right extrapolation
        A = ConstantInterpolation(u_un, t_un; extrapolation_right = extrapolation_type)
        t_eval = 3.0u"s"
        @test @inferred(A(t_eval)) == 2.0u"m"
        @test @inferred(A([t_eval])) == [2.0u"m"]
        @test A([t_eval]) isa Vector{typeof(2.0u"m")}
    end

    for extrapolation_type in (
            ExtrapolationType.Constant, ExtrapolationType.Linear, ExtrapolationType.Extension,
        )
        A = ConstantInterpolation(u_un, t_un; extrapolation = extrapolation_type)
        for t_eval in (0.0u"s", 3.0u"s")
            @test DataInterpolations.derivative(A, t_eval) === 0.0u"m/s"
            @test DataInterpolations.derivative(A, t_eval, 2) === 0.0u"m/s^2"
            @test DataInterpolations.derivative(A, t_eval, 2.0) === 0.0u"m/s^2"
        end
    end

    # Each channel keeps its own units.
    u_mixed = Number[1.0u"m" 4.0u"m" 9.0u"m"; 2.0u"K" 3.0u"K" 1.0u"K"]
    for u in (u_mixed, [view(u_mixed, :, i) for i in 1:3])
        A = ConstantInterpolation(
            u, [0.0, 1.0, 3.0]u"s"; extrapolation = ExtrapolationType.Linear
        )
        for t_eval in (-1.0u"s", 4.0u"s")
            @test all(iszero, DataInterpolations.derivative(A, t_eval))
            @test unit.(DataInterpolations.derivative(A, t_eval)) == [u"m/s", u"K/s"]
        end
    end
end

@testset "Linear Interpolation with Unitful" begin
    t_un = [1.0, 2.0]u"s"
    u_un = [1.0, 2.0]u"m"

    # Left constant extrapolation
    A = LinearInterpolation(u_un, t_un; extrapolation_left = ExtrapolationType.Constant)
    t_eval = 0.0u"s"
    @test @inferred(A(t_eval)) == 1.0u"m"
    @test @inferred(A([t_eval])) == [1.0u"m"]
    @test A([t_eval]) isa Vector{typeof(1.0u"m")}

    # Right constant extrapolation
    A = LinearInterpolation(u_un, t_un; extrapolation_right = ExtrapolationType.Constant)
    t_eval = 3.0u"s"
    @test @inferred(A(t_eval)) == 2.0u"m"
    @test @inferred(A([t_eval])) == [2.0u"m"]
    @test A([t_eval]) isa Vector{typeof(2.0u"m")}

    # Left linear extrapolation
    A = LinearInterpolation(u_un, t_un; extrapolation_left = ExtrapolationType.Linear)
    t_eval = 0.0u"s"
    @test @inferred(A(t_eval)) == 0.0u"m"
    @test @inferred(A([t_eval])) == [0.0u"m"]
    @test A([t_eval]) isa Vector{typeof(0.0u"m")}

    # Right linear extrapolation
    A = LinearInterpolation(u_un, t_un; extrapolation_right = ExtrapolationType.Linear)
    t_eval = 3.0u"s"
    @test @inferred(A(t_eval)) == 3.0u"m"
    @test @inferred(A([t_eval])) == [3.0u"m"]
    @test A([t_eval]) isa Vector{typeof(3.0u"m")}

    A = LinearInterpolation(u_un, t_un; extrapolation = ExtrapolationType.Constant)
    for t_eval in (0.0u"s", 3.0u"s")
        @test DataInterpolations.derivative(A, t_eval) === 0.0u"m/s"
        @test DataInterpolations.derivative(A, t_eval, 2) === 0.0u"m/s^2"
    end
end

@testset "Constant Interpolation" begin
    u = [1.0, 2.0]
    t = [1.0, 2.0]

    extrapolation_type = ExtrapolationType.Constant
    # Left extrapolation
    A = ConstantInterpolation(u, t; extrapolation_left = extrapolation_type)
    t_eval = 0.0
    @test A(t_eval) == 1.0
    @test DataInterpolations.derivative(A, t_eval) == 0.0
    @test DataInterpolations.derivative(A, t_eval, 2) == 0.0
    @test DataInterpolations.integral(A, t_eval) == -1.0

    # Right extrapolation
    A = ConstantInterpolation(u, t; extrapolation_right = extrapolation_type)
    t_eval = 3.0
    @test A(t_eval) == 2.0
    @test DataInterpolations.derivative(A, t_eval) == 0.0
    @test DataInterpolations.derivative(A, t_eval, 2) == 0.0
    @test DataInterpolations.integral(A, t_eval) == 3.0

    #Matrix u tests
    u = [1.0 2.0; 1.0 2.0]
    t = [1.0, 2.0]
    extrapolation_type = ExtrapolationType.Constant
    # Left extrapolation
    A = ConstantInterpolation(u, t; extrapolation_left = extrapolation_type)
    t_eval = 0.0
    @test A(t_eval) == [1.0, 1.0]
    @test DataInterpolations.derivative(A, t_eval) == [0.0, 0.0]
    @test DataInterpolations.derivative(A, t_eval, 2) == [0.0, 0.0]
    @test DataInterpolations.integral(A, t_eval) == [-1.0, -1.0]
    @test DataInterpolations.integral(A, t_eval, t_eval) == [0.0, 0.0]

    # Right extrapolation
    A = ConstantInterpolation(u, t; extrapolation_right = extrapolation_type)
    t_eval = 3.0
    @test A(t_eval) == [2.0, 2.0]
    @test DataInterpolations.derivative(A, t_eval) == [0.0, 0.0]
    @test DataInterpolations.derivative(A, t_eval, 2) == [0.0, 0.0]
    @test DataInterpolations.integral(A, t_eval) == [3.0, 3.0]
    @test DataInterpolations.integral(A, t_eval, t_eval) == [0.0, 0.0]

    # The extrapolated value must not alias `u`
    A(t_eval) .= 0.0
    @test A.u == [1.0 2.0; 1.0 2.0]

    # issue #572: outside the data `Constant`, `Linear` and `Extension` all evaluate to
    # the boundary value, so the integral must too — `Linear` used to pick up the `NaN`
    # slope at a knot and `Extension` used to integrate a `dir`-dependent interval.
    u = [1.0, 2.0, 5.0]
    t = [1.0, 2.0, 3.0]
    u_mat = [1.0 2.0 5.0; 2.0 3.0 1.0]

    for dir in (:left, :right),
            extrapolation_type in instances(ExtrapolationType.T)

        (extrapolation_type == ExtrapolationType.None) && continue
        @testset "extrapolation type $extrapolation_type, dir = $dir" begin
            A = ConstantInterpolation(u, t; extrapolation = extrapolation_type, dir)
            A_mat = ConstantInterpolation(
                u_mat, t; extrapolation = extrapolation_type, dir
            )

            # Left of the data, right of the data, and spanning the whole range.
            for (t1, t2) in ((-1.0, 1.0), (3.0, 5.0), (-4.0, 8.0))
                @test DataInterpolations.integral(A, t1, t2) ≈
                    quadgk(A, t1, t2; atol = 1.0e-12, rtol = 1.0e-12)[1]
                @test DataInterpolations.integral(A_mat, t1, t2) ≈
                    quadgk(τ -> A_mat(τ), t1, t2; atol = 1.0e-12, rtol = 1.0e-12)[1]
            end
        end
    end

    # These queries lie strictly inside constant segments in every tested extrapolation mode.
    for dir in (:left, :right),
            extrapolation_type in instances(ExtrapolationType.T)

        (extrapolation_type == ExtrapolationType.None) && continue
        @testset "derivative, extrapolation type $extrapolation_type, dir = $dir" begin
            A = ConstantInterpolation(u, t; extrapolation = extrapolation_type, dir)
            A_mat = ConstantInterpolation(
                u_mat, t; extrapolation = extrapolation_type, dir
            )
            for t_eval in (-0.5, 4.5)
                for order in (1, 2)
                    @test DataInterpolations.derivative(A, t_eval, order) == 0.0
                    @test DataInterpolations.derivative(A_mat, t_eval, order) == [0.0, 0.0]
                end
            end
        end
    end

    # The derivative keeps the sample type outside the data.
    A = ConstantInterpolation(
        Float32[1, 4, 9], [0.0, 1.0, 3.0]; extrapolation = ExtrapolationType.Extension
    )
    for t_eval in (-1.0, 4.0), order in (1, 2)
        @test DataInterpolations.derivative(A, t_eval, order) === 0.0f0
    end
    A = ConstantInterpolation(
        Float32[1, 4, 9], Float32[0, 1, 3]; extrapolation = ExtrapolationType.Linear
    )
    for t_eval in (-1.0f0, 4.0f0), order in (1, 2, 1.0, 2.0)
        @test DataInterpolations.derivative(A, t_eval, order) === 0.0f0
    end
    A = ConstantInterpolation(
        [1, 4, 9], [0.0, 1.0, 3.0]; extrapolation = ExtrapolationType.Linear
    )
    A_mat = ConstantInterpolation(
        [1 4 9; 2 3 1], [0.0, 1.0, 3.0]; extrapolation = ExtrapolationType.Linear
    )
    for t_eval in (-1.0, 4.0)
        @test DataInterpolations.derivative(A, t_eval) === 0
        @test DataInterpolations.derivative(A_mat, t_eval) == [0, 0]
        @test eltype(DataInterpolations.derivative(A_mat, t_eval)) == Int
    end
    for dir in (:left, :right)
        A = ConstantInterpolation(
            [SVector(1, 2), SVector(4, 3), SVector(9, 1)], [0.0, 1.0, 3.0];
            extrapolation = ExtrapolationType.Linear, dir
        )
        for t_eval in (-1.0, 4.0)
            @test DataInterpolations.derivative(A, t_eval) isa Vector{Int}
            @test DataInterpolations.derivative(A, t_eval) == [0, 0]
        end
    end
    A = ConstantInterpolation(
        SArray{Tuple{2, 2, 3}}(Tuple(1:12)), [0.0, 1.0, 3.0];
        extrapolation = ExtrapolationType.Linear
    )
    for t_eval in (-1.0, 4.0)
        @test DataInterpolations.derivative(A, t_eval) isa MMatrix{2, 2, Int, 4}
        @test DataInterpolations.derivative(A, t_eval) == [0 0; 0 0]
    end

    # Samples of different lengths: the derivative has the shape of the boundary sample.
    for extrapolation_type in (ExtrapolationType.Constant, ExtrapolationType.Linear)
        A = ConstantInterpolation(
            [[1.0], [4.0, 3.0], [9.0, 1.0, 2.0]], [0.0, 1.0, 3.0];
            extrapolation = extrapolation_type
        )
        for order in (1, 2)
            @test DataInterpolations.derivative(A, -1.0, order) == [0.0]
            @test DataInterpolations.derivative(A, 4.0, order) == [0.0, 0.0, 0.0]
        end
    end

    # Abstractly typed integer samples give `Int` zeros, not zeros of the stored type.
    u_int = Integer[0x01 0x04 0x09; 0x02 0x03 0x01]
    A = ConstantInterpolation(
        Integer[0x01, 0x04, 0x09], [0.0, 1.0, 3.0]; extrapolation = ExtrapolationType.Linear
    )
    A_packed = ConstantInterpolation(
        SArray{Tuple{2, 2, 3}, Number}(Tuple(0x01:0x0c)), [0.0, 1.0, 3.0];
        extrapolation = ExtrapolationType.Linear
    )
    for t_eval in (-1.0, 4.0)
        @test DataInterpolations.derivative(A, t_eval) === 0
        for u in (u_int, [view(u_int, :, i) for i in 1:3])
            A_vec = ConstantInterpolation(
                u, [0.0, 1.0, 3.0]; extrapolation = ExtrapolationType.Linear
            )
            @test DataInterpolations.derivative(A_vec, t_eval) isa Vector{Int}
            @test DataInterpolations.derivative(A_vec, t_eval) == [0, 0]
        end
        @test DataInterpolations.derivative(A_packed, t_eval) isa MMatrix{2, 2, Int, 4}
        @test DataInterpolations.derivative(A_packed, t_eval) == [0 0; 0 0]
    end
end

@testset "Linear Interpolation" begin
    u = [1.0, 2.0]
    t = [1.0, 2.0]

    test_extrapolation(LinearInterpolation, u, t)

    for extrapolation_type in [ExtrapolationType.Linear, ExtrapolationType.Extension]
        # Left extrapolation
        A = LinearInterpolation(u, t; extrapolation_left = extrapolation_type)
        t_eval = 0.0
        @test A(t_eval) == 0.0
        @test DataInterpolations.derivative(A, t_eval) == 1.0
        @test DataInterpolations.derivative(A, t_eval, 2) == 0.0
        @test DataInterpolations.integral(A, t_eval) == -0.5
        t_eval = 3.0

        # Right extrapolation
        A = LinearInterpolation(u, t; extrapolation_right = extrapolation_type)
        t_eval = 3.0
        @test A(t_eval) == 3.0
        @test DataInterpolations.derivative(A, t_eval) == 1.0
        @test DataInterpolations.derivative(A, t_eval, 2) == 0.0
        @test DataInterpolations.integral(A, t_eval) == 4.0
        t_eval = 0.0
    end

    #Matrix u tests
    u = [1.0 2.0; 2.0 5.0]
    t = [1.0, 2.0]
    extrapolation_type = ExtrapolationType.Constant
    # Left extrapolation
    A = LinearInterpolation(u, t; extrapolation_left = extrapolation_type)
    t_eval = 0.0
    @test A(t_eval) == [1.0, 2.0]
    @test DataInterpolations.derivative(A, t_eval) == [0.0, 0.0]
    @test DataInterpolations.derivative(A, t_eval, 2) == [0.0, 0.0]
    @test DataInterpolations.integral(A, t_eval) == [-1.0, -2.0]

    # Right extrapolation
    A = LinearInterpolation(u, t; extrapolation_right = extrapolation_type)
    t_eval = 3.0
    @test A(t_eval) == [2.0, 5.0]
    @test DataInterpolations.derivative(A, t_eval) == [0.0, 0.0]
    @test DataInterpolations.derivative(A, t_eval, 2) == [0.0, 0.0]
    @test DataInterpolations.integral(A, t_eval) == [3.5, 8.5]

    for extrapolation_type in [ExtrapolationType.Linear, ExtrapolationType.Extension]
        # Left extrapolation
        A = LinearInterpolation(u, t; extrapolation_left = extrapolation_type)
        t_eval = 0.0
        @test A(t_eval) == [0.0, -1.0]
        @test DataInterpolations.derivative(A, t_eval) == [1.0, 3.0]
        @test DataInterpolations.derivative(A, t_eval, 2) == [0.0, 0.0]
        @test DataInterpolations.integral(A, t_eval) == [-0.5, -0.5]
        @test DataInterpolations.integral(A, t_eval, t_eval) == [0.0, 0.0]

        # Right extrapolation
        A = LinearInterpolation(u, t; extrapolation_right = extrapolation_type)
        t_eval = 3.0
        @test A(t_eval) == [3.0, 8.0]
        @test DataInterpolations.derivative(A, t_eval) == [1.0, 3.0]
        @test DataInterpolations.derivative(A, t_eval, 2) == [0.0, 0.0]
        @test DataInterpolations.integral(A, t_eval) == [4.0, 10.0]
        @test DataInterpolations.integral(A, t_eval, t_eval) == [0.0, 0.0]
    end
end

@testset "Quadratic Interpolation" begin
    u = [1.0, 3.0, 2.0]
    t = 1:3

    test_extrapolation(QuadraticInterpolation, u, t)

    # Linear left extrapolation
    A = QuadraticInterpolation(u, t; extrapolation_left = ExtrapolationType.Linear)
    t_eval = 0.0
    @test A(t_eval) ≈ -2.5
    @test DataInterpolations.derivative(A, t_eval) == 3.5
    @test DataInterpolations.derivative(A, t_eval, 2) == 0.0
    @test DataInterpolations.integral(A, t_eval) ≈ 0.75

    # Linear right extrapolation
    A = QuadraticInterpolation(u, t; extrapolation_right = ExtrapolationType.Linear)
    t_eval = 4.0
    @test A(t_eval) ≈ -0.5
    @test DataInterpolations.derivative(A, t_eval) == -2.5
    @test DataInterpolations.derivative(A, t_eval, 2) == 0.0
    @test DataInterpolations.integral(A, t[end], t_eval) ≈ 0.75

    # Extension left extrapolation
    f = t -> (-3t^2 + 13t - 8) / 2
    df = t -> (-6t + 13) / 2
    A = QuadraticInterpolation(u, t; extrapolation_left = ExtrapolationType.Extension)
    t_eval = 0.0
    @test A(t_eval) ≈ -4.0
    @test DataInterpolations.derivative(A, t_eval) == df(t_eval)
    @test DataInterpolations.derivative(A, t_eval, 2) == -3
    @test DataInterpolations.integral(A, t_eval) ≈ 1.25

    # Extension right extrapolation
    A = QuadraticInterpolation(u, t; extrapolation_right = ExtrapolationType.Extension)
    t_eval = 4.0
    @test A(t_eval) ≈ -2.0
    @test DataInterpolations.derivative(A, t_eval) == df(t_eval)
    @test DataInterpolations.derivative(A, t_eval, 2) == -3
    @test DataInterpolations.integral(A, t_eval) ≈ 5.25

    # Mirroring flips the slope but not the curvature.
    A = QuadraticInterpolation(
        [0.0, 1.0, 9.0], [0.0, 1.0, 3.0]; extrapolation = ExtrapolationType.Reflective
    )
    for t_eval in (-1.5, 4.5)
        @test DataInterpolations.derivative(A, t_eval) ≈ -3.0
        @test DataInterpolations.derivative(A, t_eval, 2) ≈ 2.0
    end
    A = QuadraticInterpolation(
        [0.0 1.0 9.0; 0.0 2.0 18.0], [0.0, 1.0, 3.0];
        extrapolation = ExtrapolationType.Reflective
    )
    for t_eval in (-1.5, 4.5)
        @test DataInterpolations.derivative(A, t_eval) ≈ [-3.0, -6.0]
        @test DataInterpolations.derivative(A, t_eval, 2) ≈ [2.0, 4.0]
    end

    #Matrix u tests
    u = [1.0 3.0 2.0; 1.0 3.0 2.0]
    t = 1:3

    test_extrapolation(QuadraticInterpolation, u, t)

    # Constant left extrapolation
    A = QuadraticInterpolation(u, t; extrapolation_left = ExtrapolationType.Constant)
    t_eval = 0.0
    @test A(t_eval) ≈ [1.0, 1.0]
    @test DataInterpolations.derivative(A, t_eval) == [0.0, 0.0]
    @test DataInterpolations.derivative(A, t_eval, 2) == [0.0, 0.0]
    @test DataInterpolations.integral(A, t_eval) ≈ [-1.0, -1.0]

    # Constant right extrapolation
    A = QuadraticInterpolation(u, t; extrapolation_right = ExtrapolationType.Constant)
    t_eval = 4.0
    @test A(t_eval) ≈ [2.0, 2.0]
    @test DataInterpolations.derivative(A, t_eval) == [0.0, 0.0]
    @test DataInterpolations.derivative(A, t_eval, 2) == [0.0, 0.0]
    @test DataInterpolations.integral(A, t[end], t_eval) ≈ [2.0, 2.0]

    # Linear left extrapolation
    A = QuadraticInterpolation(u, t; extrapolation_left = ExtrapolationType.Linear)
    t_eval = 0.0
    @test A(t_eval) ≈ [-2.5, -2.5]
    @test DataInterpolations.derivative(A, t_eval) == [3.5, 3.5]
    @test DataInterpolations.derivative(A, t_eval, 2) == [0.0, 0.0]
    @test DataInterpolations.integral(A, t_eval) ≈ [0.75, 0.75]

    # Linear right extrapolation
    A = QuadraticInterpolation(u, t; extrapolation_right = ExtrapolationType.Linear)
    t_eval = 4.0
    @test A(t_eval) ≈ [-0.5, -0.5]
    @test DataInterpolations.derivative(A, t_eval) == [-2.5, -2.5]
    @test DataInterpolations.derivative(A, t_eval, 2) == [0.0, 0.0]
    @test DataInterpolations.integral(A, t[end], t_eval) ≈ [0.75, 0.75]

    # Extension left extrapolation
    f = t -> (-3t^2 + 13t - 8) / 2
    df = t -> (-6t + 13) / 2
    A = QuadraticInterpolation(u, t; extrapolation_left = ExtrapolationType.Extension)
    t_eval = 0.0
    @test A(t_eval) ≈ [-4.0, -4.0]
    @test DataInterpolations.derivative(A, t_eval) == df(t_eval) * ones(2)
    @test DataInterpolations.derivative(A, t_eval, 2) == [-3, -3]
    @test DataInterpolations.integral(A, t_eval) ≈ [1.25, 1.25]

    # Extension right extrapolation
    A = QuadraticInterpolation(u, t; extrapolation_right = ExtrapolationType.Extension)
    t_eval = 4.0
    @test A(t_eval) ≈ [-2.0, -2.0]
    @test DataInterpolations.derivative(A, t_eval) == df(t_eval) * ones(2)
    @test DataInterpolations.derivative(A, t_eval, 2) == [-3, -3]
    @test DataInterpolations.integral(A, t_eval) ≈ [5.25, 5.25]
end

# The number of allocations one array costs is a Julia version detail, so the
# budgets below are expressed in bytes relative to one result array. The counting
# sits behind a function barrier to keep the test scope's boxing out of it.
# `broadcast` rather than `.+`: `@allocated` on a dot-call throws `UndefVarError: .+`
# on Julia 1.12.0-1.12.4.
function result_bytes(u)
    uᵢ = @view u[:, 1]
    broadcast(+, uᵢ, 1.0)
    return @allocated(broadcast(+, uᵢ, 1.0))
end

function extrapolation_allocations(A, t_eval)
    A(t_eval)
    DataInterpolations.derivative(A, t_eval)
    DataInterpolations.integral(A, t_eval)
    return (
        @allocated(A(t_eval)),
        @allocated(DataInterpolations.derivative(A, t_eval)),
        @allocated(DataInterpolations.integral(A, t_eval)),
    )
end

# Extrapolating matrix `u` builds one array per value it computes; a slice or an
# unfused broadcast creeping back in shows up as several arrays per value.
@testset "Matrix u extrapolation allocations" begin
    u = [1.0 3.0 2.0; 2.0 5.0 7.0]
    t = [1.0, 2.0, 3.0]
    result = result_bytes(u)

    for method in (ConstantInterpolation, LinearInterpolation, QuadraticInterpolation),
            extrapolation_type in (
                ExtrapolationType.Constant, ExtrapolationType.Linear,
                ExtrapolationType.Extension,
            )

        A = method(u, t; extrapolation = extrapolation_type, cache_parameters = true)
        for t_eval in (0.0, 4.0)
            n_eval, n_derivative, n_integral = extrapolation_allocations(A, t_eval)
            @test n_eval <= 2result
            @test n_derivative <= 2result
            @test n_integral <= 6result
        end
    end
end
