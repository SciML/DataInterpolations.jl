using DataInterpolations
using StaticArrays: SA, SVector, SizedVector
using Unitful

function test_cached_integration(method, args...)
    A_c = method(args...; cache_parameters = true)
    A_nc = method(args...; cache_parameters = false)
    return @test DataInterpolations.integral(A_c, last(A_c.t)) ≈
        DataInterpolations.integral(A_nc, last(A_nc.t))
end

@testset "Linear Interpolation" begin
    u = [1.0, 5.0, 3.0, 4.0, 4.0]
    t = collect(1:5)
    A = LinearInterpolation(u, t; cache_parameters = true)
    @test A.p.slope ≈ [4.0, -2.0, 1.0, 0.0]
    test_cached_integration(LinearInterpolation, u, t)
end

@testset "Smoothed constant Interpolation" begin
    u = [1.0, 5.0, 3.0, 4.0, 4.0]
    t = collect(1:5)
    A = SmoothedConstantInterpolation(u, t; cache_parameters = true)
    @test A.p.d ≈ [0.5, 0.5, 0.5, 0.5, 0.5]
    @test A.p.c ≈ [0.0, 2.0, -1.0, 0.5, 0.0]
end

@testset "Quadratic Interpolation" begin
    u = [1.0, 5.0, 3.0, 4.0, 4.0]
    t = collect(1:5)
    A = QuadraticInterpolation(u, t; cache_parameters = true)
    @test A.p.α ≈ [-3.0, 1.5, -0.5, -0.5]
    @test A.p.β ≈ [7.0, -3.5, 1.5, 0.5]
    test_cached_integration(QuadraticInterpolation, u, t)
end

@testset "Quadratic Spline" begin
    u = [1.0, 5.0, 3.0, 4.0, 4.0]
    t = collect(1:5)
    A = QuadraticSpline(u, t; cache_parameters = true)
    @test A.p.α ≈ [-9.5, 3.5, -0.5, -0.5]
    @test A.p.β ≈ [13.5, -5.5, 1.5, 0.5]
    test_cached_integration(QuadraticSpline, u, t)
end

@testset "Cubic Spline" begin
    u = [1, 5, 3, 4, 4]
    t = collect(1:5)
    A = CubicSpline(u, t; cache_parameters = true)
    @test A.p.c₁ ≈ [6.839285714285714, 1.642857142857143, 4.589285714285714, 4.0]
    @test A.p.c₂ ≈ [1.0, 6.839285714285714, 1.642857142857143, 4.589285714285714]
    test_cached_integration(CubicSpline, u, t)
end

@testset "Cubic Hermite Spline" begin
    du = [5.0, 3.0, 6.0, 8.0, 1.0]
    u = [1.0, 5.0, 3.0, 4.0, 4.0]
    t = collect(1:5)
    A = CubicHermiteSpline(du, u, t; cache_parameters = true)
    @test A.p.c₁ ≈ [-1.0, -5.0, -5.0, -8.0]
    @test A.p.c₂ ≈ [0.0, 13.0, 12.0, 9.0]
    test_cached_integration(CubicHermiteSpline, du, u, t)
end

@testset "Quintic Hermite Spline" begin
    ddu = [0.0, 3.0, 6.0, 4.0, 5.0]
    du = [5.0, 3.0, 6.0, 8.0, 1.0]
    u = [1.0, 5.0, 3.0, 4.0, 4.0]
    t = collect(1:5)
    A = QuinticHermiteSpline(ddu, du, u, t; cache_parameters = true)
    @test A.p.c₁ ≈ [-1.0, -6.5, -8.0, -10.0]
    @test A.p.c₂ ≈ [1.0, 19.5, 20.0, 19.0]
    @test A.p.c₃ ≈ [1.5, -37.5, -37.0, -26.5]
    test_cached_integration(QuinticHermiteSpline, ddu, du, u, t)
end

@testset "StaticArray parameter and integral caches" begin
    u = SA[1.0, 2.0, 4.0]
    t = SA[0.0, 1.0, 2.0]
    u_v = [1.0, 2.0, 4.0]
    t_v = [0.0, 1.0, 2.0]

    for cp in (false, true)
        A = LinearInterpolation(u, t; cache_parameters = cp)
        n = cp ? 2 : 0
        @test A.p.slope isa SVector{n, Float64}
        @test A.I isa SVector{n, Float64}
        A_v = LinearInterpolation(u_v, t_v; cache_parameters = cp)
        @test A(1.5) ≈ A_v(1.5)
        @test DataInterpolations.integral(A, 0.0, 2.0) ≈
            DataInterpolations.integral(A_v, 0.0, 2.0)
        @test A_v.p.slope isa Vector{Float64}
        @test A_v.I isa Vector{Float64}
    end

    A = LinearInterpolation(u, t; cache_parameters = true)
    @test A.p.slope ≈ [1.0, 2.0]

    u4 = SA[1.0, 5.0, 3.0, 4.0]
    t4 = SA[1.0, 2.0, 3.0, 4.0]
    for (method, args) in (
            (QuadraticInterpolation, (u4, t4)),
            (QuadraticSpline, (u4, t4)),
            (CubicSpline, (u4, t4)),
            (SmoothedConstantInterpolation, (u4, t4)),
            (CubicHermiteSpline, (SA[5.0, 3.0, 6.0, 8.0], u4, t4)),
            (QuinticHermiteSpline, (SA[0.0, 3.0, 6.0, 4.0], SA[5.0, 3.0, 6.0, 8.0], u4, t4)),
        )
        for cp in (false, true)
            A = method(args...; cache_parameters = cp)
            fields = filter(n -> isdefined(A.p, n), (:slope, :α, :β, :c₁, :c₂, :c₃, :d, :c))
            for f in fields
                @test getfield(A.p, f) isa SVector
            end
            @test A.I isa SVector
            @test A(2.5) ≈ method(collect.(args)...; cache_parameters = cp)(2.5)
        end
    end
end

@testset "SMatrix data in QuadraticSpline" begin
    t = SA[0.0, 1.0, 2.0, 3.0]
    u = SA[3.0 5.0 7.0 9.0; 1.0 4.0 7.0 10.0]
    # The two rows sample 3 + 2t and 1 + 3t on unit-width intervals.
    for cp in (false, true)
        A = QuadraticSpline(u, t; cache_parameters = cp)
        @test A(1.5) ≈ SA[6.0, 5.5]
        @test DataInterpolations.integral(A, 0.5, 2.5) ≈ SA[12.0, 11.0]
    end
end

@testset "Cached per-knot smoothing limits" begin
    u = [0.0, 2.0, 4.0, 6.0]
    t = [0.0, 1.0, 2.0, 3.0]
    limits = [0.25, 0.1, 0.2, 0.25]
    for knots in (t, SVector{4}(t)), d_max in (limits, Tuple(limits), SVector{4}(limits))
        @testset "$(typeof(knots)), $(typeof(d_max))" begin
            A = SmoothedConstantInterpolation(u, knots; d_max, cache_parameters = true)
            # The transition rises from 0 to 1 over the left half of the window.
            # At 0.95 it has covered half of [0.9, 1.0], so its value is (1/2)^2.
            @test A(0.95) ≈ 1 / 4
            # Integrate ((x - 0.9) / 0.1)^2 from 0.9 to 0.95.
            @test DataInterpolations.integral(A, 0.9, 0.95) ≈ 1 / 240
        end
    end
end

@testset "Cache builder broadcast controls" begin
    u = [1.0, 7.0, 2.0, 4.0, 1.0]
    t = (0.0, 1.0, 2.0, 3.0, 4.0)
    modes = fill(:Backward, 4)
    for mode in (modes, Tuple(modes), SVector{4}(modes))
        p = DataInterpolations.QuadraticParameterCache(u, t, true, mode)
        @test p.α == [-5.5, -5.5, 3.5, -2.5]
    end

    flags = fill(ExtrapolationType.Constant, 4)
    p = DataInterpolations.SmoothedConstantParameterCache(
        [0.0, 2.0, 4.0, 6.0], (0.0, 1.0, 2.0, 3.0), true, 0.25, Tuple(flags), SVector{4}(flags)
    )
    @test p.c == [0.0, 1.0, 1.0, 1.0]
end

@testset "Mixed-type static integral prefixes" begin
    t = SA[0, 1, 2, 3]
    large = Int64(1) << 53
    A = ConstantInterpolation(Real[large + 1, 4, 2.5, 1], t; cache_parameters = true)
    @test A.I[1] === large + 1
    @test A.I[2] === large + 5
    @test DataInterpolations.integral(A, 0, 2) == large + 5

    A16 = ConstantInterpolation(Real[100000, 1, Float16(0.5), 1], t; cache_parameters = true)
    @test A16.I[2] === 100001
    @test DataInterpolations.integral(A16, 0, 2) == 100001
end

@testset "Analytic multi-interval static integrals" begin
    t = SA[0.0, 1.0, 2.0, 3.0]
    for cp in (false, true)
        linear = LinearInterpolation(3 .+ 2 .* t, t; cache_parameters = cp)
        @test DataInterpolations.integral(linear, 0.25, 2.75) ≈ 15.0

        quadratic = QuadraticInterpolation(1 .+ t .^ 2, t; cache_parameters = cp)
        @test DataInterpolations.integral(quadratic, 0.5, 2.5) ≈ 43 / 6
    end
end

@testset "Finite mixed smoothed constant coefficients" begin
    u = Real[0 // 1, 200000 // 1, 0 // 1, Float16(0), Float16(0)]
    t = collect(0.0:4.0)
    for knots in (t, SVector{5}(t)), cp in (false, true)
        A = SmoothedConstantInterpolation(u, knots; d_max = 0.25, cache_parameters = cp)
        @test A(0.875) == 25000.0
        @test DataInterpolations.integral(A, 0.75, 0.875) ≈ 3125 / 3
    end
end

@testset "Mixed-precision quadratic coefficients across intervals" begin
    u = Real[Float16(0), Float16(1), Float16(4), 9.0]
    for knots in (Float16[0, 1, 2, 3], SA[Float16(0), Float16(1), Float16(2), Float16(3)])
        A = QuadraticInterpolation(u, knots; cache_parameters = true)
        for x in (Float16(2.0^-13), Float16(1.25), Float16(2.5))
            @test A(x) == Float64(x)^2
        end
        @test DataInterpolations.integral(A, 0.5, 2.5) ≈ 31 / 6
    end
end

@testset "Analytic static spline and smoothed constant caches" begin
    t = SA[0.0, 1.0, 2.0, 3.0]
    for cp in (false, true)
        quadratic = QuadraticSpline(t .^ 2, t; cache_parameters = cp)
        @test quadratic(1.5) ≈ 1.5^2
        # Unit-width intervals for the quadratic spline's local coordinates.
        @test DataInterpolations.integral(quadratic, 0.5, 2.5) ≈ 31 / 6

        cubic = CubicSpline(3 .+ 2 .* t, t; cache_parameters = cp)
        @test cubic(1.5) ≈ 6.0
        @test DataInterpolations.integral(cubic, 0.5, 2.5) ≈ 12.0

        hermite = CubicHermiteSpline(3 .* t .^ 2, t .^ 3, t; cache_parameters = cp)
        @test hermite(1.5) ≈ 1.5^3
        @test DataInterpolations.integral(hermite, 0.5, 2.5) ≈ (2.5^4 - 0.5^4) / 4

        quintic = QuinticHermiteSpline(20 .* t .^ 3, 5 .* t .^ 4, t .^ 5, t; cache_parameters = cp)
        @test quintic(1.5) ≈ 1.5^5
        @test DataInterpolations.integral(quintic, 0.5, 2.5) ≈ (2.5^6 - 0.5^6) / 6

        smoothed = SmoothedConstantInterpolation(2 .* t, t; d_max = 0.25, cache_parameters = cp)
        @test smoothed(0.875) ≈ 0.25
        # Each full symmetric ramp has the area of its step. The first half of
        # the left rising ramp, from 0.75 to 0.875, contributes 1/96.
        @test DataInterpolations.integral(smoothed, 0.875, 2.5) ≈ 4 - 1 / 96
    end
end

@testset "Large static inputs use bounded cache builders" begin
    t = SizedVector{18}(collect(0.0:17.0))
    u = SizedVector{18}(collect(3 .+ 2 .* t))
    A = LinearInterpolation(u, t; cache_parameters = true)
    @test A.p.slope isa Vector{Float64}
    @test A.I isa Vector{Float64}
    @test A(1.5) == 6.0
    @test DataInterpolations.integral(A, 0.0, 17.0) ≈ 340.0
end

@testset "Static cache inference" begin
    build(method, u, t) = (method(u, t), method(u, t; cache_parameters = true))
    evaluate(method, u, t, x) = map(A -> A(x), build(method, u, t))

    @testset "LinearInterpolation" begin
        u = SA[1.0, 2.0, 4.0]
        t = SA[0.0, 1.0, 2.0]
        @test map(A -> length(A.p.slope), @inferred(build(LinearInterpolation, u, t))) == (0, 2)
        @test (@inferred evaluate(LinearInterpolation, u, t, 0.5)) === (1.5, 1.5)
        @test (@inferred evaluate(LinearInterpolation, u, t, 1.5)) === (3.0, 3.0)
        @test (@inferred evaluate(LinearInterpolation, reverse(u), reverse(t), 1.5)) === (3.0, 3.0)
    end

    @testset "QuadraticInterpolation" begin
        u = SA[1.0, 2.0, 5.0, 10.0]
        t = SA[0.0, 1.0, 2.0, 3.0]
        @test map(A -> length(A.p.α), @inferred(build(QuadraticInterpolation, u, t))) == (0, 3)
        @test (@inferred evaluate(QuadraticInterpolation, u, t, 1.5)) === (3.25, 3.25)
    end
end

# Analytic samples of 1 + t (value 1.5 and integral 1.5 on [0, 1]).
@testset "Unitful coefficient caches" begin
    t = [0.0, 1.0, 2.0]u"s"
    y = [1.0, 2.0, 3.0]u"m"
    dy = [1.0, 1.0, 1.0]u"m/s"
    ddy = [0.0, 0.0, 0.0]u"m/s^2"
    for (method, args) in (
            (QuadraticInterpolation, (y, t)),
            (CubicHermiteSpline, (dy, y, t)),
            (QuinticHermiteSpline, (ddy, dy, y, t)),
        )
        @testset "$(nameof(method))" begin
            for cp in (false, true)
                A = method(args...; cache_parameters = cp)
                @test A(0.5u"s") ≈ 1.5u"m"
                @test DataInterpolations.integral(A, 0.0u"s", 1.0u"s") ≈ 1.5u"m*s"
            end
        end
    end
end

@testset "Mixed-precision Hermite coefficient caches" begin
    for cp in (false, true)
        @testset "CubicHermiteSpline cache_parameters=$cp" begin
            A = CubicHermiteSpline(
                Real[1.0, big"1.0"], [1.0, 2.0], [0.0, 1.0]; cache_parameters = cp
            )
            @test A(0.5) ≈ 1.5
            @test DataInterpolations.integral(A, 0.0, 1.0) ≈ 1.5
        end
        @testset "QuinticHermiteSpline cache_parameters=$cp" begin
            A = QuinticHermiteSpline(
                Real[0.0, big"0.0"], [1.0, 1.0], [1.0, 2.0], [0.0, 1.0];
                cache_parameters = cp
            )
            @test A(0.5) ≈ 1.5
            @test DataInterpolations.integral(A, 0.0, 1.0) ≈ 1.5
        end
    end
end
