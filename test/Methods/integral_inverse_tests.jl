using DataInterpolations
using DataInterpolations: integral, derivative, invert_integral
using FiniteDifferences
using StaticArrays: SA

function test_integral_inverses(method; args = [], kwargs = [])
    A = method(args...; kwargs..., extrapolation = ExtrapolationType.Extension)
    @test hasfield(typeof(A), :I)
    A_intinv = invert_integral(A)
    @test A_intinv isa DataInterpolations.AbstractIntegralInverseInterpolation
    ts = range(first(A.t), last(A.t), length = 100)
    Is = integral.(Ref(A), ts)
    ts_ = A_intinv.(Is)
    @test ts ≈ ts_

    for I in Is
        cdiff = forward_fdm(5, 1; geom = true)(A_intinv, I)
        adiff = derivative(A_intinv, I)
        @test cdiff ≈ adiff
    end

    return @test @inferred(A(ts[37])) == A(ts[37])
end

function test_integral_inverse_extrapolation()
    # Linear function with constant extrapolation
    t = collect(1:4)
    u = [1.0, 2.0, 3.0, 4.0]
    A = LinearInterpolation(u, t, extrapolation = ExtrapolationType.Constant)

    A_intinv = invert_integral(
        A, extrapolation_left = ExtrapolationType.Extension,
        extrapolation_right = ExtrapolationType.Extension
    )

    # for a linear function, the integral is quadratic
    # but the constant extrapolation part is linear.
    area_0_to_4 = 0.5 * 4.0^2
    area_4_to_5 = 4.0
    area = area_0_to_4 + area_4_to_5

    return @test A_intinv(area) ≈ 5.0
end

function test_integral_inverse_const_extrapolation()
    # Constant function with constant extrapolation
    t = collect(1:4)
    u = [1.0, 1.0, 1.0, 1.0]
    A = ConstantInterpolation(u, t, extrapolation = ExtrapolationType.Extension)

    A_intinv = invert_integral(
        A, extrapolation_left = ExtrapolationType.Extension,
        extrapolation_right = ExtrapolationType.Extension
    )

    area_0_to_4 = 1.0 * (4.0 - 1.0)
    area_4_to_5 = 1.0
    area = area_0_to_4 + area_4_to_5

    return @test A_intinv(area) ≈ 5.0
end

@testset "Linear Interpolation" begin
    t = collect(1:5)
    u = [1.0, 1.0, 2.0, 4.0, 3.0]
    test_integral_inverses(LinearInterpolation; args = [u, t])

    u = [1.0, -1.0, 2.0, 4.0, 3.0]
    A = LinearInterpolation(u, t)
    @test_throws DataInterpolations.IntegralNotInvertibleError invert_integral(A)

    test_integral_inverse_extrapolation()
end

@testset "Constant Interpolation" begin
    t = collect(1:5)
    u = [1.0, 1.0, 2.0, 4.0, 3.0]
    test_integral_inverses(ConstantInterpolation; args = [u, t])
    test_integral_inverses(ConstantInterpolation; args = [u, t], kwargs = [:dir => :right])

    u = [1.0, -1.0, 2.0, 4.0, 3.0]
    A = ConstantInterpolation(u, t)
    @test_throws DataInterpolations.IntegralNotInvertibleError invert_integral(A)

    test_integral_inverse_const_extrapolation()
end

t = collect(1:5)
u = [1.0, 1.0, 2.0, 4.0, 3.0]
A = QuadraticInterpolation(u, t)
@test_throws DataInterpolations.IntegralInverseNotFoundError invert_integral(A)

@testset "Static invert_integral and I cache preservation" begin
    u_s = SA[1.0, 2.0, 4.0]
    t_s = SA[0.0, 1.0, 2.0]
    for cp in (false, true)
        A = LinearInterpolation(u_s, t_s; cache_parameters = cp)
        A_inv = invert_integral(A)
        @test A_inv(integral(A, 1.0)) ≈ 1.0
        # Area over [0, 1.5]: a unit-wide trapezoid and a half-wide trapezoid.
        @test A_inv(2.75) ≈ 1.5

        large = Int64(1) << 53
        t_mixed = SA[0, 1, 2, 3]
        A_mixed = ConstantInterpolation(Real[large + 1, 4, 2.5, 1], t_mixed; cache_parameters = cp)
        @test invert_integral(A_mixed)(large + 3) == 1.5
    end

    A = LinearInterpolation([1.0, 2.0, 4.0], [0.0, 1.0, 2.0]; cache_parameters = true)
    I_before = copy(A.I)
    invert_integral(A)
    @test A.I == I_before
end
