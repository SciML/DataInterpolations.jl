using DataInterpolations
using Enzyme
using ForwardDiff
using Test

function test_enzyme_ugrad(
        method::M, u, t; args = (), args_after = (), kwargs = (;), name::String
    ) where {M}
    tq = first(t) + 0.37 * (last(t) - first(t))
    return @testset "$name, derivatives w.r.t. u" begin
        function f(u_val)
            A = method(
                args..., u_val, t, args_after...;
                extrapolation = ExtrapolationType.Extension, kwargs...
            )
            return sum(A(tq))
        end
        du = Enzyme.make_zero(u)
        Enzyme.autodiff(Reverse, Const(f), Active, Duplicated(u, du))
        fgrad = ForwardDiff.gradient(f, u)
        @test du ≈ fgrad atol = 1.0e-10

        du_dir = ones(size(u))
        df_fwd = Enzyme.autodiff(Forward, Const(f), Duplicated(u, du_dir))[1]
        @test df_fwd ≈ sum(fgrad) atol = 1.0e-10
    end
end

function test_enzyme_tgrad_knots(
        method::M, u, t; args = (), args_after = (), kwargs = (;), name::String
    ) where {M}
    tq = first(t) + 0.37 * (last(t) - first(t))
    return @testset "$name, derivatives w.r.t. t knots" begin
        function f(t_val)
            A = method(
                args..., u, t_val, args_after...;
                extrapolation = ExtrapolationType.Extension, kwargs...
            )
            return sum(A(tq))
        end
        dt = Enzyme.make_zero(t)
        Enzyme.autodiff(Reverse, Const(f), Active, Duplicated(t, dt))
        fgrad = ForwardDiff.gradient(f, t)
        @test dt ≈ fgrad atol = 1.0e-10
    end
end

function test_enzyme_eval_t(A, t; name::String)
    trange = collect(range(minimum(t) - 1.0, maximum(t) + 1.0; length = 15))
    trange_exclude = filter(x -> !(x in t), trange)
    return @testset "$name, derivatives w.r.t. query t" begin
        f_t = _t -> sum(A(_t))
        for _t in trange_exclude
            g_rev = Enzyme.autodiff(Reverse, Const(f_t), Active, Active(_t))[1][1]
            g_fwd = Enzyme.autodiff(Forward, Const(f_t), Duplicated(_t, 1.0))[1]
            ref = sum(DataInterpolations.derivative(A, _t))
            @test g_rev ≈ ref atol = 1.0e-10
            @test g_fwd ≈ ref atol = 1.0e-10
        end
    end
end

@testset "Constructor validations" begin
    function f(u)
        DataInterpolations.check_no_duplicate_t(CubicSpline, u)
        DataInterpolations.check_min_length(LinearInterpolation, u)
        return sum(u)
    end
    u = [1.0, 2.0, 3.0]
    du = zero(u)
    Enzyme.autodiff(Reverse, Const(f), Active, Duplicated(u, du))
    @test du == ones(3)
end

@testset "LinearInterpolation" begin
    u = [1.0, 2.3, 1.8, 3.1, 2.7, 4.0]
    t = collect(range(0.0, 5.0; length = 6))
    t_rng = 0.0:1.0:5.0
    for cp in (false, true)
        test_enzyme_ugrad(
            LinearInterpolation, u, t; kwargs = (; cache_parameters = cp),
            name = "Linear (cache=$cp)"
        )
        test_enzyme_tgrad_knots(
            LinearInterpolation, u, t; kwargs = (; cache_parameters = cp),
            name = "Linear (cache=$cp)"
        )
        test_enzyme_ugrad(
            LinearInterpolation, u, t_rng; kwargs = (; cache_parameters = cp),
            name = "Linear range (cache=$cp)"
        )
    end
    A = LinearInterpolation(u, t; extrapolation = ExtrapolationType.Extension)
    test_enzyme_eval_t(A, t; name = "Linear")
    u_mat = Matrix(hcat(u, 2 .* u .- 0.5)')
    test_enzyme_ugrad(LinearInterpolation, u_mat, t; name = "Linear (matrix u)")

    # Batched forward mode gradient
    f_lin(x) = LinearInterpolation(x, t)(2.3)
    g_bfwd = Enzyme.gradient(Forward, Const(f_lin), u)
    @test collect(g_bfwd[1]) ≈ ForwardDiff.gradient(f_lin, u) atol = 1.0e-10
end

@testset "QuadraticInterpolation" begin
    u = [1.0, 2.3, 1.8, 3.1, 2.7, 4.0]
    t = collect(range(0.0, 5.0; length = 6))
    for cp in (false, true)
        test_enzyme_ugrad(
            QuadraticInterpolation, u, t; kwargs = (; cache_parameters = cp),
            name = "Quadratic (cache=$cp)"
        )
        test_enzyme_tgrad_knots(
            QuadraticInterpolation, u, t; kwargs = (; cache_parameters = cp),
            name = "Quadratic (cache=$cp)"
        )
    end
    A = QuadraticInterpolation(u, t; extrapolation = ExtrapolationType.Extension)
    test_enzyme_eval_t(A, t; name = "Quadratic")
    u_mat = Matrix(hcat(u, 2 .* u .- 0.5)')
    test_enzyme_ugrad(QuadraticInterpolation, u_mat, t; name = "Quadratic (matrix u)")
end

@testset "ConstantInterpolation" begin
    u = [1.0, 2.3, 1.8, 3.1, 2.7, 4.0]
    t = collect(range(0.0, 5.0; length = 6))
    test_enzyme_ugrad(ConstantInterpolation, u, t; name = "Constant")
    test_enzyme_tgrad_knots(ConstantInterpolation, u, t; name = "Constant")
    A = ConstantInterpolation(u, t; extrapolation = ExtrapolationType.Extension)
    test_enzyme_eval_t(A, t; name = "Constant")
end

@testset "SmoothedConstantInterpolation" begin
    u = [1.0, 2.3, 1.8, 3.1, 2.7, 4.0]
    t = collect(range(0.0, 5.0; length = 6))
    for cp in (false, true)
        test_enzyme_ugrad(
            SmoothedConstantInterpolation, u, t;
            kwargs = (; d_max = 0.2, cache_parameters = cp),
            name = "SmoothedConstant (cache=$cp)"
        )
        test_enzyme_tgrad_knots(
            SmoothedConstantInterpolation, u, t;
            kwargs = (; d_max = 0.2, cache_parameters = cp),
            name = "SmoothedConstant (cache=$cp)"
        )
    end
    A = SmoothedConstantInterpolation(
        u, t; d_max = 0.2, extrapolation = ExtrapolationType.Extension
    )
    test_enzyme_eval_t(A, t; name = "SmoothedConstant")
    u_mat = Matrix(hcat(u, 2 .* u .- 0.5)')
    test_enzyme_ugrad(
        SmoothedConstantInterpolation, u_mat, t; kwargs = (; d_max = 0.2),
        name = "SmoothedConstant (matrix u)"
    )
end

@testset "LagrangeInterpolation" begin
    u = [1.0, 4.0, 9.0, 16.0]
    t = [1.0, 2.0, 3.0, 4.0]
    test_enzyme_ugrad(LagrangeInterpolation, u, t; name = "Lagrange")
    test_enzyme_tgrad_knots(LagrangeInterpolation, u, t; name = "Lagrange")
    A = LagrangeInterpolation(u, t; extrapolation = ExtrapolationType.Extension)
    test_enzyme_eval_t(A, t; name = "Lagrange")
end

@testset "QuadraticSpline" begin
    u = [1.0, 2.3, 1.8, 3.1, 2.7, 4.0]
    t = collect(range(0.0, 5.0; length = 6))
    for cp in (false, true)
        test_enzyme_ugrad(
            QuadraticSpline, u, t; kwargs = (; cache_parameters = cp),
            name = "QuadraticSpline (cache=$cp)"
        )
        test_enzyme_tgrad_knots(
            QuadraticSpline, u, t; kwargs = (; cache_parameters = cp),
            name = "QuadraticSpline (cache=$cp)"
        )
    end
    A = QuadraticSpline(u, t; extrapolation = ExtrapolationType.Extension)
    test_enzyme_eval_t(A, t; name = "QuadraticSpline")
    u_mat = Matrix(hcat(u, 2 .* u .- 0.5)')
    test_enzyme_ugrad(QuadraticSpline, u_mat, t; name = "QuadraticSpline (matrix u)")
end

@testset "CubicSpline" begin
    u = [1.0, 2.3, 1.8, 3.1, 2.7, 4.0]
    t = collect(range(0.0, 5.0; length = 6))
    for cp in (false, true)
        test_enzyme_ugrad(
            CubicSpline, u, t; kwargs = (; cache_parameters = cp),
            name = "CubicSpline (cache=$cp)"
        )
        test_enzyme_tgrad_knots(
            CubicSpline, u, t; kwargs = (; cache_parameters = cp),
            name = "CubicSpline (cache=$cp)"
        )
    end
    A = CubicSpline(u, t; extrapolation = ExtrapolationType.Extension)
    test_enzyme_eval_t(A, t; name = "CubicSpline")
    u_mat = Matrix(hcat(u, 2 .* u .- 0.5)')
    test_enzyme_ugrad(CubicSpline, u_mat, t; name = "CubicSpline (matrix u)")
end

@testset "AkimaInterpolation" begin
    u = [1.0, 2.3, 1.8, 3.1, 2.7, 4.0]
    t = collect(range(0.0, 5.0; length = 6))
    for cp in (false, true)
        test_enzyme_ugrad(
            AkimaInterpolation, u, t; kwargs = (; cache_parameters = cp),
            name = "Akima (cache=$cp)"
        )
    end
    A = AkimaInterpolation(u, t; extrapolation = ExtrapolationType.Extension)
    test_enzyme_eval_t(A, t; name = "Akima")
end

@testset "PCHIPInterpolation and MonotonicMakimaInterpolation" begin
    u_osc = [1.0, 2.3, 1.8, 3.1, 2.7, 4.0]
    u_mono = collect(1.0:6.0) .^ 1.5
    t = collect(range(0.0, 5.0; length = 6))
    test_enzyme_ugrad(PCHIPInterpolation, u_osc, t; name = "PCHIP")
    test_enzyme_tgrad_knots(PCHIPInterpolation, u_osc, t; name = "PCHIP")
    test_enzyme_ugrad(MonotonicMakimaInterpolation, u_osc, t; name = "MonotonicMakima (osc)")
    test_enzyme_ugrad(MonotonicMakimaInterpolation, u_mono, t; name = "MonotonicMakima (mono)")
    test_enzyme_tgrad_knots(
        MonotonicMakimaInterpolation, u_mono, t; name = "MonotonicMakima"
    )
end

@testset "CubicHermiteSpline" begin
    du = [-0.047, -0.058, 0.054, 0.012, -0.068, 0.0]
    u = [14.7, 11.51, 10.41, 14.95, 12.24, 11.22]
    t = [0.0, 62.25, 109.66, 162.66, 205.8, 252.3]
    for cp in (false, true)
        test_enzyme_ugrad(
            CubicHermiteSpline, u, t; args = (du,), kwargs = (; cache_parameters = cp),
            name = "CubicHermite (cache=$cp)"
        )
        test_enzyme_tgrad_knots(
            CubicHermiteSpline, u, t; args = (du,), kwargs = (; cache_parameters = cp),
            name = "CubicHermite (cache=$cp)"
        )
    end
    # w.r.t. du
    f_du(du_val) = CubicHermiteSpline(du_val, u, t)(80.0)
    ddu_grad = zero(du)
    Enzyme.autodiff(Reverse, Const(f_du), Active, Duplicated(du, ddu_grad))
    @test ddu_grad ≈ ForwardDiff.gradient(f_du, du) atol = 1.0e-10
    A = CubicHermiteSpline(du, u, t; extrapolation = ExtrapolationType.Extension)
    test_enzyme_eval_t(A, t; name = "CubicHermite")
end

@testset "QuinticHermiteSpline" begin
    ddu = [0.0, -0.00033, 0.0051, -0.0067, 0.0029, 0.0]
    du = [-0.047, -0.058, 0.054, 0.012, -0.068, 0.0]
    u = [14.7, 11.51, 10.41, 14.95, 12.24, 11.22]
    t = [0.0, 62.25, 109.66, 162.66, 205.8, 252.3]
    for cp in (false, true)
        test_enzyme_ugrad(
            QuinticHermiteSpline, u, t; args = (ddu, du),
            kwargs = (; cache_parameters = cp), name = "QuinticHermite (cache=$cp)"
        )
        test_enzyme_tgrad_knots(
            QuinticHermiteSpline, u, t; args = (ddu, du),
            kwargs = (; cache_parameters = cp), name = "QuinticHermite (cache=$cp)"
        )
    end
    f_ddu(ddu_val) = QuinticHermiteSpline(ddu_val, du, u, t)(80.0)
    gddu = zero(ddu)
    Enzyme.autodiff(Reverse, Const(f_ddu), Active, Duplicated(ddu, gddu))
    @test gddu ≈ ForwardDiff.gradient(f_ddu, ddu) atol = 1.0e-10
    A = QuinticHermiteSpline(ddu, du, u, t; extrapolation = ExtrapolationType.Extension)
    test_enzyme_eval_t(A, t; name = "QuinticHermite")
end

@testset "BSplineInterpolation" begin
    u = [1.0, 2.3, 1.8, 3.1, 2.7, 4.0, 3.5, 5.2]
    t = collect(range(0.0, 7.0; length = 8))
    t_rng = 0.0:1.0:7.0
    test_enzyme_ugrad(
        BSplineInterpolation, u, t; args_after = (3, :Average), name = "BSpline"
    )
    test_enzyme_tgrad_knots(
        BSplineInterpolation, u, t; args_after = (3, :Average), name = "BSpline"
    )
    test_enzyme_ugrad(
        BSplineInterpolation, u, t_rng; args_after = (3, :Average), name = "BSpline range"
    )
    A = BSplineInterpolation(u, t, 3, :Average; extrapolation = ExtrapolationType.Extension)
    test_enzyme_eval_t(A, t; name = "BSpline")
    u_mat = Matrix(hcat(u, 2 .* u .- 0.5)')
    test_enzyme_ugrad(
        BSplineInterpolation, u_mat, t; args_after = (3, :Average),
        name = "BSpline (matrix u)"
    )

    f_bsp(x) = BSplineInterpolation(x, t, 3, :Average)(2.7)
    g_bfwd = Enzyme.gradient(Forward, Const(f_bsp), u)
    @test collect(g_bfwd[1]) ≈ ForwardDiff.gradient(f_bsp, u) atol = 1.0e-10
end

@testset "BSplineApprox" begin
    u = [1.0, 2.3, 1.8, 3.1, 2.7, 4.0, 3.5, 5.2]
    t = collect(range(0.0, 7.0; length = 8))
    test_enzyme_ugrad(
        BSplineApprox, u, t; args_after = (3, 5, :Average), name = "BSplineApprox"
    )
    A = BSplineApprox(u, t, 3, 5, :Average; extrapolation = ExtrapolationType.Extension)
    test_enzyme_eval_t(A, t; name = "BSplineApprox")
    u_mat = Matrix(hcat(u, 2 .* u .- 0.5)')
    test_enzyme_ugrad(
        BSplineApprox, u_mat, t; args_after = (3, 5, :Average),
        name = "BSplineApprox (matrix u)"
    )
end

@testset "SmoothArcLengthInterpolation" begin
    u = [0.3 -1.5 3.1; -0.2 0.2 -1.5; 10.4 -37.2 -5.8]
    A = SmoothArcLengthInterpolation(u; m = 5)
    trange = range(minimum(A.t), maximum(A.t); length = 15)
    @testset "SmoothArcLengthInterpolation, derivatives w.r.t. query t" begin
        f_t = _t -> sum(A(_t))
        for _t in trange
            g_rev = Enzyme.autodiff(Reverse, Const(f_t), Active, Active(_t))[1][1]
            g_fwd = Enzyme.autodiff(Forward, Const(f_t), Duplicated(_t, 1.0))[1]
            ref = sum(DataInterpolations.derivative(A, _t))
            @test g_rev ≈ ref atol = 1.0e-10
            @test g_fwd ≈ ref atol = 1.0e-10
        end
    end
end
