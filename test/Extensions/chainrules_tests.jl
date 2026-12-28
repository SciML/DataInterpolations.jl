using ChainRulesCore
using ChainRulesTestUtils
using DataInterpolations
using FiniteDifferences
using ForwardDiff
using StaticArrays
using Test
using Zygote

# Direct tests of the ChainRulesCore extension (issue #86). The Zygote tests
# exercise these rules only indirectly, which is how a stale constructor
# `rrule` signature went unnoticed. `test_rrule` cannot be used on
# `_interpolate(A, t)` itself: ChainRulesTestUtils cannot generate or
# perturb a tangent for the interpolation struct (it holds enum and cache
# fields), so the pullback is checked against finite differences instead.

@testset "munge_data rrule" begin
    u = [1.0, 4.0, 9.0, 16.0]
    t = [1.0, 2.0, 3.0, 4.0]
    test_rrule(DataInterpolations.munge_data, u, t)
end

function check_interpolate_rrule(A, rebuild, tq, Δ; check_u = true)
    y, pullback = ChainRulesCore.rrule(DataInterpolations._interpolate, A, tq)
    @test y ≈ A(tq)
    _, ΔA, Δt = pullback(Δ)
    fdm = central_fdm(5, 1)
    # Derivative with respect to the query point.
    fd_t = FiniteDifferences.grad(fdm, tq -> sum(A(tq) .* Δ), tq)[1]
    @test Δt ≈ fd_t atol = 1.0e-5
    # Derivative with respect to `u`, where the extension implements it.
    # `check_u` is explicit so a regression to `NoTangent` cannot silently
    # skip the check for the types that do implement a `u` tangent.
    if check_u
        @test !(ΔA.u isa ChainRulesCore.NoTangent)
        fd_u = FiniteDifferences.grad(
            fdm, u -> sum(rebuild(u)(tq) .* Δ), Float64.(A.u)
        )[1]
        @test ΔA.u ≈ fd_u atol = 1.0e-5
    else
        @test ΔA.u isa ChainRulesCore.NoTangent
    end
    return nothing
end

@testset "_interpolate rrule" begin
    u = [1.0, 4.0, 9.0, 16.0]
    t = [1.0, 2.0, 3.0, 4.0]
    for tq in (1.5, 2.5, 3.5)
        check_interpolate_rrule(
            LinearInterpolation(u, t), u_new -> LinearInterpolation(u_new, t), tq, 1.3
        )
        check_interpolate_rrule(
            QuadraticInterpolation(u, t), u_new -> QuadraticInterpolation(u_new, t), tq, 1.3
        )
        # For these types the extension only implements the `t` tangent;
        # `u_tangent` falls back to `NoTangent`.
        check_interpolate_rrule(
            LagrangeInterpolation(u, t), u_new -> LagrangeInterpolation(u_new, t), tq,
            1.3; check_u = false
        )
        check_interpolate_rrule(
            AkimaInterpolation(u, t), u_new -> AkimaInterpolation(u_new, t), tq, 1.3;
            check_u = false
        )
        check_interpolate_rrule(
            BSplineInterpolation(u, t, 2, :Uniform),
            u_new -> BSplineInterpolation(u_new, t, 2, :Uniform), tq, 1.3;
            check_u = false
        )
        check_interpolate_rrule(
            BSplineApprox(u, t, 2, 4, :Uniform),
            u_new -> BSplineApprox(u_new, t, 2, 4, :Uniform), tq, 1.3; check_u = false
        )
    end

    u_matrix = Matrix(hcat(u, 2 .* u)')
    for tq in (1.5, 2.5)
        check_interpolate_rrule(
            LinearInterpolation(u_matrix, t),
            u_new -> LinearInterpolation(u_new, t), tq, [1.3, -0.7]
        )
        check_interpolate_rrule(
            QuadraticInterpolation(u_matrix, t),
            u_new -> QuadraticInterpolation(u_new, t), tq, [1.3, -0.7]
        )
    end
end

@testset "constructor rrules" begin
    u = [1.0, 4.0, 9.0, 16.0]
    t = [1.0, 2.0, 3.0, 4.0]
    Δu = [0.1, -0.2, 0.3, -0.4]
    Δt = [0.4, -0.3, 0.2, -0.1]
    ΔI = [1.0, 2.0, 3.0]
    Δp = [0.5, -0.5, 0.25]
    Δt_props = ChainRulesCore.Tangent{
        DataInterpolations.FindFirstFunctions.SearchProperties{Float64},
    }(;
        first_val = 0.7, inv_step = -0.2
    )
    # `iguesser.v` aliases `t`, so its cotangent must land in the `t` slot.
    Δiguesser = ChainRulesCore.Tangent{
        DataInterpolations.FindFirstFunctions.Guesser{Vector{Float64}},
    }(;
        v = Δt
    )

    A = LinearInterpolation(u, t)
    A_rrule, pullback = ChainRulesCore.rrule(
        LinearInterpolation, A.u, A.t, A.I, A.p, A.extrapolation_left,
        A.extrapolation_right, A.cache_parameters, A.t_props
    )
    @test A_rrule(2.5) ≈ A(2.5)
    # A `u`-only tangent (what `_interpolate`'s pullback produces) leaves
    # the `t`/`I`/`p` slots at `ZeroTangent`, not `NoTangent`.
    Δargs = pullback(ChainRulesCore.Tangent{typeof(A)}(; u = Δu))
    @test Δargs[2] == Δu
    @test all(x -> x isa ChainRulesCore.ZeroTangent, Δargs[3:5])
    @test all(x -> x isa ChainRulesCore.NoTangent, Δargs[[1, 6:(end - 1)...]])
    @test Δargs[end] isa ChainRulesCore.ZeroTangent
    # Cotangents on `t`, `I`, `p`, and `t_props` must be propagated, not
    # dropped:
    # downstream `derivative`/`integral` differentiate through those fields.
    Δargs = pullback(
        ChainRulesCore.Tangent{typeof(A)}(;
            u = Δu, t = Δt, I = ΔI, p = Δp, t_props = Δt_props
        )
    )
    @test Δargs[2:5] == (Δu, Δt, ΔI, Δp)
    @test Δargs[end] === Δt_props
    # A thunked cotangent must be unthunked before field access.
    Δargs = pullback(
        ChainRulesCore.Thunk(
            () -> ChainRulesCore.Tangent{typeof(A)}(;
                u = Δu, t = Δt, I = ΔI, p = Δp, t_props = Δt_props
            )
        )
    )
    @test Δargs[2:5] == (Δu, Δt, ΔI, Δp)
    @test Δargs[end] === Δt_props
    # A cotangent through `iguesser.v` (an alias of `t`) is summed into
    # the `t` slot, alone and together with a direct `t` cotangent.
    Δargs = pullback(ChainRulesCore.Tangent{typeof(A)}(; iguesser = Δiguesser))
    @test Δargs[3] == Δt
    Δargs = pullback(
        ChainRulesCore.Tangent{typeof(A)}(; t = Δt, iguesser = Δiguesser)
    )
    @test Δargs[3] == 2 .* Δt

    Q = QuadraticInterpolation(u, t)
    Q_rrule, pullback = ChainRulesCore.rrule(
        QuadraticInterpolation, Q.u, Q.t, Q.I, Q.p, Q.mode, Q.extrapolation_left,
        Q.extrapolation_right, Q.cache_parameters, Q.t_props
    )
    @test Q_rrule(2.5) ≈ Q(2.5)
    Δargs = pullback(ChainRulesCore.Tangent{typeof(Q)}(; u = Δu))
    @test Δargs[2] == Δu
    @test all(x -> x isa ChainRulesCore.ZeroTangent, Δargs[3:5])
    @test all(x -> x isa ChainRulesCore.NoTangent, Δargs[[1, 6:(end - 1)...]])
    @test Δargs[end] isa ChainRulesCore.ZeroTangent
    Δargs = pullback(
        ChainRulesCore.Tangent{typeof(Q)}(;
            u = Δu, t = Δt, I = ΔI, p = Δp, t_props = Δt_props
        )
    )
    @test Δargs[2:5] == (Δu, Δt, ΔI, Δp)
    @test Δargs[end] === Δt_props
    Δargs = pullback(
        ChainRulesCore.Thunk(
            () -> ChainRulesCore.Tangent{typeof(Q)}(;
                u = Δu, t = Δt, I = ΔI, p = Δp, t_props = Δt_props
            )
        )
    )
    @test Δargs[2:5] == (Δu, Δt, ΔI, Δp)
    @test Δargs[end] === Δt_props
    Δargs = pullback(ChainRulesCore.Tangent{typeof(Q)}(; iguesser = Δiguesser))
    @test Δargs[3] == Δt
    Δargs = pullback(
        ChainRulesCore.Tangent{typeof(Q)}(; t = Δt, iguesser = Δiguesser)
    )
    @test Δargs[3] == 2 .* Δt

    # End-to-end: reading the knots through the guesser alias, through
    # `t` directly, and through both must give gradients of 1, 1, and 2
    # per knot respectively.
    t_alias = [0.0, 0.8, 2.0, 3.2]
    for C in (LinearInterpolation, QuadraticInterpolation)
        @test only(Zygote.gradient(t -> sum(C(u, t).iguesser.v), t_alias)) ==
            ones(length(t_alias))
        @test only(Zygote.gradient(t -> sum(C(u, t).t), t_alias)) ==
            ones(length(t_alias))
        @test only(
            Zygote.gradient(t -> sum(C(u, t).t) + sum(C(u, t).iguesser.v), t_alias)
        ) == fill(2.0, length(t_alias))
    end
end

@testset "constructor rrules: Zygote vs ForwardDiff" begin
    # End-to-end regression tests: reactivating the constructor `rrule`s
    # must not zero or corrupt gradients that flow through `A.t` (plain
    # `derivative`/`integral`) or through the cached `A.I`/`A.p`
    # (`cache_parameters = true`).
    u = [1.0, 4.0, 9.0, 16.0]
    t = [1.0, 2.0, 3.0, 4.0]
    constructors = (
        t_new -> LinearInterpolation(u, t_new),
        t_new -> QuadraticInterpolation(u, t_new),
        t_new -> QuadraticInterpolation(u, t_new, :Backward),
    )
    for make in constructors
        for f in (
                A -> DataInterpolations.derivative(A, 2.5),
                A -> DataInterpolations.integral(A, 1.5, 3.5),
            )
            g_zygote = Zygote.gradient(t_new -> f(make(t_new)), t)[1]
            g_forward = ForwardDiff.gradient(t_new -> f(make(t_new)), t)
            @test g_zygote !== nothing
            @test g_zygote ≈ g_forward
        end
    end
    # Translated-window invariance: shifting a uniform grid and the
    # integration window (set from `A.t_props.first_val`, i.e. through the
    # `search_properties` argument) together leaves the integral unchanged,
    # so the gradient must be zero. Dropping the `t_props` cotangent in the
    # constructor pullbacks breaks the cancellation.
    FFF = DataInterpolations.FindFirstFunctions
    function shifted_window(make, x)
        t_shifted = [1.0, 2.0, 3.0, 4.0] .+ x
        props = FFF.SearchProperties(t_shifted; is_uniform = true)
        A = make(t_shifted, props)
        a = A.t_props.first_val + 0.25
        return DataInterpolations.integral(A, a, a + 0.5)
    end
    shifted_constructors = (
        (t_new, props) -> LinearInterpolation(u, t_new; search_properties = props),
        (t_new, props) -> QuadraticInterpolation(u, t_new; search_properties = props),
        (t_new, props) -> QuadraticInterpolation(
            u, t_new, :Backward; search_properties = props
        ),
    )
    for make in shifted_constructors
        f = x -> shifted_window(make, x)
        g_zygote = only(Zygote.gradient(f, 10.0))
        @test g_zygote ≈ 0.0 atol = 1.0e-10
        @test g_zygote ≈ ForwardDiff.derivative(f, 10.0) atol = 1.0e-10
    end
    # `SVector` inputs: with plain `Vector`s Zygote cannot differentiate
    # the in-place cache construction at all (pre-existing limitation).
    u_svec = SVector{4}(u)
    t_svec = SVector{4}(t)
    cached_constructors = (
        u_new -> LinearInterpolation(u_new, t_svec; cache_parameters = true),
        u_new -> QuadraticInterpolation(u_new, t_svec; cache_parameters = true),
        u_new -> QuadraticInterpolation(u_new, t_svec, :Backward; cache_parameters = true),
    )
    for make in cached_constructors
        for f in (
                A -> DataInterpolations.derivative(A, 2.5),
                A -> DataInterpolations.integral(A, 1.5, 3.5),
            )
            g_zygote = Zygote.gradient(u_new -> f(make(u_new)), u_svec)[1]
            g_forward = ForwardDiff.gradient(u_new -> f(make(u_new)), u_svec)
            @test g_zygote !== nothing
            @test collect(g_zygote) ≈ collect(g_forward)
        end
    end
end

@testset "_interpolate frule" begin
    u = [1.0, 4.0, 9.0, 16.0]
    t = [1.0, 2.0, 3.0, 4.0]
    for A in (LinearInterpolation(u, t), QuadraticInterpolation(u, t))
        y, Δy = ChainRulesCore.frule(
            (ChainRulesCore.NoTangent(), ChainRulesCore.NoTangent(), 1.3),
            DataInterpolations._interpolate, A, 2.5
        )
        @test y ≈ A(2.5)
        fd = FiniteDifferences.grad(central_fdm(5, 1), tq -> A(tq), 2.5)[1]
        @test Δy ≈ fd * 1.3 atol = 1.0e-5

        y, Δy = ChainRulesCore.frule(
            (ChainRulesCore.NoTangent(), 1.3), A, 2.5
        )
        @test y ≈ A(2.5)
        @test Δy ≈ fd * 1.3 atol = 1.0e-5
    end
end
