using ChainRulesCore
using ChainRulesTestUtils
using DataInterpolations
using Test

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

function check_interpolate_rrule(A, rebuild, tq, Δ)
    y, pullback = ChainRulesCore.rrule(DataInterpolations._interpolate, A, tq)
    @test y ≈ A(tq)
    _, ΔA, Δt = pullback(Δ)
    eps_fd = 1.0e-6
    # Derivative with respect to the query point.
    fd_t = (A(tq + eps_fd) - A(tq - eps_fd)) / (2 * eps_fd)
    @test Δt ≈ sum(fd_t .* Δ) atol = 1.0e-5
    # Derivative with respect to `u`, where the extension implements it.
    if !(ΔA.u isa ChainRulesCore.NoTangent)
        fd_u = similar(A.u, Float64)
        for i in eachindex(A.u)
            u_plus = Float64.(A.u)
            u_minus = Float64.(A.u)
            u_plus[i] += eps_fd
            u_minus[i] -= eps_fd
            fd_u[i] = sum((rebuild(u_plus)(tq) - rebuild(u_minus)(tq)) .* Δ) / (2 * eps_fd)
        end
        @test ΔA.u ≈ fd_u atol = 1.0e-5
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
            LagrangeInterpolation(u, t), u_new -> LagrangeInterpolation(u_new, t), tq, 1.3
        )
        check_interpolate_rrule(
            AkimaInterpolation(u, t), u_new -> AkimaInterpolation(u_new, t), tq, 1.3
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

    A = LinearInterpolation(u, t)
    A_rrule, pullback = ChainRulesCore.rrule(
        LinearInterpolation, A.u, A.t, A.I, A.p, A.extrapolation_left,
        A.extrapolation_right, A.cache_parameters, A.t_props
    )
    @test A_rrule(2.5) ≈ A(2.5)
    Δargs = pullback(ChainRulesCore.Tangent{typeof(A)}(; u = Δu))
    @test Δargs[2] == Δu
    @test all(x -> x isa ChainRulesCore.NoTangent, Δargs[[1, 3:end...]])

    Q = QuadraticInterpolation(u, t)
    Q_rrule, pullback = ChainRulesCore.rrule(
        QuadraticInterpolation, Q.u, Q.t, Q.I, Q.p, Q.mode, Q.extrapolation_left,
        Q.extrapolation_right, Q.cache_parameters, Q.t_props
    )
    @test Q_rrule(2.5) ≈ Q(2.5)
    Δargs = pullback(ChainRulesCore.Tangent{typeof(Q)}(; u = Δu))
    @test Δargs[2] == Δu
    @test all(x -> x isa ChainRulesCore.NoTangent, Δargs[[1, 3:end...]])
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
        @test Δy ≈ DataInterpolations.derivative(A, 2.5) * 1.3

        y, Δy = ChainRulesCore.frule(
            (ChainRulesCore.NoTangent(), 1.3), A, 2.5
        )
        @test y ≈ A(2.5)
        @test Δy ≈ DataInterpolations.derivative(A, 2.5) * 1.3
    end
end
