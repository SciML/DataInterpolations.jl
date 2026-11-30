using Test, DataInterpolations

# Analytic linear/quadratic curves check the values independently of a second
# implementation, and exercise the parameter cache in every data layout.
@testset "PCHIP and Hermite arithmetic regressions" begin
    layouts = (
        identity,
        u -> permutedims(hcat(u, u)),
        u -> [[x, x] for x in u],
    )
    expected(layout, x) = layout === identity ? x : [x, x]
    for cached in (false, true), layout in layouts
        t = [0.0, 1.0, 2.0]
        u = layout(UInt8[250, 130, 10])
        for A in (
                PCHIPInterpolation(u, t; cache_parameters = cached),
                CubicHermiteSpline(layout(fill(-120.0, 3)), u, t; cache_parameters = cached),
            )
            @test A(0.5) ≈ expected(layout, 190.0)
            @test A(1.5) ≈ expected(layout, 70.0)
            @test DataInterpolations.derivative(A, 0.5) ≈ expected(layout, -120.0)
        end

        # The two Int8 differences are +240 and -240, outside Int8's range.
        u = layout(Int8[-120, 120, -120])
        for A in (
                PCHIPInterpolation(u, t; cache_parameters = cached),
                CubicHermiteSpline(layout([480.0, 0.0, -480.0]), u, t; cache_parameters = cached),
            )
            @test A(0.5) ≈ expected(layout, 60.0)
            @test A(1.5) ≈ expected(layout, 60.0)
            @test DataInterpolations.derivative(A, 0.5) ≈ expected(layout, 240.0)
        end

        # Endpoint derivatives also need widening before their difference.
        A = CubicHermiteSpline(
            layout(UInt8[240, 0, 240]), layout(UInt8[0, 40, 80]), t;
            cache_parameters = cached
        )
        @test A(0.5) ≈ expected(layout, 50.0)
        @test A(1.5) ≈ expected(layout, 30.0)
        @test DataInterpolations.derivative(A, 0.5) ≈ expected(layout, 0.0) atol = 1.0e-12

        # h^2 overflows Int64, but the normalized quadratic is representable.
        h = 2^32
        A = CubicHermiteSpline(
            layout([0.0, 2 / h, 4 / h]), layout([0.0, 1.0, 4.0]), [0, h, 2h];
            cache_parameters = cached
        )
        @test A(h / 2) ≈ expected(layout, 0.25)
        @test A(3h / 2) ≈ expected(layout, 2.25)
        @test DataInterpolations.derivative(A, h / 2) ≈ expected(layout, 1 / h)
    end

    @testset "Ordinary floating arithmetic retains its rounding" begin
        for (T, slopes, coefficients) in (
                (Float32, Float32[0.35000002, 0.2076923, 0.04999997], (0.20000002f0, -0.100000024f0)),
                (Float64, [0.3500000000000001, 0.20769230769230768, 0.0499999999999999], (0.20000000000000004, -0.10000000000000003)),
            )
            u = T[0.1, 0.4, 0.7]
            t = T[1, 2, 4]
            # Fixed reference values from the original arithmetic order.
            @test isequal(DataInterpolations.du_PCHIP(u, t), slopes)
            for cached in (false, true)
                A = CubicHermiteSpline(u, u, t; cache_parameters = cached)
                @test isequal(DataInterpolations.get_parameters(A, 1), coefficients)
            end
        end
    end

    @testset "Abstract declared element types retain BigFloat values" begin
        # Put Float64 values first, so inspecting only the first component fails.
        u_matrix = AbstractFloat[0 1 2; 0 big"1e400" big"2e400"]
        u_vectors = [AbstractFloat[u_matrix[:, i]...] for i in axes(u_matrix, 2)]
        for cached in (false, true), u in (u_matrix, u_vectors)
            A = PCHIPInterpolation(u, [0.0, 1.0, 2.0]; cache_parameters = cached)
            slope = u isa AbstractMatrix ? A.du[2, 2] : A.du[2][2]
            @test slope isa BigFloat
            @test isfinite(slope)
            @test slope ≈ big"1e400"
            @test A(0.5) ≈ BigFloat[0.5, big"5e399"]
            @test DataInterpolations.derivative(A, 0.5) ≈ BigFloat[1, big"1e400"]
        end
    end

    @testset "Finite slopes survive risky PCHIP intermediates" begin
        # Huge weights, huge reciprocals, and underflowing reciprocal terms.
        for (u, t, slope) in (
                ([0.0, 4.0e307, 8.0e307], [0.0, 8.0e307, 1.6e308], 0.5),
                ([0.0, 1.0, 2.0], [0.0, 1.0e-308, 2.0e-308], 1.0e308),
                ([0.0, 1.0e-310, 2.0e-310], [0.0, 1.0, 2.0], 1.0e-310),
            )
            du = DataInterpolations.du_PCHIP(u, t)
            @test all(isfinite, du)
            @test all(d -> isapprox(d, slope; rtol = 1.0e-12), du)
        end
        # Large floating spacing requires the same square-overflow fallback as
        # integer spacing. Test coefficients because evaluating t^2 also overflows.
        h = 1.0e155
        for cached in (false, true)
            A = CubicHermiteSpline([0.0, 2 / h, 4 / h], [0.0, 1.0, 4.0], [0.0, h, 2h]; cache_parameters = cached)
            c₁, c₂ = DataInterpolations.get_parameters(A, 1)
            @test c₁ ≈ 1 / h / h
            @test iszero(c₂)
        end
    end
end
