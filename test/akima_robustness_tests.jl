using Test, DataInterpolations, ForwardDiff, Symbolics, Unitful

@testset "Akima arithmetic and independent oracles" begin
    shapes = (identity, x -> reshape(x, 1, :), x -> [[v] for v in x])
    scalar(x::Number) = x
    scalar(x) = only(x)
    for cache in (false, true), shape in shapes
        for ctor in (
                AkimaInterpolation,
                (u, t; kwargs...) -> AkimaInterpolation(u, t; modified = true, kwargs...),
                MonotonicMakimaInterpolation,
            )
            for u in (UInt8[3, 2], Int8[-100, 100], Float16[0, 40000])
                A = ctor(shape(u), [0, 1]; cache_parameters = cache)
                @test scalar(A(0)) == first(u)
                @test scalar(A(1)) == last(u)
                @test scalar(A(0.5)) ≈ (Float64(first(u)) + Float64(last(u))) / 2
            end
            A = ctor(shape([0.0, 1.0]), Int64[0, 4294967296]; cache_parameters = cache)
            @test scalar(A(2147483648.0)) == 0.5
            # The subtraction overflows, but division by the spacing makes the
            # secant finite. The affine midpoint is exactly zero.
            A = ctor(shape([-1.0e308, 1.0e308]), [0.0, 2.0]; cache_parameters = cache)
            @test scalar(A(1.0)) == 0.0
            A = ctor(shape(UInt8[250, 130, 10]), [0, 1, 2]; cache_parameters = cache)
            @test scalar(A(0.5)) ≈ 190
            @test scalar(A(1.5)) ≈ 70
            A = ctor(
                shape(BigFloat[1, 3]), BigFloat[0, 3];
                cache_parameters = cache, extrapolation = ExtrapolationType.Extension
            )
            @test scalar(A(big"1.5")) ≈ 2
            @test scalar(DataInterpolations.derivative(A, big"1.5")) ≈ BigFloat(2) / 3
            @test scalar(A(big"-3")) ≈ -1
        end

        # The first segment is x^3/20 after the sign pass and square limiter.
        u, t = [0.0, 0.05, 1.0, 1.05, 1.1], [0.0, 1.0, 1.1, 2.1, 3.1]
        A = MonotonicMakimaInterpolation(shape(u), t; cache_parameters = cache)
        @test scalar(A(0.5)) ≈ 0.00625
        @test scalar(DataInterpolations.derivative(A, 0.5)) ≈ 0.0375
        g = ForwardDiff.gradient(
            tt -> scalar(MonotonicMakimaInterpolation(shape(u), tt; cache_parameters = cache)(0.5)), t
        )
        @test g ≈ [-0.01875, -0.01875, 0, 0, 0]
        Au = MonotonicMakimaInterpolation(shape(u .* u"m"), t .* u"s"; cache_parameters = cache)
        @test scalar(Au(0.5u"s")) ≈ 0.00625u"m"
    end

    @testset "Finite Hermite coefficients after a large slope" begin
        # Makima's first slope is 1.3h/2. Multiplying it by the spacing
        # overflows, although both Hermite coefficients and the midpoint fit.
        h = 1.5e308
        for cache in (false, true), shape in shapes
            A = MonotonicMakimaInterpolation(shape([0.0, h, h, h]), [0.0, 2.0, 4.0, 6.0]; cache_parameters = cache)
            @test scalar(A(1.0)) / h ≈ 0.6625
            H = CubicHermiteSpline(shape([(h / 2) * 1.3, 0, 0, 0]), shape([0.0, h, h, h]), [0.0, 2.0, 4.0, 6.0]; cache_parameters = cache)
            @test scalar(H(1.0)) / h ≈ 0.6625
        end
    end

    @testset "Wide exponent ranges and AD share the guards" begin
        for cache in (false, true), shape in shapes
            A = MonotonicMakimaInterpolation(shape([0.0, 1.0e-200, 4.0e307, 8.0e307]), [0.0, 1.0, 2.0, 3.0]; cache_parameters = cache)
            @test scalar(A(0.5)) ≈ 1.25e-201
            for ctor in (AkimaInterpolation, MonotonicMakimaInterpolation)
                A = ctor(shape([0.0, 1.0e-200, 2.0e-200, 3.0e-200, 4.0e-200, 4.0e307, 8.0e307]), collect(0.0:6.0); cache_parameters = cache)
                @test scalar(A(0.5)) ≈ 5.0e-201
            end
            f(a) = scalar(PCHIPInterpolation(shape(a .* [0.0, 8.0e307, 1.6e308]), [0.0, 1.0, 2.0]; cache_parameters = cache)(0.5))
            @test f(1.0) ≈ 4.0e307
            @test ForwardDiff.derivative(f, 1.0) ≈ 4.0e307
        end
    end

    @testset "Affine AD at degenerate weights" begin
        t = collect(1.0:6.0)
        for cache in (false, true), shape in shapes,
                ctor in (
                    AkimaInterpolation,
                    (u, t; kwargs...) -> AkimaInterpolation(u, t; modified = true, kwargs...),
                    MonotonicMakimaInterpolation,
                )
            f(a) = scalar(
                DataInterpolations.derivative(
                    ctor(shape(a .* t), t; cache_parameters = cache), 3.0
                )
            )
            @test f(0.25) ≈ 0.25
            @test ForwardDiff.derivative(f, 0.0) ≈ 1.0
            # A quadratic perturbation of affine data has sensitivity q^2.
            q(a) = scalar(ctor(shape(t .+ a .* t .^ 2), t; cache_parameters = cache)(2.25))
            @test ForwardDiff.derivative(q, 0.0) ≈ 5.0625
        end
    end

    @testset "AD through dimensioned slopes" begin
        t = collect(1.0:6.0)
        for cache in (false, true), shape in shapes
            f(a) = ustrip(
                scalar(
                    DataInterpolations.derivative(
                        MonotonicMakimaInterpolation(shape((a .* t) .* u"m"), t .* u"s"; cache_parameters = cache), 3.0u"s"
                    )
                )
            )
            @test ForwardDiff.derivative(f, 0.0) ≈ 1.0
        end
    end

    @testset "Abstract arrays preserve actual sample precision" begin
        matrix = AbstractFloat[0 1 2; 0 big"1e400" big"2e400"]
        nested = [AbstractFloat[matrix[:, i]...] for i in axes(matrix, 2)]
        for cache in (false, true), u in (matrix, nested),
                ctor in (AkimaInterpolation, MonotonicMakimaInterpolation)
            A = ctor(u, [0, 1, 2]; cache_parameters = cache)
            @test A(0.5) ≈ BigFloat[0.5, big"5e399"]
        end
    end

    # Folding must invoke the guarded numerical weighted sum and limiter, rather
    # than expanding products or ratios that overflow before cancellation.
    @variables akima_samples[1:4]
    for cache in (false, true)
        A = MonotonicMakimaInterpolation(collect(akima_samples), [0.0, 1.0, 2.0, 3.0]; cache_parameters = cache)
        value = Symbolics.substitute(A(0.5), Dict(akima_samples => [0.0, 1.0e-200, 1.0e200, 2.0e200]); fold = Val(true))
        @test Symbolics.value(value) ≈ 1.25e-201
    end
    for cache in (false, true),
            ctor in (
                (u, t; kwargs...) -> AkimaInterpolation(u, t; modified = true, kwargs...),
                MonotonicMakimaInterpolation,
            )
        # The first Makima slope is 1.3h and the next is zero, so the midpoint is
        # (1/2 + 1.3/8)h. Forming the unscaled outer weight overflows before halving.
        A = ctor(collect(akima_samples), [0.0, 1.0, 2.0, 3.0]; cache_parameters = cache)
        value = Symbolics.substitute(A(0.5), Dict(akima_samples => [0.0, 4.0e307, 4.0e307, 4.0e307]); fold = Val(true))
        @test Symbolics.value(value) ≈ 2.65e307
    end

    for cache in (false, true)
        A = MonotonicMakimaInterpolation(collect(akima_samples), [0.0, 2.0, 4.0, 6.0]; cache_parameters = cache)
        value = Symbolics.substitute(A(1.0), Dict(akima_samples => [0.0, 1.5e308, 1.5e308, 1.5e308]); fold = Val(true))
        @test Symbolics.value(value) / 1.5e308 ≈ 0.6625
    end

    for cache in (false, true), (modified, expected) in ((false, 5.5e307), (true, 5.3e307))
        A = AkimaInterpolation(collect(akima_samples), [0.0, 1.0, 2.0, 3.0]; modified, cache_parameters = cache)
        value = Symbolics.substitute(A(0.5), Dict(akima_samples => [0.0, 8.0e307, 8.0e307, 8.0e307]); fold = Val(true))
        @test Symbolics.value(value) ≈ expected
    end

    @variables pchip_samples[1:3]
    for cache in (false, true)
        P = PCHIPInterpolation(collect(pchip_samples), [0.0, 1.0, 2.0]; cache_parameters = cache)
        # Affine data with finite slopes but overflowing unscaled endpoint products.
        value = Symbolics.substitute(P(0.5), Dict(pchip_samples => [0.0, 8.0e307, 1.6e308]); fold = Val(true))
        @test Symbolics.value(value) ≈ 4.0e307
    end

end
