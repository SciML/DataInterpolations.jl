using Test, DataInterpolations, ForwardDiff, Unitful

@testset "Integer arithmetic, promotion, and analytic oracles" begin
    makima(u, t; kw...) = AkimaInterpolation(u, t; modified = true, kw...)
    for cached in (false, true)
        # Linear and quadratic oracles exercise signed/unsigned differences.
        for ctor in (AkimaInterpolation, makima, PCHIPInterpolation, MonotonicMakimaInterpolation)
            A = ctor(UInt8[250, 130, 10], [0, 1, 2]; cache_parameters = cached)
            @test A(0.5) ≈ 190
            @test A(1.5) ≈ 70
        end
        A = CubicHermiteSpline([480.0, 0.0, -480.0], Int8[-120, 120, -120], [0, 1, 2]; cache_parameters = cached)
        @test A(0.5) ≈ 60
        @test DataInterpolations.derivative(A, 0.5) ≈ 240
        A = CubicHermiteSpline(UInt8[240, 0, 240], UInt8[0, 40, 80], [0, 1, 2]; cache_parameters = cached)
        @test A(0.5) ≈ 50
        # Use Int64 explicitly: this fixture also runs on 32-bit Julia.
        h = Int64(2)^32
        A = CubicHermiteSpline([0.0, 2 / h, 4 / h], [0.0, 1.0, 4.0], [0, h, 2h]; cache_parameters = cached)
        @test A(h / 2) ≈ 0.25
        @test DataInterpolations.derivative(A, h / 2) ≈ 1 / h
        for ctor in (AkimaInterpolation, makima, MonotonicMakimaInterpolation)
            A = ctor(Float16[0, 40000], Float16[0, 1]; cache_parameters = cached)
            @test A(0.5) ≈ 20000
        end
        # First segment is x^3/20 after the sign pass and square limiter.
        u, t = [0.0, 0.05, 1.0, 1.05, 1.1], [0.0, 1.0, 1.1, 2.1, 3.1]
        A = MonotonicMakimaInterpolation(u, t; cache_parameters = cached)
        @test A(0.5) ≈ 0.00625
        @test DataInterpolations.derivative(A, 0.5) ≈ 0.0375
    end

    @test PCHIPInterpolation(Bool[0, 1, 0], [0.0, 1.0, 2.0])(0.5) == 0.75
    @test CubicHermiteSpline([1.0, 1.0], Bool[0, 1], [0.0, 1.0])(0.5) == 0.5
    for T in (Int128, UInt128)
        @test PCHIPInterpolation(T[0, 1, 2], [0, 1, 2])(0.5) === 0.5
        @test CubicHermiteSpline(ones(3), T[0, 1, 2], [0, 1, 2])(0.5) === 0.5
    end
    for samples in (UInt8[3, 2], Int8[-100, 100])
        A = MonotonicMakimaInterpolation(samples, [0, 1])
        @test A(1) == samples[end]
        @test A(0.5) == (Int(first(samples)) + Int(last(samples))) / 2
    end
    # Preserve concrete Akima coefficient precision even with wider knot types.
    for ctor in (AkimaInterpolation, makima), cached in (false, true)
        A = ctor(Float32[0, 1, 4], [0.0, 1.0, 2.0]; cache_parameters = cached)
        @test eltype(A.b) === eltype(A.c) === eltype(A.d) === Float32
    end
    # Both array layouts must inspect actual values, not their abstract eltype.
    matrix = AbstractFloat[0 1 2; 0 big"1e400" big"2e400"]
    nested = [AbstractFloat[matrix[:, i]...] for i in axes(matrix, 2)]
    for u in (matrix, nested), ctor in (AkimaInterpolation, PCHIPInterpolation, MonotonicMakimaInterpolation)
        @test ctor(u, [0, 1, 2])(0.5) ≈ BigFloat[0.5, big"5e399"]
    end
    @test PCHIPInterpolation(matrix, [0, 1, 2]; cache_parameters = true)(0.5) ≈ BigFloat[0.5, big"5e399"]
    @test only(CubicHermiteSpline(reshape([-120.0, -120, -120], 1, :), reshape(UInt8[250, 130, 10], 1, :), [0, 1, 2])(0.5)) ≈ 190
    @test AkimaInterpolation(BigFloat[1, 3], BigFloat[0, 3])(big"1.5") ≈ 2

    u, t = [0.0, 0.05, 1.0, 1.05, 1.1], [0.0, 1.0, 1.1, 2.1, 3.1]
    @test ForwardDiff.gradient(tt -> MonotonicMakimaInterpolation(u, tt)(0.5), t) ≈ [-0.01875, -0.01875, 0, 0, 0]
    @test MonotonicMakimaInterpolation(u .* u"m", t .* u"s")(0.5u"s") ≈ 0.00625u"m"

    # Fixed Float32/Float64 references preserve the original arithmetic order.
    for (T, slopes, coefficients) in (
            (Float32, Float32[0.35000002, 0.2076923, 0.04999997], (0.20000002f0, -0.100000024f0)),
            (Float64, [0.3500000000000001, 0.20769230769230768, 0.0499999999999999], (0.20000000000000004, -0.10000000000000003)),
        )
        u, t = T[0.1, 0.4, 0.7], T[1, 2, 4]
        @test isequal(DataInterpolations.du_PCHIP(u, t), slopes)
        @test isequal(DataInterpolations.get_parameters(CubicHermiteSpline(u, u, t), 1), coefficients)
    end
end

@testset "Hermite integer-knot promotion" begin
    for cached in (false, true)
        for T in (Int32, Int64)
            A = CubicHermiteSpline(
                Rational{T}[0, 2 // 3], Rational{T}[0, 1], T[0, 3];
                cache_parameters = cached
            )
            @test A(1 // 1) == 1 // 9
            @test A(1 // 1) isa Rational
            @test DataInterpolations.derivative(A, 1 // 1) == 2 // 9
            @test DataInterpolations.derivative(A, 1 // 1) isa Rational
        end
        A = CubicHermiteSpline(Float32[0, 2 / 3], Float32[0, 1], [0, 3]; cache_parameters = cached)
        @test A(Float32(1)) isa Float32
        @test A(Float32(1)) ≈ Float32(1 / 9)
    end
end

@testset "Mixed precision makima agreement" begin
    u, t = Float16[1, 2, 3], [0.0, 3.0, 6.0]
    for cached in (false, true)
        A = MonotonicMakimaInterpolation(u, t; cache_parameters = cached)
        B = AkimaInterpolation(u, t; modified = true, cache_parameters = cached)
        @test A(5) ≈ B(5) rtol = eps(Float16)
    end
end


@testset "Knot promotion and exact Akima coefficients" begin
    makima(u, t; kw...) = AkimaInterpolation(u, t; modified = true, kw...)
    hermite(u, t; kw...) = CubicHermiteSpline(zero.(u), u, t; kw...)
    for cached in (false, true)
        for ctor in (AkimaInterpolation, makima, MonotonicMakimaInterpolation, PCHIPInterpolation, hermite),
                u in (Float32[0, 1, 4], Float32[0 1 4; 0 1 4], [Float32[v, v] for v in (0, 1, 4)])
            A = ctor(u, [0, 1, 2]; cache_parameters = cached)
            for q in (0, 1, 2, 0.0, 1.0, 2.0, 0.001, 1.001)
                T = q isa Integer ? Float32 : Float64
                @test eltype(DataInterpolations.derivative(A, q)) === T
                @test eltype(A(q)) === T
            end
        end
        for u in (
                [0 // 1, 1 // 1, 4 // 1, 9 // 1],
                [0 // 1 1 // 1 4 // 1 9 // 1; 0 // 1 1 // 1 4 // 1 9 // 1],
                [[v, v] for v in (0 // 1, 1 // 1, 4 // 1, 9 // 1)],
            )
            A = AkimaInterpolation(u, [0, 3, 6, 9]; cache_parameters = cached)
            @test all(==(1 // 9), A(1))
            @test all(==(1 // 9000000), A(1 // 1000))
            @test all(==(1 // 4500), DataInterpolations.derivative(A, 1 // 1000))
        end
    end
end

@testset "Finite Float16 Akima weighted slopes" begin
    s = Float16[0, 0, -16000, 18000, -15000, 18500, 0, 0]
    samples = Float16.(cumsum([0; s]))
    knots = Float16.(0:8)
    for cached in (false, true),
            layout in (identity, u -> permutedims(hcat(u, u)), u -> [[v, v] for v in u])
        A = AkimaInterpolation(layout(samples), knots; cache_parameters = cached)
        reference = AkimaInterpolation(layout(Float64.(samples)), Float64.(knots))
        @test A.b ≈ reference.b rtol = sqrt(eps(Float16))
    end
    for cached in (false, true),
            layout in (identity, u -> permutedims(hcat(u, u)), u -> [[v, v] for v in u])
        A = AkimaInterpolation(
            layout(Float16[-52, -36, 0, 36, 52]),
            Float16.(0:4) ./ Float16(1024); cache_parameters = cached
        )
        @test all(==(36864), DataInterpolations.derivative(A, Float16(2 / 1024)))
        @test all(==(18), A(2.5 / 1024))
        # The outer segments overflow; Dual knot queries into them keep the
        # stored slope as their value.
        B = AkimaInterpolation(
            layout(Float16[-52, -36, 0, 36, 52]),
            Float16.(0:4) ./ Float16(1024); tol = 0.5, cache_parameters = cached
        )
        for (knot, direction) in ((1, -1), (3, 1))
            k = Float16(knot / 1024)
            dual = DataInterpolations.derivative(B, ForwardDiff.Dual{:knot}(k, Float16(direction)))
            @test all(==(36864), ForwardDiff.value.(dual))
        end
    end
end

@testset "Exact small-rational Akima cutoffs" begin
    # `Rational{I}(1.0e-9)` has a denominator near `typemax(I)`, so the cutoff
    # used to overflow for makima on small rational tables. For Int8 and Int16,
    # `rationalize(I, 1.0e-9) == 0`, and classic Akima weights stay in that type,
    # so the cutoff is zero and must never be divided by.
    makima(u, t; kw...) = AkimaInterpolation(u, t; modified = true, kw...)
    # Exact (value, derivative) at t = 3//2 for Akima, makima and MonotonicMakima.
    k3 = ((9 // 8, 3 // 1), (369 // 320, 519 // 160), (81 // 80, 141 // 40))
    cases = (
        (Rational{Int8}, 3, k3),
        (Rational{Int16}, 3, k3),
        (Rational{Int32}, 3, k3),
        (Rational{Int64}, 2, ((3 // 4, 2 // 1), (123 // 160, 173 // 80), (27 // 40, 47 // 20))),
    )
    for (T, k, expected) in cases, cached in (false, true),
            layout in (identity, u -> permutedims(hcat(u, u)), u -> [[v, v] for v in u])
        for (ctor, (value, slope)) in zip((AkimaInterpolation, makima, MonotonicMakimaInterpolation), expected)
            A = ctor(layout(T[0, 0, k]), [0, 1, 2]; cache_parameters = cached)
            @test all(==(value), A(3 // 2))
            @test all(x -> x isa Rational, A(3 // 2))
            @test all(==(slope), DataInterpolations.derivative(A, 3 // 2))
            @test all(x -> x isa Rational, DataInterpolations.derivative(A, 3 // 2))
        end
    end
    # With a zero cutoff, zero weights still give the default slope and positive
    # weights the weighted slope; knot 6 has equal weights (weighted == default).
    for T in (Rational{Int8}, Rational{Int16}), cached in (false, true)
        A = AkimaInterpolation(T[0, 0, 0, 0, 1, 4], 0:5; cache_parameters = cached)
        @test A.b == [0, 0, 0, 0, 5 // 3, 4]
        @test A(9 // 2) == 53 // 24
    end
    # Zero cutoffs also from a tiny `tol` (1.0e-30 rounds to 0 in Int64). On this
    # quadratic every weighted Akima slope equals its default slope.
    for (T, options) in (
                (Rational{Int8}, (;)), (Rational{Int16}, (;)), (Rational{Int64}, (; tol = 1.0e-30)),
            ),
            cached in (false, true)
        A = AkimaInterpolation(T[0, 1, 4, 9, 16], 0:4; cache_parameters = cached, options...)
        @test A.b == [0, 2, 4, 6, 8]
        @test A(3 // 2) == 9 // 4
        @test DataInterpolations.derivative(A, 3 // 2) == 3
        A = makima(T[0, 1, 4, 9, 16], 0:4; cache_parameters = cached, options...)
        @test A.b == [0, 3 // 2, 11 // 3, 23 // 4, 39 // 5]
        @test A(3 // 2) == 107 // 48
        @test DataInterpolations.derivative(A, 3 // 2) == 77 // 24
    end
end

@testset "Rational Akima blends only inside the cutoff band" begin
    function slopes(u, t, modified)
        b, m = similar(u), similar(u, length(u) + 3)
        DataInterpolations._akima_slopes!(b, m, u, t, Val(modified))
        return b
    end
    # Computing the band blend for every knot overflowed although the selected
    # slopes fit. The segment coefficients of this table do not fit Rational{Int32},
    # so check its knot slopes directly.
    u = [0, 0, 1, 40002, 80006]
    b = [-1 // 2, 1 // 40001, 10001, 1600280003 // 40003, 80011 // 2]
    @test slopes(Rational{Int32}.(u), 0:4, false) == b
    for cached in (false, true)
        A = AkimaInterpolation(Rational{Int64}.(u), 0:4; cache_parameters = cached)
        @test A.b == b
        @test A.c == [40000 // 40001, -399930000 // 40001, 2400060000 // 40003, -119973 // 80006]
        @test A.d == [-39999 // 80002, 399970000 // 40001, -1199970000 // 40003, 119991 // 80006]
        @test A(3 // 2) == -99972499 // 80002
        @test DataInterpolations.derivative(A, 3 // 2) == -99952499 // 40001
    end
    # makima with K = 232810102, M = K + 475844027: b = [-3K/8, 3K²/(3M + 4K),
    # K(2M + 3K)/(5M + 6K), -(13M² + 10KM + K²)/(10M + 6K)].
    u = Rational{Int64}[0, 0, 232810102, -475844027]
    @test slopes(u, 0:3, true) == [
        -349215153 // 4, 162601630779751212 // 3057202795,
        164188436963391176 // 1646710419, -8232497713279094317 // 8483401902,
    ]
    for cached in (false, true)
        u = Rational{Int32}[0, 0, 1, 3935]
        A = AkimaInterpolation(u, 0:3; cache_parameters = cached)
        @test A.b == [-1 // 2, 1 // 3934, 7867 // 3934, 11801 // 2]
        @test A(3 // 2) == 3935 // 15736
        @test DataInterpolations.derivative(A, 3 // 2) == 1
        @test A(5 // 2) == 9683049 // 7868
        @test DataInterpolations.derivative(A, 5 // 2) == 34818851 // 7868
        # makima slopes [-3//8, 3//11804, 31469//19670, 201153289//39334] after the
        # sign pass: [0, 0, 31469//19670, 201153289//39334].
        A = MonotonicMakimaInterpolation(u, 0:3; cache_parameters = cached)
        @test A(3 // 2) == 47211 // 157360
        @test DataInterpolations.derivative(A, 3 // 2) == 86551 // 78680
    end
    # Knot 3 of [0, 0, 0, 0, 1, 1 + B] has weight 1 and the largest weight is
    # 2(B - 1), so the cutoff is (B - 1) / 5 * 10^-8. B = 750000001 puts knot 3
    # inside the band with λ = 1/3 between the default 1/2 and the weighted 0;
    # B = 500000001 and 1000000001 hit the band's upper and lower edges. `B` is an
    # Int64 so that `3B - 1` cannot overflow a 32-bit `Int`.
    for (B, b3) in ((Int64(750000001), 1 // 3), (Int64(500000001), 0 // 1), (Int64(1000000001), 1 // 2)),
            cached in (false, true)
        A = AkimaInterpolation(Rational{Int64}[0, 0, 0, 0, 1, 1 + B], 0:5; cache_parameters = cached)
        @test A.b == [0, 0, b3, 0, (2B - 1) // B, (3B - 1) // 2]
        @test DataInterpolations.derivative(A, 2 // 1) == b3
        @test A(5 // 2) == b3 / 8
        @test DataInterpolations.derivative(A, 5 // 2) == -b3 / 4
    end
    # The branch-free float kernel blends in the band too.
    @test AkimaInterpolation(Float64[0, 0, 0, 0, 1, 750000002], 0:5).b[3] ≈ 1 / 3
end

@testset "Rational Akima tolerances" begin
    # Weights in the blend band, and tolerances given in other number types. For
    # Rational{Int32}, `1.0e-12` and `1 // 10^12` approximate to a zero cutoff; `3.0e9`
    # and `Inf` reach `1 // 0`, selecting the secant mean everywhere.
    u, t = [0, 1, 3, 3, 4, 7, 7, 8], 0:7
    for T in (Rational{Int32}, Rational{Int64}), modified in (false, true),
            tol in (1 // 2, 0.5, 1, 1.0e-12, 1 // Int64(10)^12, 0.123456789123, 3.0e9, Inf),
            samples in (u, fill(5, 8))
        A = AkimaInterpolation(T.(samples), t; modified, tol)
        reference = AkimaInterpolation(float.(samples), t; modified, tol = float(tol))
        @test eltype(A.b) === T
        @test A.b ≈ reference.b
    end
end

@testset "Affine Float16 knot second derivatives" begin
    # Gaps of 2^15 make `2 * wj` overflow Float16, so multiply `d` before doubling.
    knots = Float16[-32768, 0, 32768]
    layouts = (identity, u -> permutedims(hcat(u, u)), u -> [[v, v] for v in u])
    for modified in (false, true), cached in (false, true), layout in layouts
        A = AkimaInterpolation(layout(knots), knots; modified, cache_parameters = cached)
        for x in knots
            @test all(iszero, DataInterpolations.derivative(A, x, 2))
            @test all(==(Float16(1)), DataInterpolations.derivative(A, x))
        end
    end
end
