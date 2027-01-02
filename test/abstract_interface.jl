using DataInterpolations, Test
using FindFirstFunctions, OffsetArrays

struct GenericTestInterpolation <: DataInterpolations.AbstractInterpolation{Float64}
    u::Vector{Float64}
    t::Vector{Float64}
    I::Vector{Float64}
    iguesser
    extrapolation_left::DataInterpolations.ExtrapolationType.T
    extrapolation_right::DataInterpolations.ExtrapolationType.T
    kind::FindFirstFunctions.StrategyKind
    t_props::FindFirstFunctions.SearchProperties
    cache_parameters::Bool
end

# The contract test supplies only the developer hooks. All assertions below exercise the
# public generic evaluation, derivative, integral, and shape interfaces.
function DataInterpolations._interpolate(
        ::GenericTestInterpolation, t::Number, ::Any
    )
    return 2t
end

function DataInterpolations._derivative(
        ::GenericTestInterpolation, ::Number, ::Any
    )
    return 2.0
end

function DataInterpolations._integral(
        ::GenericTestInterpolation, ::Integer, t1::Number, t2::Number
    )
    return 2 * (t2 - t1)
end

@testset "AbstractInterpolation contract" begin
    t = [0.0, 1.0, 2.0]
    t_props = FindFirstFunctions.SearchProperties(t)
    A = GenericTestInterpolation(
        [0.0, 2.0, 4.0], t, Float64[], FindFirstFunctions.Guesser(t),
        DataInterpolations.ExtrapolationType.None,
        DataInterpolations.ExtrapolationType.None,
        FindFirstFunctions.Auto(t, t_props).kind, t_props, false,
    )

    @test A isa DataInterpolations.AbstractInterpolation
    @test A(0.5) == 1.0
    @test A([0.5, 1.5]) == [1.0, 3.0]

    out = zeros(2)
    @test A(out, [0.5, 1.5]) === out
    @test out == [1.0, 3.0]

    @test DataInterpolations.derivative(A, 0.5) == 2.0
    @test DataInterpolations.derivative(A, 0.5, 2) == 0.0
    @test DataInterpolations.integral(A, 1.5) == 3.0
    @test DataInterpolations.integral(A, 0.5, 1.5) == 2.0

    @test DataInterpolations.output_dim(A) == 0
    @test DataInterpolations.output_size(A) == ()
end

struct SampleTestInterpolation{U} <: DataInterpolations.AbstractInterpolation{Float64}
    u::U
    t::Vector{Float64}
    I::Vector{Float64}
    iguesser
    extrapolation_left::DataInterpolations.ExtrapolationType.T
    extrapolation_right::DataInterpolations.ExtrapolationType.T
    kind::FindFirstFunctions.StrategyKind
    t_props::FindFirstFunctions.SearchProperties
    cache_parameters::Bool
end

DataInterpolations._interpolate(::SampleTestInterpolation, t::Number, ::Any) = t^2
DataInterpolations._derivative(::SampleTestInterpolation, t::Number, ::Any) = 2t

@testset "extrapolation with $name" for (name, u) in (
        "offset sample axes" => OffsetArray([0.0, 1.0, 9.0], -4:-2),
        "fewer samples than knots" => [0.0, 9.0],
    )
    t = [0.0, 1.0, 3.0]
    t_props = FindFirstFunctions.SearchProperties(t)
    test_interpolation(extrapolation) = SampleTestInterpolation(
        u, t, Float64[], FindFirstFunctions.Guesser(t), extrapolation, extrapolation,
        FindFirstFunctions.Auto(t, t_props).kind, t_props, false,
    )

    A = test_interpolation(ExtrapolationType.Constant)
    for (t_eval, value) in ((-1.0, 0.0), (4.0, 9.0)), order in (1, 2)
        @test A(t_eval) == value
        @test DataInterpolations.derivative(A, t_eval, order) === 0.0
    end

    A = test_interpolation(ExtrapolationType.Linear)
    for (t_eval, value, slope) in ((-1.0, 0.0, 0.0), (4.0, 15.0, 6.0))
        @test A(t_eval) == value
        @test DataInterpolations.derivative(A, t_eval) == slope
        @test DataInterpolations.derivative(A, t_eval, 2) === 0.0
    end
end
