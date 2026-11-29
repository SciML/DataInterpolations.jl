using DataInterpolations, BenchmarkTools
using StableRNGs

const SUITE = BenchmarkGroup()
const rng = StableRNG(123)

# Smooth 1D data
t = collect(range(0.0, 10.0, length = 200))
u = sin.(t) .+ 0.5 .* cos.(3 .* t)
t_eval = collect(range(0.05, 9.95, length = 1000))

# =============================================================================
# Construction
# =============================================================================

SUITE["construct"] = BenchmarkGroup()

SUITE["construct"]["LinearInterpolation"] = @benchmarkable LinearInterpolation($u, $t)
SUITE["construct"]["QuadraticInterpolation"] = @benchmarkable QuadraticInterpolation(
    $u, $t
)
SUITE["construct"]["CubicSpline"] = @benchmarkable CubicSpline($u, $t)
SUITE["construct"]["AkimaInterpolation"] = @benchmarkable AkimaInterpolation($u, $t)
SUITE["construct"]["PCHIPInterpolation"] = @benchmarkable PCHIPInterpolation($u, $t)
SUITE["construct"]["ConstantInterpolation"] = @benchmarkable ConstantInterpolation($u, $t)
SUITE["construct"]["LagrangeInterpolation"] = @benchmarkable LagrangeInterpolation(
    $(u[1:20]), $(t[1:20])
)

# =============================================================================
# Evaluation
# =============================================================================

SUITE["eval"] = BenchmarkGroup()

lin = LinearInterpolation(u, t)
quad = QuadraticInterpolation(u, t)
cubic = CubicSpline(u, t)
akima = AkimaInterpolation(u, t)
const_interp = ConstantInterpolation(u, t)

SUITE["eval"]["linear_scalar"] = @benchmarkable $lin(5.4321)
SUITE["eval"]["linear_vector"] = @benchmarkable $lin($t_eval)
SUITE["eval"]["quadratic_vector"] = @benchmarkable $quad($t_eval)
SUITE["eval"]["cubic_vector"] = @benchmarkable $cubic($t_eval)
SUITE["eval"]["akima_vector"] = @benchmarkable $akima($t_eval)
SUITE["eval"]["constant_vector"] = @benchmarkable $const_interp($t_eval)

hermite_knots = Int64.(0:2:398)
hermite_queries = Int64.(1:2:397)
hermite_out = zeros(length(hermite_queries))
cached_hermite = CubicHermiteSpline(
    0.0625 .* cos.(0.0625 .* hermite_knots), sin.(0.0625 .* hermite_knots),
    hermite_knots; cache_parameters = true
)
SUITE["eval"]["cached_hermite_integer_queries"] =
    @benchmarkable $cached_hermite($hermite_out, $hermite_queries)

# =============================================================================
# Derivatives
# =============================================================================

SUITE["derivative"] = BenchmarkGroup()
SUITE["derivative"]["cubic"] = @benchmarkable DataInterpolations.derivative(
    $cubic, 5.4321
)
SUITE["derivative"]["linear"] = @benchmarkable DataInterpolations.derivative(
    $lin, 5.4321
)

# =============================================================================
# Vector-valued output
# =============================================================================

SUITE["vector_valued"] = BenchmarkGroup()

umat = rand(rng, 5, 200)
lin_vv = LinearInterpolation(umat, t)
SUITE["vector_valued"]["construct"] = @benchmarkable LinearInterpolation($umat, $t)
SUITE["vector_valued"]["eval"] = @benchmarkable $lin_vv(5.4321)

integral_knots = Float64.(0:11)
integral_values = [sin(0.2 * i + 0.1 * t) for i in 1:8, t in integral_knots]
integral_slopes = [0.1 * cos(0.2 * i + 0.1 * t) for i in 1:8, t in integral_knots]
for (group, knots) in (("integral", integral_knots), ("integer_integral", Int64.(integral_knots)))
    SUITE["vector_valued"][group] = BenchmarkGroup()
    for A in (
            AkimaInterpolation(integral_values, knots),
            CubicHermiteSpline(integral_slopes, integral_values, knots),
            CubicSpline(integral_values, knots),
        )
        SUITE["vector_valued"][group][string(nameof(typeof(A)))] =
            @benchmarkable DataInterpolations.integral($A, 0.25, 10.75)
    end
end
