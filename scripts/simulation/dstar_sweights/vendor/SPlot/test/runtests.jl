using LinearAlgebra
using Random
using SPlot
using Test

normal_pdf(x, μ, σ) = exp(-0.5 * ((x - μ) / σ)^2) / (σ * sqrt(2π))

@testset "component matrix adapters" begin
    cache = [(1.0, 2.0, 3.0), (4.0, 5.0, 6.0)]
    @test component_matrix(cache) == [1.0 2.0 3.0; 4.0 5.0 6.0]

    xs = [1.0, 2.0, 3.0]
    one_d = component_matrix((x -> x, x -> x^2), xs)
    @test one_d == [1.0 1.0; 2.0 4.0; 3.0 9.0]

    tuple_obs = ([1.0, 2.0], [3.0, 4.0])
    two_d = component_matrix(((x, y) -> x + y, (x, y) -> x * y), tuple_obs)
    @test two_d == [4.0 3.0; 6.0 8.0]

    matrix_obs = [1.0 3.0; 2.0 4.0]
    from_rows = component_matrix((v -> v[1] + v[2], v -> v[1] * v[2]), matrix_obs)
    @test from_rows == [4.0 3.0; 6.0 8.0]
end

@testset "event-level sWeights for fixed-shape fit" begin
    Random.seed!(1729)
    n_signal = 900
    n_background = 1100
    x = vcat(randn(n_signal), 3 .+ 1.4 .* randn(n_background))
    pdf_values = component_matrix((x -> normal_pdf(x, 0.0, 1.0), x -> normal_pdf(x, 3.0, 1.4)), x)

    fit = fit_yields(pdf_values; initial = [800.0, 1200.0], tolerance = 1e-8)
    @test fit.converged
    @test isapprox(sum(fit.yields), length(x); rtol = 1e-8)

    result = sweights(fit.yields, pdf_values; names = [:signal, :background])
    @test size(result.weights) == (length(x), 2)
    @test size(result.covariance) == (2, 2)
    @test result.solver in (:cholesky, :inv, :pinv)
    @test isapprox(sum(result[:signal]), result.yields[1]; atol = 1e-5)
    @test isapprox(sum(result[:background]), result.yields[2]; atol = 1e-5)
    @test validate_sweights(result; atol = 1e-5, check_scores = true)
end

@testset "ND convenience API" begin
    xs = range(-2.0, 2.0; length = 20)
    ys = range(-1.0, 3.0; length = 20)
    zs = range(0.0, 4.0; length = 20)
    pdfs = (
        (x, y, z) -> normal_pdf(x, 0, 1) * normal_pdf(y, 0, 1) * normal_pdf(z, 1, 1),
        (x, y, z) -> normal_pdf(x, 1, 1) * normal_pdf(y, 2, 1) * normal_pdf(z, 3, 1),
    )
    result = sweights([10.0, 10.0], pdfs, (collect(xs), collect(ys), collect(zs)); names = [:a, :b])
    @test size(result.weights) == (20, 2)
    @test result.names == [:a, :b]
end

@testset "singular and zero-density handling" begin
    pdf_values = [1.0 1.0; 2.0 2.0; 3.0 3.0]
    result = sweights([1.5, 1.5], pdf_values; solver = :auto)
    @test result.solver == :pinv
    @test all(isfinite, result.weights)

    with_zero = [0.0 0.0; 1.0 0.2; 0.2 1.0]
    skipped = sweights([1.0, 1.0], with_zero)
    @test skipped.diagnostics.zero_total_events == 1
    @test skipped.weights[1, :] == [0.0, 0.0]
    @test_throws ArgumentError sweights([1.0, 1.0], with_zero; on_zero_total = :error)
end

@testset "input validation" begin
    @test_throws DimensionMismatch sweights([1.0], [1.0 2.0])
    @test_throws ArgumentError sweights([-1.0, 2.0], [1.0 2.0])
    @test_throws ArgumentError sweights([1.0, 2.0], [1.0 -2.0])
    @test_throws ArgumentError sweights([1.0, 2.0], [1.0 2.0]; names = [:x, :x])
end
