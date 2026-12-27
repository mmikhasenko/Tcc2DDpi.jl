using X2DDpi
using Test
using QuadGK
using Parameters


@testset "Break up momentum of Dˣ⁺D⁰" begin

    @test kNR(Eᵦˣ⁺) + 1 ≈ 1.0 + 0.0im
    @test k3b(Eᵦˣ⁺, Dx_pole_const_width) + 1 ≈ 1.0 + 0.0im

    @test let
        a, b = kNR.((Eᵦˣ⁺ - 1e3im * ΓDˣ⁺ / 4) .+ [-1, 1] .* 1e-6)
        abs(1 - b / a) > 1.0
    end
    @test let
        a, b = kNR.((Eᵦˣ⁺ + 1e3im * ΓDˣ⁺ / 4) .+ [-1, 1] .* 1e-6)
        abs(1 - b / a) < 1e-4
    end
    @test let
        a, b = k3b.((Eᵦˣ⁺ - 1e3im * ΓDˣ⁺ / 4) .+ [-1, 1] .* 1e-6, Dx_pole_const_width)
        abs(1 - b / a) > 1.0
    end
    @test let
        a, b = k3b.((Eᵦˣ⁺ + 1e3im * ΓDˣ⁺ / 4) .+ [-1, 1] .* 1e-6, Dx_pole_const_width)
        abs(1 - b / a) < 1e-4
    end
end


# Effective range Expansion
@testset "Circular integrals" begin
    @test circleintegral(x -> x^2, 0, 0.1) + 1 ≈ 1.0 + 0.0im
    @test circleintegral(x -> 1 / x, 0, 0.1) ≈ 1.0 + 0.0im
    @test circleintegral(x -> 1 / x, 0, 0.1) ≈ circleintegral(x -> 1 / x, 0, 0.01)
end
# 
@testset "Cauchy integrals" begin
    @test cauchyintegral(x -> x, 1, 0.1) ≈ 1.0 + 0.0im
    @test cauchyintegral′(x -> x, 0, 0.1) ≈ 1.0 + 0.0im
    @test cauchyintegral′′(x -> x^2, 0, 0.1) ≈ 2.0 + 0.0im
end


@testset "Cauchy sums" begin
    v0 = X2DDpi.cauchyintegral(x -> x^10, 2.0, 0.1)
    v1 = X2DDpi.cauchyintegral(x -> x^10, 2.0, CircularIntegral(0.1))
    v2 = X2DDpi.cauchyintegral(x -> x^10, 2.0, CircularSum(0.1, 250))
    v3 = X2DDpi.cauchyintegral(x -> x^10, 2.0, CircularSum(0.1, 6))
    # 
    @test v0 == v1
    @test v1 ≈ v2
    @test !(v3 ≈ v2)
end

circleintegral(x -> x^2, 2.0, 0.1, 1000)

@testset "Effective range Expansion" begin
    a₀_fm = -7.0 # fm
    r₀_fm = 3.0 # fm
    # 
    a⁻¹ = 1 / (a₀_fm / (1e-3 * fm_times_mev))
    r = r₀_fm / (1e-3 * fm_times_mev)
    #
    k(e) = k3b(e, Dx_pole_const_width)
    D(e) = a⁻¹ + r / 2 * k(e)^2 - 1im * k(e)
    #
    # expansion is at 
    Eᵦ = Eᵦˣ⁺
    # 
    effrangepars =
        effectiverangeexpansion(
            Δe -> D(Δe + Eᵦ),
            Δe -> k(Eᵦ + Δe),
            abs(imag(Eᵦ)) / 20)
    # 
    @unpack a_fm, r_fm = tophysicsunits(effrangepars)
    # 
    @test a_fm ≈ a₀_fm
    @test real(r_fm) ≈ r₀_fm
end

@testset "Nominal cache supports both mass and energy grids" begin
    model = readjson(joinpath(@__DIR__, "..", "results", "nominal", "model.json"))
    for entry in model["ichannels"]
        cached = interpolated(d2nt(entry))
        legacy = Dict("channel" => entry["channel"], "cutoff" => m2e(cached.cutoff),
            "knots" => m2e.(entry["knots"]), "coefs" => entry["coefs"],
            "cutoffratio" => entry["cutoffratio"])
        recovered = restoregrid(legacy)

        for m in (e2m(-0.3592), cached.cutoff + 0.001)
            @test ρ_thr(cached, m) ≈ ρ_thr(recovered, m)
        end
    end
end

include("test-mass-api.jl")
include("test-WithThrE.jl")

@testset "Nominal Tcc pole and continuation" begin
    results = joinpath(@__DIR__, "..", "results")
    model = readjson(joinpath(results, "nominal", "model.json"))
    channels = Tuple(interpolated.(model["ichannels"]))
    central(value) = parse(Float64, first(split(value)))
    fit = readjson(joinpath(@__DIR__, "..", "settings.json"))["fitresults"]
    pole = pole_position(Amplitude(channels), central(fit["δm0"]))

    # The published values are rounded MeV offsets with a signed full width.
    pole_file = joinpath(results, "archive", "nominal", "pole_default.json")
    published = readjson(pole_file)["pole_position"]["pole_sv"]
    @test pole.m_pole ≈ central(published["m_pole"]) atol = 5e-4
    @test 2 * pole.half_Γ_pole ≈ central(published["Γ_pole"]) atol = 5e-4

    # π⁺D⁰D⁰ at 100 keV to the right of the branch point. Reference from
    # master (8b3a811), summing the two separate Cuhre contours at rtol=1e-8.
    m = e2m(Eᵦˣ⁺ + 0.1)
    reference = 1.0621004533e-4 - 1.9117558338e-5im
    @test ρ_thr(first(channels), m) ≈ reference rtol = 2e-6
end
