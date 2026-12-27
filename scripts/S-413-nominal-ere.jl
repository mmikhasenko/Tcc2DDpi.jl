# Run with julia --project=. scripts/S-413-nominal-ere.jl
using X2DDpi

const root = joinpath(@__DIR__, "..")
const nominal = joinpath(root, "results", "nominal")
const k₀ = 0.010 # GeV, scale for the dimensionless variable q = k*/k₀
const contour = (radius=0.008, n=64) # GeV, half-circle nodes

# Use the stored grids and central subtraction point for both the results and grid check.
function nominal_inputs()
    grids = readjson(joinpath(nominal, "model.json"))["ichannels"]
    fit = readjson(joinpath(root, "settings.json"))["fitresults"]
    δm = parse(Float64, first(split(fit["δm0"])))
    (; grids, model=Amplitude(Tuple(restoregrid.(grids))), δm)
end

# Invert the relativistic k3b locally, with both square roots positive at zero width.
energy(k, mass) = m2e(sqrt(mass^2 + k^2) + sqrt(mD⁰^2 + k^2))

# At the near Dalitz endpoint the two D⁰ momenta are parallel in the pion frame.
# The two πD invariants are M² and its conjugate, from the interfering propagators.
function triangle_energy(M)
    u = (M^2 - mπ⁺^2 - mD⁰^2) / (2mπ⁺)
    s = 2real(M^2) - mπ⁺^2 + 2(abs2(u) - abs(u^2 - mD⁰^2))
    m2e(sqrt(s))
end

# D(k) = A(k²) - i k B(k²). The adjacent value is D_II - 2i Δρ.
# R12 selects D*⁺D⁰. For π⁺D⁰D⁰ discontinuity includes both coincident pairs.
function evenparts(model, δm, k, mass)
    e = energy(k, mass)
    imag(e) < 0 || error("circle reaches the real dispersion cut")
    m = e2m(e)
    Δρ = sum(discontinuity(c, m, :R12) for c in model.ik)
    A = denominator_II(model, e, δm) - im * Δρ
    B = -Δρ / k3b(e, mass) # k3b selects the same rim as denominator_II
    (; A, B)
end

# One turn in q² samples both signs of k. Midpoints avoid the downward cut.
# Project A, B and the even effective-range function A/B on the same nodes.
function expansion(model, δm, radius, n, mass)
    q = [(radius / k₀) * cispi((j + 0.5) / n) for j in 0:n-1]
    samples = evenparts.(Ref(model), δm, k₀ .* q, mass)
    A, B = getproperty.(samples, :A), getproperty.(samples, :B)
    # Fourier projection gives the Taylor coefficient of q^(2j).
    project(f, j) = sum(f ./ q.^(2j)) / n
    b = [project(B, j) for j in 0:8]
    N = b[1]
    # D/N and A/B in MeV, coefficients in ascending powers of q and q² respectively.
    coefficients = ComplexF64[]
    for j in 0:3
        push!(coefficients, 1000 * project(A, j) / N, -im * 1000k₀ * b[j+1] / N)
    end
    ere = [1000 * project(A ./ B, j) for j in 0:3]
    # For B ~ log(1 - q²/z), b_j ~ const / (j z^j). Estimate k₀ √z in MeV.
    ratios = [1000k₀ * sqrt((j-1) * b[j] / (j * b[j+1])) for j in 2:8]
    (; N, coefficients, ere, ratios)
end

# Convert both normalizations of the effective range and the common scattering length.
function scattering_parameters(p)
    r_constant_fm = 2fm_times_mev * p.coefficients[3] / (1000k₀)^2
    r_even_fm = 2fm_times_mev * p.ere[2] / (1000k₀)^2
    a_fm = fm_times_mev / p.ere[1]
    (; a_fm, r_constant_fm, r_even_fm)
end

# Compare the polynomial with the model on the chosen rim at an off-contour point.
function relative_errors(model, δm, p, k, M)
    e = energy(k, M)
    d = denominator_II(model, e, δm)
    if real(k / k3b(e, M)) < 0
        d -= 2im * sum(discontinuity(c, e2m(e), :R12) for c in model.ik)
    end
    [abs(evalpoly(k / k₀, p.coefficients[1:j+1]) * p.N / (1000d) - 1) for j in (2, 4, 7)]
end

# A slope jump at a grid knot produces a logarithmic term in the dispersion integral.
# The nominal JSON stores absolute masses in GeV. Combine coincident knots first.
function nearest_kink(grids, M)
    jumps = Dict{Float64, Float64}()
    for grid in grids
        m = Float64.(grid["knots"])
        slopes = diff(Float64.(grid["coefs"])) ./ diff(m)
        for (x, jump) in zip(m[2:end-1], diff(slopes))
            jumps[x] = get(jumps, x, 0.0) + jump
        end
    end
    x = argmin(m -> abs(k3b(m2e(m), M)), filter(m -> !iszero(jumps[m]), collect(keys(jumps))))
    (; E_MeV=m2e(x), radius_MeV=1000abs(k3b(m2e(x), M)), slope_jump_per_GeV=jumps[x])
end

# Locate the pole directly and expand the same amplitude at the complex threshold.
function main()
    M = Dx_pole_const_width
    (; grids, model, δm) = nominal_inputs()
    pole = pole_position(model, δm)
    Epole_MeV = complex(pole.m_pole, pole.half_Γ_pole)
    @assert imag(Epole_MeV) < 0 && pole.invD < 1e-6
    grid_kink = nearest_kink(grids, M)
    @assert all(c -> first(branch_points(c)) ≈ M + mD⁰, model.ik)
    Etriangle = triangle_energy(M)
    ktriangle_MeV = 1000k3b(Etriangle, M)
    p = expansion(model, δm, contour.radius, contour.n, M)
    @assert isapprox(p.coefficients[1], p.ere[1]; rtol=1e-6)
    (; a_fm, r_constant_fm, r_even_fm) = scattering_parameters(p)
    @show Epole_MeV a_fm r_constant_fm r_even_fm
    @show Eᵦˣ⁺ Etriangle ktriangle_MeV abs(ktriangle_MeV)
    @show p.N p.coefficients p.ere p.ratios

    # Vary radius and discretization separately, then together.
    stability = map(((0.007, 64), (0.008, 32), (0.0085, 96))) do (radius, n)
        other = expansion(model, δm, radius, n, M)
        Δc = abs.(other.coefficients - p.coefficients)
        Δere = abs.(other.ere - p.ere)
        @assert max(maximum(Δc), maximum(Δere)) < 1e-4
        (; radius_MeV=1000radius, n, Δc, Δere)
    end
    # A logarithm gives a constant increment per decade towards the endpoint.
    endpoint = [discontinuity(first(model.ik), e2m(Etriangle - im * 10.0^(-j))) for j in 2:6]
    @show diff(endpoint)
    @assert isapprox(last(p.ratios), ktriangle_MeV; rtol=0.01)
    @assert isapprox(diff(endpoint)[end-1], diff(endpoint)[end]; rtol=0.01)
    errors = map((5, 5im, -5, 10, 15, 20, 25)) do k
        errors = relative_errors(model, δm, p, k / 1000, M)
        @show k errors
        abs(k) == 5 && @assert last(errors) < 1e-6
        (; k_MeV=k, errors)
    end
    result = (; δm_MeV=δm, Epole_MeV, a_fm, r_constant_fm, r_even_fm,
        Ebranch_MeV=Eᵦˣ⁺, Etriangle_MeV=Etriangle,
        ktriangle_MeV, triangle_radius_MeV=abs(ktriangle_MeV), grid_kink,
        k_scale_MeV=1000k₀, radius_MeV=1000contour.radius, contour.n, p.N,
        D_over_N_MeV=p.coefficients, A_over_B_MeV=p.ere,
        stability, triangle_estimates_MeV=p.ratios, endpoint,
        orders=[2, 4, 7], errors)
    writejson(joinpath(nominal, "ere-kstar.json"), result)
    return model, δm, p
end

# Scan real momenta with both signs and mark the modulus of the triangle momentum.
function plot_errors(model, δm, p, M)
    x = 4:0.25:28
    panels = map((1,-1)) do s
        y = reduce(hcat, [relative_errors(model, δm, p, s*t/1000, M) for t in x])
        fig = plot(x, transpose(y), yscale=:log10, ylim=(1e-8,1), xlim=(4,28),
            label=["order 2" "order 4" "order 7"], lw=2.5, color=[:darkorange3 :steelblue :teal],
            legend=:topleft, title=s==1 ? "Positive k*   ·   sheet II" : "Negative k*   ·   adjacent sheet",
            ylabel=s==1 ? "Relative error in D" : "", xlabel="|k*|  (MeV)", frame=:box,
            yticks=10.0 .^ (-8:2:0), xticks=4:4:28, foreground_color_legend=nothing)
        vline!(fig,[1000abs(k3b(triangle_energy(M), M))],label="triangle radius",color=:black,ls=:dash,lw=1.5)
    end
    savefig(plot(panels...,layout=(1,2),size=(950,385),margin=5Plots.mm),joinpath(root,"plots","nominal-ere.png"))
end

if abspath(PROGRAM_FILE) == @__FILE__
    model, δm, p = main()
    if "--plot" in ARGS
        using Plots
        plot_errors(model, δm, p, Dx_pole_const_width)
    end
end
