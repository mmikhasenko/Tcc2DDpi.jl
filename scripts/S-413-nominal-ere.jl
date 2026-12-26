# Run with julia --project=. scripts/S-413-nominal-ere.jl
using X2DDpi
using Interpolations: interpolate, Gridded, Linear
using Printf

const root = joinpath(@__DIR__, "..")
const nominal = joinpath(root, "results", "nominal")
const M = sqrt(mDˣ⁺^2 - im * mDˣ⁺ * ΓDˣ⁺)
const k₀ = 0.010 # GeV, scale for the dimensionless variable q = k*/k₀

# Invert the relativistic k3b locally, with both square roots positive at zero width.
energy(k) = m2e(sqrt(M^2 + k^2) + sqrt(mD⁰^2 + k^2))

# At the near Dalitz endpoint the two D⁰ momenta are parallel in the pion frame.
# The two πD invariants are M² and its conjugate, from the interfering propagators.
function triangle_energy()
    u = (M^2 - mπ⁺^2 - mD⁰^2) / (2mπ⁺)
    s = 2real(M^2) - mπ⁺^2 + 2(abs2(u) - abs(u^2 - mD⁰^2))
    m2e(sqrt(s))
end

# D(k) = A(k²) - i k B(k²). The adjacent value is D_II - 2i Δρ.
# R12 selects D*⁺D⁰. For π⁺D⁰D⁰ discontinuity includes both coincident pairs.
function evenparts(model, δm, k)
    e = energy(k)
    imag(e) < 0 || error("circle reaches the real dispersion cut")
    m = e2m(e)
    Δρ = sum(discontinuity(c, m, :R12) for c in model.ik)
    A = denominator_II(model, e, δm) - im * Δρ
    B = -Δρ / k3b(e) # k3b selects the same rim as denominator_II
    (; A, B)
end

# One turn in q² samples both signs of k. Midpoints avoid the downward cut.
# Project A, B and the even effective-range function A/B on the same nodes.
function expansion(model, δm, radius, n)
    q = [(radius / k₀) * cispi((j + 0.5) / n) for j in 0:n-1]
    samples = evenparts.(Ref(model), δm, k₀ .* q)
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

# Compare the polynomial with the model on the chosen rim at an off-contour point.
function relative_errors(model, δm, p, k)
    e = energy(k)
    d = denominator_II(model, e, δm)
    if real(k / k3b(e)) < 0
        d -= 2im * sum(discontinuity(c, e2m(e), :R12) for c in model.ik)
    end
    [abs(evalpoly(k / k₀, p.coefficients[1:j+1]) * p.N / (1000d) - 1) for j in (2, 4, 7)]
end

# A slope jump at a grid knot produces a logarithmic term in the dispersion integral.
# The nominal JSON stores absolute masses in GeV. Combine coincident knots first.
function nearest_kink(grids)
    jumps = Dict{Float64, Float64}()
    for grid in grids
        m = Float64.(grid["knots"])
        slopes = diff(Float64.(grid["coefs"])) ./ diff(m)
        for (x, jump) in zip(m[2:end-1], diff(slopes))
            jumps[x] = get(jumps, x, 0.0) + jump
        end
    end
    x = argmin(m -> abs(k3b(m2e(m))), filter(m -> !iszero(jumps[m]), collect(keys(jumps))))
    (; E_MeV=m2e(x), radius_MeV=1000abs(k3b(m2e(x))), slope_jump_per_GeV=jumps[x])
end

# Restore all three grids without fitting or resampling.
function main()
    grids = readjson(joinpath(nominal, "model.json"))["ichannels"]
    model = Amplitude(Tuple(restoregrid.(grids)))
    grid_kink = nearest_kink(grids)
    @show grid_kink
    δm = parse(Float64, first(split(readjson(joinpath(root, "settings.json"))["fitresults"]["δm0"])))
    @assert all(c -> first(branch_points(c)) ≈ M + mD⁰, model.ik)
    Etriangle = triangle_energy()
    ktriangle_MeV = 1000k3b(Etriangle)
    p = expansion(model, δm, 0.008, 64)
    r_constant_fm = 2fm_times_mev * p.coefficients[3] / (1000k₀)^2
    r_even_fm = 2fm_times_mev * p.ere[2] / (1000k₀)^2
    a_fm = fm_times_mev / p.ere[1]
    @show Eᵦˣ⁺ Etriangle ktriangle_MeV abs(ktriangle_MeV) a_fm r_constant_fm r_even_fm
    @show p.N p.coefficients p.ere p.ratios

    # Vary radius and discretization separately, then together.
    stability = map(((0.007, 64), (0.008, 32), (0.0085, 96))) do (radius, n)
        other = expansion(model, δm, radius, n)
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
        errors = relative_errors(model, δm, p, k / 1000)
        @show k errors
        abs(k) == 5 && @assert last(errors) < 1e-6
        (; k_MeV=k, errors)
    end
    result = (; δm_MeV=δm, Ebranch_MeV=Eᵦˣ⁺, Etriangle_MeV=Etriangle,
        ktriangle_MeV, triangle_radius_MeV=abs(ktriangle_MeV), grid_kink, k_scale_MeV=1000k₀, radius_MeV=8, n=64, p.N,
        D_over_N_MeV=p.coefficients, A_over_B_MeV=p.ere, a_fm, r_constant_fm,
        r_even_fm, stability, triangle_estimates_MeV=p.ratios, endpoint,
        orders=[2, 4, 7], errors)
    writejson(joinpath(nominal, "ere-kstar.json"), result)
    return model, δm, p
end

# Select a subset of knots at fixed spacing and the common cutoff, including a short last interval.
function thin_grid(c, stride)
    knots = only(c.itr.knots)
    m = knots[1:stride:end-1]
    push!(m, c.cutoff)
    itr = interpolate((m,), c.itr.(m), Gridded(Linear()))
    interpolated(c.channel, c.cutoff, c.cutoffratio, itr)
end

# Compare the even coefficients of D/N at fixed contour and subtraction point.
function grid_study(fine, δm, nominal_result)
    rows = map((8, 4, 2, 1)) do stride
        model = Amplitude(map(c -> thin_grid(c, stride), fine))
        p = expansion(model, δm, 0.008, 64)
        @assert p.coefficients[2:2:end] ≈ nominal_result.coefficients[2:2:end]
        p.coefficients[1:2:end]
    end
    # Cancel the leading h² term in the two finest grids.
    limit = (4 * rows[4] - rows[3]) / 3
    table = IOBuffer()
    println(table, "# Linear interpolation at fixed contour\n")
    println(table, "All three channels use an 8 MeV contour with 64 nodes. Coefficients refer to `D/N` with `q = k*/(10 MeV)`.")
    println(table, "The zero-step estimate uses (4c(1.5) − c(3))/3. The 3 (stored) row uses model.json.\n")
    println(table, "| h (keV) | a⁻¹ (MeV) | r (fm) | c₄ (MeV) | c₆ (MeV) |")
    println(table, "|---|---:|---:|---:|---:|")
    for (label, c) in zip(("12", "6", "3", "1.5", "0 (estimate)", "3 (stored)"),
                          (rows..., limit, nominal_result.coefficients[1:2:end]))
        r = 2fm_times_mev * c[2] / (1000k₀)^2
        cells = [@sprintf("%.7f%+.7fi", real(x), imag(x)) for x in (c[1], r, c[3], c[4])]
        println(table, "| ", label, " | ", join(cells, " | "), " |")
    end
    change = abs.(limit ./ nominal_result.coefficients[1:2:end] .- 1)
    percentages = [@sprintf("%.4g%%", 100x) for x in change]
    println(table, "| Relative shift | ", join(percentages, " | "), " |")
    println(table, "\nThe relative shift is the magnitude of the extrapolated change divided by the stored magnitude.")
    println(table, "For a leading h² error the ratio of successive differences approaches 4.\n")
    println(table, "| h (keV) | a⁻¹ | r | c₄ | c₆ |")
    println(table, "|---|---:|---:|---:|---:|")
    for (i, label) in enumerate(("12 → 6 → 3", "6 → 3 → 1.5"))
        ratio = abs.((rows[i] - rows[i+1]) ./ (rows[i+1] - rows[i+2]))
        cells = [@sprintf("%.2f", x) for x in ratio]
        println(table, "| ", label, " | ", join(cells, " | "), " |")
    end
    return String(take!(table))
end

# Scan real momenta with both signs and mark the modulus of the triangle momentum.
function plot_errors(model, δm, p)
    x = 4:0.25:28
    panels = map((1,-1)) do s
        y = reduce(hcat, [relative_errors(model, δm, p, s*t/1000) for t in x])
        fig = plot(x, transpose(y), yscale=:log10, ylim=(1e-8,1), xlim=(4,28),
            label=["order 2" "order 4" "order 7"], lw=2.5, color=[:darkorange3 :steelblue :teal],
            legend=:topleft, title=s==1 ? "Positive k*   ·   sheet II" : "Negative k*   ·   adjacent sheet",
            ylabel=s==1 ? "Relative error in D" : "", xlabel="|k*|  (MeV)", frame=:box,
            yticks=10.0 .^ (-8:2:0), xticks=4:4:28, foreground_color_legend=nothing)
        vline!(fig,[1000abs(k3b(triangle_energy()))],label="triangle radius",color=:black,ls=:dash,lw=1.5)
    end
    savefig(plot(panels...,layout=(1,2),size=(950,385),margin=5Plots.mm),joinpath(root,"plots","nominal-ere.png"))
end

if abspath(PROGRAM_FILE) == @__FILE__
    model, δm, p = main()
    if "--grid" in ARGS
        fine = map(c -> interpolated(c.channel, c.cutoff; mstep=1.5e-6), model.ik)
        table = grid_study(fine, δm, p)
        print(table)
        write(joinpath(nominal, "ere-grid.md"), table)
    end
    if "--plot" in ARGS
        using Plots
        plot_errors(model, δm, p)
    end
end
