# Run with julia --project=. scripts/S-416-triangle-singularity.jl [--plot]
include("S-413-nominal-ere.jl")
import xDDPhaseSpace as PS

# Both pion pairings give the same double residue for identical D⁰ spectators.
function log_coefficient(d, s)
    p = pole_position(d.R12)
    C = PS.C((; s, s12=p, s13=conj(p), msq=d.ms^2))
    phase_space = inv(2π*s*(8π)^2)
    2 * 2π*im * phase_space * abs2(PS.pole_residue(d.R12)) * PS.f²/12 * C
end

# The two Dalitz endpoints relative to the conjugate pole are offset ± k*w.
function triangle_endpoints(d, k)
    p = pole_position(d.R12)
    a, b, _ = d.ms^2
    m = sqrt(p + k^2) + sqrt(b + k^2)
    s = m^2
    offset = a + b + (p+a-b)*(s-p-b)/(2p) - conj(p)
    w = m*sqrt(λ(p, a, b))/p
    (; s, offset, w)
end

# Use signed k for the Dalitz half-width. The log vanishes at k = 0.
function triangle_B(d, k)
    (; s, offset, w) = triangle_endpoints(d, k)
    log_over_k = iszero(k) ? 2w/offset : log((offset+k*w)/(offset-k*w))/k
    -log_coefficient(d, s) * log_over_k
end

# Project the complete endpoint logarithm and compare with the nominal odd series.
function triangle_study()
    (; model, δm) = nominal_inputs()
    d = first(model.ik).channel
    @assert d.ms == (m1=mπ⁺, m2=mD⁰, m3=mD⁰) && d.R12 == d.R13 && d.R12 isa BW
    M = charged_pole_mass(model)
    E = triangle_energy(M)
    kt = k3b(E, M)
    L = log_coefficient(d, e2m(E)^2)
    p = expansion(model, δm, contour.radius, contour.n, M)
    ℓ = -L / (kt*p.N)

    # Approach the endpoint vertically. A decade changes the log by -log(10).
    ε = 10.0 .^ (-(2:6)) # MeV
    e = E .- im .* ε
    Δρ = discontinuity.(Ref(d), e2m.(e))
    D = [denominator_II(model, x, δm) for x in e]
    endpoint = diff(Δρ) ./ (log(10)*kt*p.N)
    sheet_II = -diff(D) ./ log(10)
    @assert isapprox(last(endpoint), ℓ; rtol=5e-4)
    @assert abs(last(sheet_II)) < 1e-3 * abs(L)

    q = nodes(contour.radius, contour.n)
    B = triangle_B.(Ref(d), k₀ .* q)
    orders = 0:length(p.b)-1
    triangle = [project(q, B, j) for j in orders]
    @assert isapprox(first(triangle), triangle_B(d, 0); rtol=1e-8)
    rest = p.b - triangle
    β = p.b .* (kt/k₀).^(2 .* orders) ./ p.N
    asymptotic = -orders[2:end] .* β[2:end]
    @assert abs(last(asymptotic)/ℓ - 1) < 0.1

    # Repeat the subtraction on a second circle to resolve small remainders.
    q2 = nodes(0.0085, 96)
    remainder = map(q2) do z
        k = k₀*z
        e = energy(k, M)
        Δ = sum(discontinuity(c, e2m(e), :R12) for c in model.ik)
        -Δ/k3b(e, M) - triangle_B(d, k)
    end
    variation = abs.([project(q2, remainder, j) for j in orders] - rest)
    @assert maximum(variation ./ abs.(p.b)) < 1e-3

    # Split the slope with a common normalization and the nominal inverse length.
    slope(b) = b[2] / (p.N * (1000k₀)^2)
    contribution(b) = (; B0_GeV_inv=b[1], slope_MeV_inv2=slope(b),
        range_difference_fm=-2fm_times_mev * p.ere[1] * slope(b))
    full = contribution(p.b)
    (; r_even_fm, r_constant_fm) = scattering_parameters(p)
    @assert isapprox(full.range_difference_fm, r_even_fm-r_constant_fm; atol=1e-6)
    @show L ℓ last(endpoint) last(asymptotic) full contribution(triangle)
    (; L, ℓ, epsilon_MeV=ε, endpoint, sheet_II, asymptotic,
        full, triangle=contribution(triangle), rest=contribution(rest),
        k_scale_MeV=1000k₀, coefficients_GeV_inv=(; full=p.b, triangle, rest, variation))
end

# Compare the strength estimates and show how much of each coefficient remains.
function plot_triangle(r)
    j = eachindex(r.asymptotic)
    left = plot(-log10.(r.epsilon_MeV[2:end]), abs.(r.endpoint), marker=:diamond,
        xlabel="Final distance  −log₁₀(ε / MeV)", ylabel="Normalized strength",
        title="Endpoint decades", color=:darkorange3, legend=false, lw=2)
    middle = plot(j, abs.(r.asymptotic), label="Odd series", marker=:circle,
        xlabel="Order j in B", xticks=collect(j), title="Odd coefficients",
        color=:steelblue, legend=:bottomright, lw=2)
    for panel in (left, middle)
        hline!(panel, [abs(r.ℓ)], color=:black, label="Double residue", ls=:dash,
            ylim=(0.023,0.044))
    end
    (; full, triangle, rest, variation) = r.coefficients_GeV_inv
    right = plot(title="Decomposition", xlabel="Order j in B",
        ylabel="Relative magnitude", yscale=:log10,
        legend=:bottomright, xticks=0:length(j))
    for (v, name, color) in ((triangle,"Triangle",:teal), (rest,"Rest",:steelblue),
            (variation,"Contour variation",:gray))
        plot!(right, 0:length(j), abs.(v ./ full), marker=:circle, lw=2, label=name, color=color)
    end
    savefig(plot(left, middle, right, layout=(1,3), size=(1200,400), margin=5Plots.mm,
        frame=:box, foreground_color_legend=nothing), joinpath(root,"plots","triangle-singularity.png"))
end

if abspath(PROGRAM_FILE) == @__FILE__
    result = triangle_study()
    writejson(joinpath(nominal, "triangle-singularity.json"), result)
    if "--plot" in ARGS
        using Plots
        plot_triangle(result)
    end
end
