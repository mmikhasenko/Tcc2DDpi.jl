# Fit the inverse amplitude on real energy intervals for the pion and full models.
using X2DDpi
using Plots

const root = joinpath(@__DIR__, "..")
const nominal = joinpath(root, "results", "nominal")
const intervals = [(-0.1, 0.1), (-1.0, 1.0), (0.5, 1.0), (-0.5, -0.2)]

# D = N/a - iNk + Nr k²/2 is linear in (N/a, N, Nr).
function fit_interval(D, bounds, M)
    E = range(bounds...; length=10)
    k = k3b.(E, M)
    y = D.(E)
    X = hcat(ones(length(k)), -im .* k, k.^2 ./ 2)
    β = X \ y
    N = β[2]
    p = (; a⁻¹=β[1] / N, r=β[3] / N, N)
    minimum = sum(abs2, X * β - y) / sum(abs2, y)
    (; minE=first(E), maxE=last(E), p..., tophysicsunits(p)..., minimum)
end

# Compare the residuals and mark each fit window on the zero line.
function plot_intervals(D, fits, filename, M)
    E = range(-1.1, 1.1; length=301)
    y = D.(E)
    fig = plot(layout=(1, 2), size=(900, 360), xlabel="E (MeV)", frame=:box)
    for (i, part) in enumerate((real, imag))
        panel = fig[i]
        plot!(panel; ylabel=i == 1 ? "Re(D fit − D)" : "Im(D fit − D)")
        for (j, p) in enumerate(fits)
            residual = ere.(k3b.(E, M), Ref(p)) - y
            plot!(panel, E, part.(residual); color=j, lw=2,
                label=i == 1 ? "[$(p.minE), $(p.maxE)] MeV" : "")
            plot!(panel, [p.minE, p.maxE], [0, 0]; color=j, lw=4, alpha=0.4, label="")
        end
    end
    savefig(fig, joinpath(root, "plots", filename))
end

channels = Tuple(restoregrid.(readjson(joinpath(nominal, "model.json"))["ichannels"]))
δm = parse(Float64, first(split(readjson(joinpath(root, "settings.json"))["fitresults"]["δm0"])))
results = Dict{String,Any}()
for (name, model, filename) in (
    ("pion", Amplitude((first(channels),)), "effective-range-fitintervals.pdf"),
    ("full", Amplitude(channels), "fit-effective-range-default-model-intervals.pdf"),
)
    M = charged_pole_mass(model)
    D(e) = denominator_II(model, e, δm)
    fits = [fit_interval(D, bounds, M) for bounds in intervals]
    plot_intervals(D, fits, filename, M)
    results[name] = fits
end
writejson(joinpath(nominal, "ere-interval-fits.json"), results)
