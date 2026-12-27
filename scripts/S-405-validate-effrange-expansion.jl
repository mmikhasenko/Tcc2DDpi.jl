# Compare the S-400 energy-contour approximation with each amplitude.
include("S-400-effectiverangecauchy.jl")
using Plots

models = comparison_models()
table = readjson(joinpath(nominal, "effective-range-table.json"))
@assert table["modelnames"] == string.(collect(keys(models)))
δm = Measurements.value(δm0)

# Read the complex parameters in GeV units for one model.
function approximation(table, i)
    entry(key) = complex(table[key][i]["re"], table[key][i]["im"])
    (; a⁻¹=entry("a⁻¹"), r=entry("r"), N=entry("N"))
end

offsets = range(-0.01, 0.0251; length=60)
panels = map(eachindex(table["modelnames"])) do i
    M = charged_pole_mass(models[i])
    E = m2e(M + mD⁰) .+ offsets
    D = denominator_II.(Ref(models[i]), E, δm)
    fit = ere.(k3b.(E, M), Ref(approximation(table, i)))
    plot(offsets, real.([D fit]); title=table["modelnames"][i], xlabel="E − Eb (MeV)",
        label=["Model" "ERE"], linestyle=[:solid :dash], legend=i == 1, lw=2)
end
savefig(plot(panels...; layout=(1, 5), size=(1400, 300), ylabel="Re D"),
    joinpath(root, "plots", "testmatchefr.pdf"))

# Use the S-002 normalization to compare on the real axis.
matching = readjson(joinpath(nominal, "effective_range.json"))["effective_range_parameters"]["technical"]
scale = matching["w_matching"] * matching["rho_inf"]
E = range(-1, 3; length=401)
D = denominator_II.(Ref(models.model0), E, δm) ./ scale
fit = ere.(k3b.(E, charged_pole_mass(models.model0)), Ref(approximation(table, 1))) ./ scale
fig = plot(E, [real.(D) real.(fit) imag.(D) imag.(fit)];
    xlabel="E (MeV)", ylabel="Normalized inverse amplitude (GeV)",
    label=["Re model" "Re ERE" "Im model" "Im ERE"],
    color=[:black :black :red :red], linestyle=[:solid :dash :solid :dash], lw=2)
savefig(fig, joinpath(root, "plots", "nominal", "effectiverangecauchy.pdf"))
