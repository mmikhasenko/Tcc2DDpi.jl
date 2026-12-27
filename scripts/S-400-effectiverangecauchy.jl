# Reproduce the five-model comparison for S-401 and S-405 with the paper's energy contour.
using X2DDpi
using Measurements

const root = joinpath(@__DIR__, "..")
const nominal = joinpath(root, "results", "nominal")
settings = readjson(joinpath(root, "settings.json"))
δm0 = parse(Measurement{Float64}, settings["fitresults"]["δm0"])

# Remove the neutral resonance, then channels, then pion exchange and simplify the spin factor.
function comparison_models()
    grids = Tuple(restoregrid.(readjson(joinpath(nominal, "model.json"))["ichannels"]))
    step = settings["phspmatching"]["e_step"] / 1000
    grid(c) = interpolated(c, first(grids).cutoff; mstep=step)
    charged = BW(m=mDˣ⁺, Γ=ΓDˣ⁺)
    neutral_off = ZeroBW(m=mDˣ⁰, Γ=ΓDˣ⁰)
    π0 = πDD(grids[2].channel.ms, charged, neutral_off)
    γ = γDD(grids[3].channel.ms, charged, neutral_off)
    ms = first(grids).channel.ms
    single = πDD(ms, charged, ZeroBW(m=mDˣ⁺, Γ=ΓDˣ⁺))
    (model0=Amplitude(grids),
     model1=Amplitude((first(grids), grid(π0), grid(γ))),
     model2=Amplitude((first(grids),)),
     model3=Amplitude((grid(single),)),
     model4=Amplitude(grid(DˣD(ms, charged))))
end

# Keep the original table convention a_fm = ℏc / Re(a⁻¹) for the comparison.
function parameters(model, δm)
    M = charged_pole_mass(model)
    Eb = m2e(M + mD⁰)
    method = ComplexBranchPointExpansion(CircularSum(abs(imag(Eb)) / 20, 150))
    p = effectiverangeexpansion(x -> denominator_II(model, Eb + x, δm),
        x -> k3b(Eb + x, M), method)
    (; p..., tophysicsunits(p)...)
end

# Store central and shifted expansions in the column layout used by the paper plots.
function comparison_table(models, δm)
    table = Dict{String,Any}("modelnames" => collect(keys(models)))
    for (suffix, shift) in (("", 0), ("⁺ᵟ", 1), ("⁻ᵟ", -1))
        rows = [parameters(model, Measurements.value(δm) + shift * Measurements.uncertainty(δm)) for model in models]
        for key in keys(first(rows))
            name = string(key, suffix)
            table[name] = getproperty.(rows, key)
            if key in (:a_fm, :r_fm)
                table[name * "_round"] = round.(table[name]; digits=2)
            end
        end
    end
    table
end

if abspath(PROGRAM_FILE) == @__FILE__
    table = comparison_table(comparison_models(), δm0)
    writejson(joinpath(nominal, "effective-range-table.json"), table)
end
