# Propagate the subtraction-point uncertainty and width limits for the S-009 plot.
using X2DDpi
using Measurements
using Interpolations

const root = joinpath(@__DIR__, "..")
const nominal = joinpath(root, "results", "nominal")
settings = readjson(joinpath(root, "settings.json"))
fit = settings["fitresults"]
δm0 = parse(Measurement{Float64}, fit["δm0"])
grid = settings["polepositiongrid"]
δms = range(grid["dm_min"], grid["dm_max"]; length=grid["dm_N"])
channels = Tuple(restoregrid.(readjson(joinpath(nominal, "model.json"))["ichannels"]))

# Interpolate the signed pole coordinates, including the slope for error propagation.
function pole_summary(δms, poles, δm)
    linear(y) = interpolate((δms,), y, Gridded(Linear()))(δm)
    m_pole = linear(getproperty.(poles, :m_pole))
    Γ_pole = 2 * linear(getproperty.(poles, :half_Γ_pole))
    (; m_pole=string(m_pole), Γ_pole=string(Γ_pole))
end

# The finite-width term uses the central reference mass throughout the scan.
function width_scan(channels, δms, m0, Γ)
    ρ∞ = sum(c.cutoffratio for c in channels)
    model = Amplitude(channels, e -> (m0^2 - e2m(e)^2) / (m0 * Γ / 1000 / ρ∞))
    [pole_position(model, δm) for δm in δms]
end

poles = [pole_position(Amplitude(channels), δm) for δm in δms]
pole_sv = pole_summary(δms, poles, δm0)
@show pole_sv
variations = Dict("ppvalues_" * key => width_scan(channels, δms, e2m(Measurements.value(δm0)), fit["Γ0_" * key])
    for key in ("68CL_stat", "90CL_stat", "95CL_stat", "68CL_syst", "90CL_syst", "95CL_syst"))
writejson(joinpath(nominal, "pole_default.json"), (;
    pole_position=(; pole_sv), pole_interpolation=(; mgrid=δms, ppvalues=poles)))
writejson(joinpath(nominal, "pole_interpolation_stat_syst.json"), (;
    pole_interpolation=merge(Dict("mgrid" => δms), variations)))
