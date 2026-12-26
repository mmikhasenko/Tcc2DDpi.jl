# Check linear interpolation at fixed contour using nested grids with a common cutoff.
include("S-413-nominal-ere.jl")
using Interpolations: interpolate, Gridded, Linear

# Retain the cutoff even when the last interval is shorter than the spacing.
function coarsen(c, stride)
    m = only(c.itr.knots)[1:stride:end-1]
    push!(m, c.cutoff)
    itr = interpolate((m,), c.itr.(m), Gridded(Linear()))
    interpolated(c.channel, c.cutoff, c.cutoffratio, itr)
end

channels = Tuple(restoregrid.(readjson(joinpath(nominal, "model.json"))["ichannels"]))
δm = parse(Float64, first(split(readjson(joinpath(root, "settings.json"))["fitresults"]["δm0"])))
fine = map(c -> interpolated(c.channel, c.cutoff; mstep=1.5e-6), channels)
stored = expansion(Amplitude(channels), δm, 0.008, 64).coefficients
rows = map((8, 4, 2, 1)) do stride
    grids = map(c -> coarsen(c, stride), fine)
    c = expansion(Amplitude(grids), δm, 0.008, 64).coefficients
    @assert c[2:2:end] ≈ stored[2:2:end]
    c[1:2:end]
end

# Cancel the leading h² error using the finest pair.
limit = (4 * rows[4] - rows[3]) / 3
shift = abs.(limit ./ stored[1:2:end] .- 1)
ratios = [abs.((rows[i] - rows[i+1]) ./ (rows[i+1] - rows[i+2])) for i in 1:2]
writejson(joinpath(nominal, "ere-grid.json"), (;
    h_keV=[12, 6, 3, 1.5], powers=[0, 2, 4, 6], D_over_N_MeV=rows,
    extrapolated_MeV=limit, relative_shift=shift, successive_ratios=ratios))
