module SPlot

using LinearAlgebra

export SWeightResult,
    YieldFitResult,
    sweights,
    compute_sweights,
    build_v_inverse,
    component_matrix,
    fit_yields,
    sweight_diagnostics,
    validate_sweights

include("adapters.jl")
include("core.jl")
include("fit_yields.jl")

end
