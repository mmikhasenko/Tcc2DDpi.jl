"""Application-level generator; the X2DDpi model package is used without modification."""
module FastSim
using X2DDpi, StaticArrays, LinearAlgebra, Random, TOML, JSON, Statistics, DelimitedFiles, SHA
const REPO = normpath(joinpath(@__DIR__, "../.."))
const DEFAULT_MODEL = joinpath(REPO, "results/nominal/model.json")
const DEFAULT_CACHE = joinpath(REPO, "results/cache/simulation")
include("kinematics.jl")
include("reconstruction.jl")
include("sampling.jl")
include("generation.jl")
end
