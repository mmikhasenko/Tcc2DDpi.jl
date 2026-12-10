import Pkg
Pkg.activate(normpath(joinpath(@__DIR__, "../..")))
include("Simulation.jl")
using .Chic1Sim, TOML
n = length(ARGS) >= 1 ? parse(Int,ARGS[1]) : 100000
stem = Chic1Sim.samplepath(length(ARGS) >= 2 ? ARGS[2] : "fixed_3872")
cfg = TOML.parsefile(length(ARGS) >= 3 ? ARGS[3] : Chic1Sim.CONFIG)
meta = Chic1Sim.generate(n,stem; cfg)
println("Saved $stem: $(meta["events"]) events; effective N=$(round(meta["effective_events"])); fit failures=$(meta["fit_failures"])")
