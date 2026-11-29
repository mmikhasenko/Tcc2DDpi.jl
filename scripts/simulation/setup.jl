# All defaults are rooted in the repository, never the caller's working directory.
const REPO = normpath(joinpath(@__DIR__, "../.."))
import Pkg
Pkg.activate(REPO)
using TOML, JSON
const RESULTS = joinpath(REPO, "results/simulation")
const FIGURES = joinpath(REPO, "plots/simulation")
const CACHE = joinpath(REPO, "results/cache/simulation")
const CONFIG = joinpath(@__DIR__, "nominal.toml")
ENV["GKSwstype"] = get(ENV, "GKSwstype", "100")

function resolve_stem(arg = "nominal")
    # Bare names use the results directory; explicit paths are relative to the caller.
    stem = replace(arg, r"\.(bin|json)$" => "")
    dirname(stem) in ("", ".") ? joinpath(RESULTS, stem) : abspath(stem)
end
