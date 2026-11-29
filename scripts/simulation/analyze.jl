include("setup.jl")
include("Analysis.jl")
using .Analysis, Plots, FHist, Statistics
include("plot_analysis.jl")
include("comparisons.jl")

function main(args)
    stem = resolve_stem(isempty(args) ? "nominal" : args[1])
    dir = joinpath(FIGURES, basename(stem));
    mkpath(dir)
    timing = @timed begin
        a = Analysis.read_events(
            stem;
            branches = vcat(Analysis.BRANCHES, ["s12", "s13", "D1pi_M_fit", "D2pi_M_fit"]),
        )
        report = Analysis.analyze(a)
        meta = JSON.parsefile(stem*".json")
        report["provenance"] = Dict(
            "input"=>abspath(stem),
            "config"=>meta["config"],
            "model_sha256"=>get(meta, "model_sha256", "unrecorded"),
            "mass_measure"=>get(meta, "mass_measure", "dM"),
        )
        plot_analysis(a, dir)
        report["comparisons"] = comparisons(a, dir)
        open(stem*"_analysis.json", "w") do io
            ;
            JSON.print(io, report, 2);
        end
    end
    println("Analysis and plots: ", round(timing.time; digits = 2), " s; ", stem*"_analysis.json")
end
abspath(PROGRAM_FILE)==(@__FILE__) && main(ARGS)
