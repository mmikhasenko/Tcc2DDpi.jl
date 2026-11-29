include("setup.jl")
include("Analysis.jl")
using LinearAlgebra

function main(args)
    stem=resolve_stem(isempty(args) ? "nominal" : args[1])
    meta=JSON.parsefile(stem*".json");
    n=meta["events"]
    components=["px", "py", "pz", "E"];
    tracks=Analysis.TRACKS
    masses=[0.493677, 0.13957039, 0.493677, 0.13957039, 0.13957039]
    maxcons=0.0;
    maxshell=0.0;
    maxfit=0.0;
    regularized=0;
    selected_regularized=0
    for first = 1:20000:n
        a=Analysis.read_events(stem; branches = nothing, rows = first:min(first+19999, n))
        all(isfinite, Matrix(a)) || error("Non-finite stored value")
        all(a.weight .>= 0) && all(a.fit_ok) || error("Invalid weight or failed fit")
        total=zeros(size(a, 1), 4)
        for (name, mass) in zip(tracks, masses)
            truth=hcat([a[!, name*"_true_"*c] for c in components]...)
            total.+=truth
            maxshell=max(
                maxshell,
                maximum(
                    abs.(truth[:, 4] .^ 2 .- sum(abs2, truth[:, 1:3]; dims = 2)[:, 1] .- mass^2),
                ),
            )
            for row in eachrow(a)
                C=[
                    row[Symbol(name*"_cov"*string(min(i, j))*string(max(i, j)))] for
                    i = 1:3, j = 1:3
                ]
                isposdef(Symmetric(C)) || error("Non-positive covariance")
            end
            reg=a[!, name*"_cov_regularization"] .> 0
            regularized+=count(reg);
            selected_regularized+=count(reg .& a.pass_nominal)
        end
        parent=hcat([a[!, "parent_true_"*c] for c in components]...)
        maxcons=max(maxcons, maximum(abs.(total .- parent)))
        maxfit=max(
            maxfit,
            maximum(abs.(a.D1_M_fit .- 1.86483)),
            maximum(abs.(a.D2_M_fit .- 1.86483)),
        )
        expected=a.pass_acceptance .& a.pass_tracks .& a.pass_bachelor .& a.pass_D .& a.pass_mass .&
                 a.pass_Dpi .& a.fit_ok
        expected==a.pass_nominal || error("Nominal selection flags are inconsistent")
    end
    maxcons<1e-6 && maxshell<1e-7 && maxfit<1e-7 || error("Stored four-vector checks failed")
    report=Dict(
        "entries"=>n,
        "maximum_four_momentum_residual_GeV"=>maxcons,
        "maximum_mass_squared_residual_GeV2"=>maxshell,
        "maximum_D_constraint_residual_GeV"=>maxfit,
        "regularized_tracks"=>regularized,
        "regularized_tracks_in_selected_events"=>selected_regularized,
    )
    open(stem*"_verification.json", "w") do io
        ;
        JSON.print(io, report, 2);
    end
    println(report)
end
abspath(PROGRAM_FILE)==(@__FILE__) && main(ARGS)
