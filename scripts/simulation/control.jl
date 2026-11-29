include("setup.jl")
include("FastSim.jl")
using .FastSim, Random, Statistics, DelimitedFiles, Plots

function main(args)
    n=isempty(args) ? 100000 : parse(Int, args[1])
    out=resolve_stem(length(args)>1 ? args[2] : "dstar_control")
    isfile(out*".txt") && error("Control output exists; choose another name")
    rng=MersenneTwister(20261125);
    cfg=TOML.parsefile(CONFIG)
    rows=Matrix{Float64}(undef, n, 7);
    F=FastSim
    for i = 1:n
        parent, pt, y, phi, pdf=F.production(rng, F.mDˣ⁺, cfg["production"])
        D, b=F.twobody(rng, parent, F.MD, F.MPI);
        k, p=F.twobody(rng, D, F.MK, F.MPI)
        kr, Ck, _, _, _, _=F.smear(rng, k, -1.0, F.MK, cfg["resolution"])
        pr, Cp, _, _, _, _=F.smear(rng, p, 1.0, F.MPI, cfg["resolution"])
        br, _, _, _, _, _=F.smear(rng, b, 1.0, F.MPI, cfg["resolution"])
        kf, pf, ok, chi, _, res=F.fit(kr, pr, Ck, Cp)
        selected=all(2<F.eta(v)<5 for v in (kr, pr, br)) &&
                 F.pt(br)>0.2 &&
                 F.pt(kf+pf)>1 &&
                 F.pt(kr)>0.25 &&
                 F.pt(pr)>0.25
        rows[
            i,
            :,
        ]=[
            F.mass(kr+pr)-F.MD,
            F.mass(kr+pr+br)-F.mass(kr+pr)-(F.mDˣ⁺-F.MD),
            F.mass(kf+pf+br)-F.mDˣ⁺,
            selected,
            pt,
            y,
            ok,
        ]
    end
    mkpath(dirname(out));
    writedlm(out*".txt", rows)
    selected=rows[:, 4] .> 0
    report=Dict(
        "events"=>n,
        "seed"=>20261125,
        "config"=>cfg,
        "selected"=>count(selected),
        "mass_difference_residual_RMS_MeV"=>1000std(rows[selected, 2]; corrected = false),
        "constrained_residual_RMS_MeV"=>1000std(rows[selected, 3]; corrected = false),
    )
    open(out*".json", "w") do io
        ;
        JSON.print(io, report, 2);
    end
    p=histogram(
        1000rows[selected, 2];
        bins = range(-3, 3; length = 100),
        normalize = :pdf,
        seriestype = :stephist,
        label = "Mass difference",
    )
    histogram!(
        p,
        1000rows[selected, 3];
        bins = range(-3, 3; length = 100),
        normalize = :pdf,
        seriestype = :stephist,
        label = "D mass constrained",
        xlabel = "D* control residual [MeV]",
    )
    mkpath(FIGURES);
    savefig(p, joinpath(FIGURES, basename(out)*".png"))
    println(report)
end
abspath(PROGRAM_FILE)==(@__FILE__) && main(ARGS)
