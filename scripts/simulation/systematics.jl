include("setup.jl")
include("FastSim.jl")
include("Analysis.jl")
using Random, Statistics, Plots, FHist

function metrics(a)
    m=a.pass_nominal;
    w=a.weight;
    x=1000 .* (a.M_fit .- a.M_true)
    s=Analysis.stats(x[m], w[m]);
    eff, err=Analysis.efficiency(m, w)
    influence=w .* m .* (x .- s["mean"]) ./ mean(w .* m)
    Dict{String,Any}(
        "efficiency"=>eff,
        "efficiency_se"=>err,
        "residual_mean_MeV"=>s["mean"],
        "residual_mean_se_MeV"=>std(influence; corrected = false)/sqrt(length(w)),
        "residual_rms_MeV"=>s["rms"],
        "effective_selected"=>s["effective_events"],
    ),
    influence
end

function main(args)
    n=isempty(args) ? 50000 : parse(Int, args[1])
    dir=length(args)>1 ? abspath(args[2]) : joinpath(RESULTS, "systematics")
    mkpath(dir);
    cfg=TOML.parsefile(CONFIG)
    variants=[
        ("nominal", "scale", 1.0),
        ("momentum_down", "momentum_scale", 0.8),
        ("momentum_up", "momentum_scale", 1.2),
        ("x_down", "x_scale", 0.8),
        ("x_up", "x_scale", 1.2),
        ("y_down", "y_scale", 0.8),
        ("y_up", "y_scale", 1.2),
        ("scale_down", "scale", 0.9),
        ("scale_up", "scale", 1.1),
    ]
    columns=["weight", "pass_nominal", "M_true", "M_fit", "event"]
    samples=[]
    for (name, key, factor) in variants
        c=deepcopy(cfg);
        c["resolution"][key]*=factor
        FastSim.generate(n, c, joinpath(dir, name))
        push!(samples, Analysis.read_events(joinpath(dir, name); branches = columns))
    end
    base=samples[1];
    bstat, binfl=metrics(base)
    result=Dict{String,Any}();
    ed=collect(range(-2, 2; length = 161))
    p=plot(xlabel = "Reconstructed threshold offset [MeV]", ylabel = "Density / MeV")
    for ((name, _, _), a) in zip(variants, samples)
        a.event==base.event && a.M_true==base.M_true && a.weight==base.weight ||
            error("Paired samples do not share truth and event order")
        stat, infl=metrics(a);
        m=a.pass_nominal;
        v=a.weight[m]
        x=1000 .* (a.M_fit[m] .- Analysis.THRESHOLD);
        h=bincounts(Analysis.histogram(x, v, ed))
        stat["lineshape"]=Dict(
            "smoothed_mode_MeV"=>Analysis.mode(h, ed),
            "RMS_MeV"=>Analysis.stats(x, v)["rms"],
        )
        plot!(
            p,
            ed,
            vcat(h, h[end]) ./ (sum(v) .* vcat(diff(ed), ed[end]-ed[end-1]));
            seriestype = :steppost,
            label = name,
        )
        if name!="nominal"
            stat["paired_mean_shift_MeV"]=stat["residual_mean_MeV"]-bstat["residual_mean_MeV"]
            stat["paired_mean_shift_se_MeV"]=std(infl .- binfl; corrected = false)/sqrt(n)
            rng=MersenneTwister(32);
            shifts=Float64[]
            for _ = 1:100
                mult=[Analysis.poisson1(rng) for _ = 1:n];
                widths=Float64[]
                for d in (a, base)
                    mask=d.pass_nominal;
                    weights=d.weight[mask] .* mult[mask]
                    xx=1000 .* (d.M_fit[mask] .- d.M_true[mask]);
                    mu=sum(weights .* xx)/sum(weights)
                    push!(widths, sqrt(sum(weights .* (xx .- mu) .^ 2)/sum(weights)))
                end
                push!(shifts, widths[1]-widths[2])
            end
            stat["paired_rms_shift_MeV"]=stat["residual_rms_MeV"]-bstat["residual_rms_MeV"]
            stat["paired_rms_shift_se_MeV"]=std(shifts; corrected = false)
        end
        result[name]=stat
    end
    figdir=joinpath(FIGURES, basename(dir));
    mkpath(figdir)
    savefig(p, joinpath(figdir, "detector_lineshapes.png"))
    names=first.(variants)
    p=scatter(
        1:length(names),
        [result[k]["residual_rms_MeV"] for k in names];
        xticks = (1:length(names), names),
        xrotation = 35,
        legend = false,
        ylabel = "Selected residual RMS [MeV]",
        bottom_margin = 12Plots.mm,
    )
    savefig(p, joinpath(figdir, "detector_systematics.png"))
    open(joinpath(dir, "summary.json"), "w") do io
        ;
        JSON.print(io, result, 2);
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && main(ARGS)
