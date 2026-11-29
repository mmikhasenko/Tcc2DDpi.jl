"""Supplementary detector and reference-data checks; no fitted production model is implied."""
function comparisons(a, dir)
    w=a.weight;
    selected=a.pass_nominal
    residual=1000 .* (a.M_fit .- a.M_true)
    v=w[selected];
    x=residual[selected]
    mu=sum(v .* x)/sum(v);
    rms=sqrt(sum(v .* (x .- mu) .^ 2)/sum(v))
    se=sqrt(sum(v .^ 2 .* ((x .- mu) .^ 2 .- rms^2) .^ 2))/sum(v)/(2rms)
    result=Dict{String,Any}("residual_RMS_MeV"=>rms, "residual_RMS_se_MeV"=>se)
    edges=range(-2, 2; length = 121);
    p=plot(xlabel = "Mass residual [MeV]", ylabel = "Density / MeV")
    h=Analysis.histogram(x, v, edges)
    plot!(
        p,
        edges,
        vcat(bincounts(h), bincounts(h)[end]) ./ (sum(v)*step(edges));
        seriestype = :steppost,
        label = "Selected simulation",
    )
    peak=selected .& (abs.(a.e_true .+ 0.3592) .< 0.05)
    if count(peak)>1
        result["near_pole"]=Analysis.stats(residual[peak], w[peak])
        hp=Analysis.histogram(residual[peak], w[peak], edges)
        plot!(
            p,
            edges,
            vcat(bincounts(hp), bincounts(hp)[end]) ./ (sum(w[peak])*step(edges));
            seriestype = :steppost,
            label = "Within 50 keV of pole",
        )
    end
    sigma1=1.05*0.263;
    sigma2=2.413sigma1;
    alpha=0.778
    gauss(z, s)=exp(-z^2/(2s^2))/(sqrt(2π)*s)
    z=range(-2, 2; length = 600)
    plot!(
        p,
        z,
        alpha .* gauss.(z, sigma1) .+ (1-alpha) .* gauss.(z, sigma2);
        label = "Published response",
    )
    savefig(p, joinpath(dir, "published_resolution_comparison.png"))
    result["published_RMS_MeV"]=sqrt(alpha*sigma1^2+(1-alpha)*sigma2^2)
    result["production"]=Dict{String,Any}()
    for (name, ratio) in [
        ("y_rising", exp.(0.5 .* (a.parent_y .- 3.5)) ./ sinh(1)),
        ("y_falling", exp.(-0.5 .* (a.parent_y .- 3.5)) ./ sinh(1)),
        ("pt_y_correlated", 1 .+ 0.3 .* tanh.((a.parent_pt .- 5) ./ 5) .* (a.parent_y .- 3.5) ./ 2),
    ]
        weights=w .* ratio;
        eff, err=Analysis.efficiency(selected, weights)
        result["production"][name]=Dict(
            "efficiency"=>eff,
            "efficiency_se"=>err,
            "residual"=>Analysis.stats(x, weights[selected]),
        )
    end
    ed=collect(range(2.0044, 2.0144; length = 41))
    den=Hist2D((sqrt.(a.s12), sqrt.(a.s13)); binedges = (ed, ed), weights = w)
    num=Hist2D((sqrt.(a.s12[selected]), sqrt.(a.s13[selected])); binedges = (ed, ed), weights = v)
    eff=ifelse.(bincounts(den) .> 100, bincounts(num) ./ bincounts(den), NaN)
    centers=(ed[1:(end-1)] .+ ed[2:end]) ./ 2
    savefig(
        heatmap(
            centers,
            centers,
            permutedims(eff);
            xlabel = "m(D1 pi) [GeV]",
            ylabel = "m(D2 pi) [GeV]",
            colorbar_title = "Efficiency",
        ),
        joinpath(dir, "efficiency_dalitz.png"),
    )
    for (file, branch, title, name) in [
        ("hepdata_Tcc_pt_local.json", "parent_pt", "Parent pT [GeV]", "Tcc_pt_qualitative"),
        ("hepdata_Dpi_local.json", "D1pi_M_fit", "m(D pi) [GeV]", "Dpi_qualitative"),
    ]
        d=JSON.parsefile(joinpath(@__DIR__, "reference", file))
        bins=d["independent_variables"][1]["values"];
        values=d["dependent_variables"][1]["values"]
        ed=vcat([b["low"] for b in bins], bins[end]["high"])
        yy=[b["value"] for b in values];
        err=[b["errors"][1]["symerror"] for b in values]
        m=branch=="parent_pt" ? selected : selected .& (a.M_fit .< Analysis.THRESHOLD)
        hh=copy(bincounts(Analysis.histogram(a[m, branch], w[m], ed)))
        if branch!="parent_pt"
            ;
            hh.+=bincounts(Analysis.histogram(a.D2pi_M_fit[m], w[m], ed));
        end
        if sum(hh)==0
            ;
            continue;
        end
        hh .*= sum(yy)/sum(hh)
        p=scatter(
            (ed[1:(end-1)] .+ ed[2:end]) ./ 2,
            yy;
            yerror = err,
            label = "Local reference data",
            xlabel = title,
            ylabel = "Yield per bin",
        )
        plot!(
            p,
            ed,
            vcat(hh, hh[end]);
            seriestype = :steppost,
            label = "Simulation, area normalized",
        )
        savefig(p, joinpath(dir, name*".png"))
        result[name]=Dict("chi2_descriptive"=>sum(((hh .- yy) ./ err) .^ 2), "bins"=>length(yy))
    end
    result
end
