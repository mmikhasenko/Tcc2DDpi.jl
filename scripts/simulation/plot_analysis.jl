function plot_analysis(a, dir)
    default(size = (850, 560), dpi = 140, legendfontsize = 8)
    w=a.weight;
    m=a.pass_nominal;
    ed=collect(range(-2, 2; length = 161))
    save(p, n)=savefig(p, joinpath(dir, n*".png"))
    function hist!(p, x, v, edges, label)
        h=Analysis.histogram(x, v, edges);
        y=bincounts(h) ./ (sum(v) .* diff(edges))
        plot!(p, edges, vcat(y, y[end]); seriestype = :steppost, label)
    end
    function heat(x, y, v, xe, ye, xlabel, ylabel)
        h=Hist2D((x, y); binedges = (collect(xe), collect(ye)), weights = v)
        heatmap(
            (xe[1:(end-1)] .+ xe[2:end]) ./ 2,
            (ye[1:(end-1)] .+ ye[2:end]) ./ 2,
            permutedims(bincounts(h));
            xlabel,
            ylabel,
            colorbar_title = "Sum of weights",
            color = :viridis,
        )
    end
    p=plot(xlabel = "m(fit) - m(D*+) - m(D0) [MeV]", ylabel = "Normalized density / MeV")
    for (name, mask, weights) in Analysis.variants(a)
        ;
        hist!(p, 1000 .* (a.M_fit[mask] .- Analysis.THRESHOLD), weights[mask], ed, name);
    end
    save(p, "alternative_selections")
    p=plot(xlabel = "Threshold offset [MeV]", ylabel = "Normalized density / MeV")
    for (x, v, label) in [
        (a.e_true, w, "Intrinsic"),
        (a.e_true[m], w[m], "Selected truth"),
        (1000 .* (a.M_fit .- Analysis.THRESHOLD), w, "Smeared, preselection"),
        (1000 .* (a.M_fit[m] .- Analysis.THRESHOLD), w[m], "Selected + smeared"),
    ]
        ;
        hist!(p, x, v, ed, label);
    end
    save(p, "effect_separation")
    p=plot(xlabel = "Reconstructed - generated mass [MeV]", ylabel = "Normalized density / MeV")
    for (b, l) in [
        ("M_raw", "Unconstrained"),
        ("M_fit", "Mass constrained"),
        ("M_bach_only", "Bachelor only"),
        ("M_D_only", "D candidates only"),
    ]
        ;
        hist!(p, 1000 .* (a[m, b] .- a.M_true[m]), w[m], range(-3, 3; length = 121), l);
    end
    save(p, "mass_resolution")
    p=plot(xlabel = "Unconstrained D0 mass residual [MeV]", ylabel = "Normalized density / MeV")
    for d in ["D1", "D2"]
        ;
        hist!(p, 1000 .* (a[m, d*"_M_raw"] .- 1.86483), w[m], range(-30, 30; length = 100), d);
    end
    save(p, "D_resolution")
    ps=[]
    for key in ["parent_pt", "parent_y", "bach_p", "bach_eta"]
        x=a[!, key];
        edges=range(extrema(x)...; length = 101);
        h=Analysis.histogram(x, w, edges)
        push!(
            ps,
            plot(
                edges,
                vcat(bincounts(h), bincounts(h)[end]);
                seriestype = :steppost,
                xlabel = key,
                ylabel = "Weighted events",
                legend = false,
            ),
        )
    end
    save(plot(ps...; layout = (2, 2), size = (1000, 750)), "production")
    save(
        heat(
            a.parent_pt,
            a.parent_y,
            w,
            range(0, 30; length = 80),
            range(1.5, 5.5; length = 60),
            "Parent pT [GeV]",
            "Parent rapidity",
        ),
        "pt_y",
    )
    ps=[]
    for k = 1:3
        vals=vcat([a[!, n*"_pull"*string(k)] for n in Analysis.TRACKS]...)
        p=plot(xlabel = "u$k generated pull", legend = false);
        hist!(p, vals, ones(length(vals)), range(-5, 5; length = 80), "");
        push!(ps, p)
    end
    save(plot(ps...; layout = (1, 3), size = (1200, 400)), "pulls")
    p=plot(xlabel = "Mass fit chi squared (1 constraint)")
    for j = 1:2
        ;
        hist!(p, a[m, "chi2_$j"], w[m], range(0, 12; length = 100), "D$j");
    end
    save(p, "fit_chi2")
    edges=collect(range(-2, 2; length = 25));
    eff=[];
    err=[]
    for (l, h) in zip(edges[1:(end-1)], edges[2:end])
        sel=(a.e_true .>= l) .& (a.e_true .< h)
        e, se=any(sel) ? Analysis.efficiency(m[sel], w[sel]) : (0.0, 0.0)
        push!(eff, e);
        push!(err, se)
    end
    save(
        scatter(
            (edges[1:(end-1)] .+ edges[2:end]) ./ 2,
            eff;
            yerror = err,
            xlabel = "Generated threshold offset [MeV]",
            ylabel = "Weighted selection efficiency",
            legend = false,
        ),
        "efficiency_mass",
    )
    # Extend automatic upper edges by one ULP to include the observed maximum.
    xe=range(minimum(a.D1pi_M_true), nextfloat(maximum(a.D1pi_M_true)); length = 101)
    ye=range(minimum(a.D2pi_M_true), nextfloat(maximum(a.D2pi_M_true)); length = 101)
    save(
        heat(a.D1pi_M_true, a.D2pi_M_true, w, xe, ye, "m(D1 pi) [GeV]", "m(D2 pi) [GeV]"),
        "dalitz",
    )
    for (key, edges) in [
        ("bach_p", exp.(range(log(0.5), log(100); length = 14))),
        ("parent_y", range(1.5, 5.5; length = 14)),
        ("e_true", range(-2, 2; length = 14)),
    ]
        xx=Float64[];
        yy=Float64[]
        for (l, h) in zip(edges[1:(end-1)], edges[2:end])
            sel=m .& (a[!, key] .>= l) .& (a[!, key] .< h)
            if count(sel)>30
                push!(xx, (l+h)/2);
                push!(
                    yy,
                    Analysis.stats(1000 .* (a.M_fit[sel] .- a.M_true[sel]), w[sel])["sigma68"],
                )
            end
        end
        save(
            plot(
                xx,
                yy;
                marker = :circle,
                xlabel = key,
                ylabel = "Residual central 68% half-width [MeV]",
                legend = false,
            ),
            "resolution_vs_"*key,
        )
    end
end
