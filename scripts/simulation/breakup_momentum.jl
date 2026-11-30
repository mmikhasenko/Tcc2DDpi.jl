# Reconstructed D-(Dπ) breakup momentum, split by generated parent threshold.
include("setup.jl")
include("Analysis.jl")
using Statistics, Plots

function main(args)
    input=resolve_stem(isempty(args) ? "nominal_m4" : expanduser(args[1]))
    output=length(args)>1 ? abspath(args[2]) : joinpath(FIGURES,basename(input),"breakup_momentum")
    mkpath(output)
    mdstar=2.0102558; md=1.86483; threshold=mdstar+md
    names=["weight","M_true","M_fit","D1pi_M_fit","D2pi_M_fit","D1_M_fit","D2_M_fit"]
    events=Analysis.read_events(input;branches=names)
    a=Dict(n=>events[!,n] for n in names)
    selected=a["M_fit"].>threshold
    M=a["M_fit"][selected]; w=a["weight"][selected]
    choose1=abs.(a["D1pi_M_fit"][selected].-mdstar).<=abs.(a["D2pi_M_fit"][selected].-mdstar)
    mpair=ifelse.(choose1,a["D1pi_M_fit"][selected],a["D2pi_M_fit"][selected])
    spectator=ifelse.(choose1,a["D2_M_fit"][selected],a["D1_M_fit"][selected])
    radicand=(M.-mpair.-spectator).*(M.+mpair.+spectator).*(M.-mpair.+spectator).*(M.+mpair.-spectator)
    minimum(radicand)>-1e-10 || error("Unphysical reconstructed two-body decomposition")
    k=1000 .* sqrt.(max.(radicand,0))./(2 .* M)
    below=a["M_true"][selected].<threshold
    above=a["M_true"][selected].>threshold
    @assert all(below .| above) "Events exactly on the generated threshold require a separate category"
    total=sum(w); fraction=sum(w[below])/total
    report=Dict("input"=>abspath(input),"events"=>length(selected),"selected_events"=>count(selected),
        "selection"=>"M_fit > m_Dstar + m_D; no other cuts", "threshold_GeV"=>threshold,
        "pair_choice"=>"Reconstructed Dpi closest to m_Dstar; opposite fitted D is spectator",
        "sum_weights"=>total,"below_generated_events"=>count(below),"above_generated_events"=>count(above),
        "below_generated_weight_fraction"=>fraction,"above_generated_weight_fraction"=>1-fraction,
        "k_min_MeV"=>minimum(k),"k_max_MeV"=>maximum(k),"k_quantiles_unweighted_MeV"=>quantile(k,[.5,.99,.999]),
        "roundoff_clamped_events"=>count(<(0),radicand))
    println(JSON.json(report)); flush(stdout)
    # Fixed-width full-range histogram. No selected event is discarded.
    width=2.; edges=collect(0.:width:(ceil(maximum(k)/width)*width+width))
    lo=zeros(length(edges)-1); hi=similar(lo); fill!(hi,0.)
    lo2=zeros(length(lo)); hi2=zeros(length(lo))
    for i in eachindex(k)
        b=clamp(searchsortedlast(edges,k[i]),1,length(lo))
        if below[i]; lo[b]+=w[i];lo2[b]+=w[i]^2
        else; hi[b]+=w[i];hi2[b]+=w[i]^2;end
    end
    centers=(edges[1:end-1].+edges[2:end])./2
    default(fontfamily="sans-serif",size=(1050,710),dpi=180,framestyle=:box,
        guidefontsize=12,tickfontsize=10,legendfontsize=10,gridalpha=.15,linewidth=2)
    blue="#2878B5"; orange="#E69F45"
    p=plot(edges,vcat(hi,hi[end]);seriestype=:steppost,fillrange=0,fillalpha=.85,color=blue,
        label="Generated above threshold ($(round(100*(1-fraction);digits=1))%)",
        xlabel="k[D, (Dπ)] in the reconstructed DDπ rest frame [MeV/c]",
        ylabel="Weighted events / $(Int(width)) MeV/c",legend=:topright,
        title="Two origins of reconstructed D–D* relative momentum",titlefontsize=15,
        top_margin=8Plots.mm,bottom_margin=7Plots.mm,left_margin=6Plots.mm,right_margin=5Plots.mm)
    plot!(p,edges,vcat(lo.+hi,(lo.+hi)[end]);seriestype=:steppost,fillrange=vcat(hi,hi[end]),
        fillalpha=.88,color=orange,label="Generated below: resolution migration ($(round(100*fraction;digits=1))%)")
    plot!(p,edges,vcat(lo.+hi,(lo.+hi)[end]);seriestype=:steppost,color="#263238",linewidth=1.3,label="Total reconstructed above threshold")
    meta=JSON.parsefile(input*".json")
    mcut=threshold+meta["config"]["e_max"]/1000
    kstar=1000sqrt((mcut-mdstar-md)*(mcut+mdstar+md)*(mcut-mdstar+md)*(mcut+mdstar-md))/(2mcut)
    report["generated_mass_cutoff_GeV"]=mcut
    report["cutoff_kstar_MeV"]=kstar
    report["cutoff_convention"]="On-shell Dstar and D; reference boundary, not a hard reconstructed cutoff"
    vline!(p,[kstar];color="#9C2148",linestyle=:dash,linewidth=2.4,label="k* = $(round(kstar;digits=1)) MeV/c: M(gen) cutoff = $(round(mcut;digits=6)) GeV")
    ymax=maximum(lo.+hi)*1.40
    ylims!(p,0,ymax)
    # Keep the full range visible; record all bins for alternate presentations.
    xlims!(p,0,last(edges))
    annotate!(p,last(edges)*.025,ymax*.95,text("M(reco) > m(D*⁺) + m(D⁰)\nChoose Dπ closest to m(D*⁺); no other cuts",10,:left,"#455A64"))
    savefig(p,joinpath(output,"breakup_momentum.png"))
    savefig(p,joinpath(output,"breakup_momentum.pdf"))
    # A separate logarithmic view resolves the extended production tail.
    q=plot(centers,ifelse.(lo .> 0,lo,NaN);seriestype=:steppost,color=orange,
        label="Generated below threshold",yscale=:log10,ylims=(0.01,ymax),
        xlabel="k[D, (Dπ)] [MeV/c]",ylabel="Weighted events / $(Int(width)) MeV/c",
        title="Resolution migration and the extended production tail",legend=:topright)
    plot!(q,centers,ifelse.(hi .> 0,hi,NaN);seriestype=:steppost,color=blue,label="Generated above threshold")
    vline!(q,[kstar];color="#9C2148",linestyle=:dash,label="$(round(mcut;digits=6)) GeV reference: k* = $(round(kstar;digits=1)) MeV/c")
    savefig(q,joinpath(output,"breakup_momentum_log.png"))
    savefig(q,joinpath(output,"breakup_momentum_log.pdf"))
    report["bin_edges_MeV"]=edges;report["below_sumw"]=lo;report["above_sumw"]=hi
    report["below_sumw2"]=lo2;report["above_sumw2"]=hi2
    @assert isapprox(sum(lo)+sum(hi),total;rtol=1e-12)
    open(joinpath(output,"breakup_momentum.json"),"w") do io;JSON.print(io,report,2);end
end
abspath(PROGRAM_FILE)==(@__FILE__) && main(ARGS)
