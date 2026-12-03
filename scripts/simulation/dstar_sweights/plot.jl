"""Render the saved Julia analysis. No fitting, candidate selection or histogramming occurs here."""
ENV["GKSwstype"]="100"
using Plots, JSON, DelimitedFiles, Printf
using Plots.PlotMeasures
const OUT=normpath(joinpath(@__DIR__,"../../../results/simulation/dstar_sweights"))
load(name)=JSON.parsefile(joinpath(OUT,name))
let
config=load("configuration.json"); experimental=load("experimental.json")
calibration=load("calibration.json"); models=load("models.json"); results=load("results.json")
correlations=load("correlations.json")
theme(:boxed)
default(fontfamily="Computer Modern",titlefontsize=12,guidefontsize=11,tickfontsize=9,
        legendfontsize=8,linewidth=1.8,grid=false,margin=5mm,dpi=180)
SIGNAL=:royalblue; BACKGROUND=:seagreen
RANGE=Tuple(config["fit_range_MeV"])
centers(edges)=(edges[1:end-1]+edges[2:end])/2
function savefigure(p,name)
    savefig(p,joinpath(OUT,name*".png"))
    savefig(p,joinpath(OUT,name*".pdf"))
end
"Full fit in black; signal filled to zero at opacity 0.3; nuisance/background dashed."
function fitplot(x,total,signal,background; kwargs...)
    p=plot(x,signal;fill=0,fillalpha=0.3,color=SIGNAL,label="Signal",kwargs...)
    plot!(p,x,background;color=BACKGROUND,linestyle=:dash,label="Background / other pairing")
    plot!(p,x,total;color=:black,label="Full model")
    p
end
x=Float64.(models["x"]);model=models["models"]
digit=readdlm(joinpath(OUT,"digitized.csv"),',',Float64;skipstart=1)
N=sum(values(experimental["component_integrals_counts"]));scale=N*experimental["bin_width"]
e=model["experimental"]
p=fitplot(x,scale.*e["pdf"],scale.*e["signal"],scale.*e["background"];
    size=(850,420),xlim=RANGE,ylim=(0,Inf),xlabel="Mass difference [MeV]",
    ylabel="Candidates / 0.1 MeV",title=@sprintf("Experimental model: fixed signal fraction %.3f",experimental["signal_fraction"]))
scatter!(p,digit[:,1],vec(sum(digit[:,2:5],dims=2));color=:black,markersize=2,markerstrokewidth=0,
    label="Digitized component sum")
plot!(p;ylim=(0,1.1*maximum(vec(sum(digit[:,2:5],dims=2)))))
savefigure(p,"experimental_overlay")
u=model["updated"]
p1=fitplot(x,u["pdf"],u["signal"],u["background"];xlim=RANGE,ylim=(0,Inf),
    xlabel="Mass difference [MeV]",ylabel="Density [1/MeV]",title="Simulation-calibrated signal")
p2=plot(x,u["signal_weight"];color=SIGNAL,label="Signal sWeight",xlim=RANGE,
    xlabel="Mass difference [MeV]",ylabel="Signed weight",title="Continuous sWeights",legend=:bottomleft)
plot!(p2,x,u["background_weight"];color=BACKGROUND,label="Background sWeight")
hline!(p2,[0.];color=:gray,linewidth=.6,label=false)
savefigure(plot(p1,p2;layout=(1,2),size=(1100,430)),"models_and_weights")
c=calibration["fits"][calibration["provenance"]["selected_key"]]
# Same calibrated shape in both panels; only its area is scaled for comparison.
low=load("low_mass_projection.json");ce=Float64.(calibration["edges"]);cx=centers(ce);bw=diff(ce)
fitnorm=sum(c["prediction"])
panels=[]
for (title,h,v,den,label) in [
    ("High mass: above threshold + 1 MeV",c["hist"],c["sumw2"],sum(c["hist"]),"Selected candidates"),
    ("Low mass: up to threshold + 1 MeV",low["sumw"],low["sumw2"],sum(low["sumw"]),"Pairing average (not fitted)")]
    p=fitplot(cx,c["prediction"]./fitnorm./bw,c["signal_prediction"]./fitnorm./bw,c["other_prediction"]./fitnorm./bw;
        xlabel="Mass difference [MeV]",ylabel="Density [1/MeV]",xlim=RANGE,ylim=(0,Inf),legend=:topleft,title)
    scatter!(p,cx,h./den./bw;yerror=sqrt.(v)./den./bw,color=:black,markersize=2,
        markeralpha=.6,markerstrokewidth=0,linewidth=.5,label)
    plot!(p;ylim=(0,1.12*max(maximum((h.+sqrt.(v))./den./bw),maximum(c["prediction"]./fitnorm./bw))))
    push!(panels,p)
end
savefigure(plot(panels...;layout=(1,2),size=(1200,440)),"calibration")
choice=load("candidate_choice.json");panels=[];residuals=[]
for state in ["reconstructed"]
    z=choice["spectra"][state];ed=Float64.(z["edges"]);norm=results["nominal_m4"]["sum_simulation_weights"].*diff(ed)
    y=z["mean"]./norm;err=sqrt.(z["seed_variance"])./norm
    p=plot(centers(ed),y;ribbon=err,fillalpha=.3,color=SIGNAL,label="Choice mean +/- 1 SD",
        title="4 GeV sample | "*(state=="true" ? "generated" : state),
        xlabel="Parent mass - DD* threshold [MeV]",ylabel="Entries / input event / MeV")
    plot!(p,centers(ed),z["nominal"]./norm;color=:black,linewidth=1,label="Recorded random choice")
    vline!(p,[0.];color=:gray,linestyle=:dot,label=false)
    lower=min(minimum(y.-err),minimum(z["nominal"]./norm));upper=max(maximum(y.+err),maximum(z["nominal"]./norm))
    pad=.08*(upper-lower);plot!(p;ylim=(lower-pad,upper+pad))
    push!(panels,p)
    q=plot(centers(ed),zeros(length(y));ribbon=err,fillalpha=.3,color=SIGNAL,
        label="Choice spread +/- 1 SD",xlabel="Parent mass - DD* threshold [MeV]",
        ylabel="Difference from mean",title="Same spectrum, mean subtracted")
    plot!(q,centers(ed),(z["nominal"].-z["mean"])./norm;color=:black,linewidth=1,label="Recorded choice - mean")
    vline!(q,[0.];color=:gray,linestyle=:dot,label=false)
    push!(residuals,q)
end
savefigure(plot(panels...,residuals...;layout=(1,2),size=(1100,430)),"candidate_choice")
KEYS=["original_event","in_range","window","sweight"]
COLORS=[:black,:olive,:darkorange,:royalblue]
LABELS=["Original events","One in-range candidate","Same candidate: D* window","Same candidate: sWeighted"]
TITLES=Dict("nominal"=>"4 MeV cutoff","nominal_m4"=>"4 GeV cutoff")
# Explicit signed-log display transformation: tick labels remain in physical units.
signedlog(y;floor=1e-4)=sign(y)*log10(1+abs(y)/floor)
TICKVALUES=[-.1,-.01,-.001,-.0001,0.,.0001,.001,.01,.1,1.,10.]
TICKLABELS=["-0.1","-0.01","-0.001","-0.0001","0","0.0001","0.001","0.01","0.1","1","10"]
function stairs!(p,edges,values;kwargs...)
    # Explicit stairs preserve bin boundaries, including the final bin.
    xx=repeat(Float64.(edges),inner=2)[2:end-1]
    yy=repeat(Float64.(values),inner=2)
    plot!(p,xx,yy;kwargs...)
end
for view in ["near","full"]
    panels=[]
    for name in config["samples"], state in (view=="near" ? ["reconstructed"] : ["reconstructed","true"])
        s=results[name]["spectra"][view*"_"*state];edges=Float64.(s["edges"])
        normalization=results[name]["sum_simulation_weights"].*diff(edges)
        p=plot(xlabel="Parent mass - DD* threshold [MeV]",ylabel="Entries / input event / MeV",
            title=TITLES[name]*" | "*(state=="true" ? "generated" : state),legend=:topright)
        transform=view=="full" ? signedlog : identity
        for (key,color,label) in zip(KEYS,COLORS,LABELS)
            stairs!(p,edges,transform.(s["histograms"][key]["sumw"]./normalization);color,label)
        end
        h=s["histograms"]["sweight"];y=h["sumw"]./normalization;err=sqrt.(h["sumw2"])./normalization
        plot!(p,centers(edges),transform.(y);ribbon=(transform.(y).-transform.(y.-err),transform.(y.+err).-transform.(y)),
            fillalpha=.15,color=SIGNAL,linewidth=0,label=false)
        vline!(p,[0.];color=:gray,linestyle=:dot,linewidth=.8,label=false)
        if view=="full"
            lo,hi=extrema(vcat([transform.(s["histograms"][key]["sumw"]./normalization) for key in KEYS]...,transform.(y.-err),transform.(y.+err)))
            padding=.06*(hi-lo);lo-=padding;hi+=padding
            tickpos=signedlog.(TICKVALUES);inside=(lo.<=tickpos).&(tickpos.<=hi)
            plot!(p;ylim=(lo,hi),yticks=(tickpos[inside],TICKLABELS[inside]),xlim=(-6,name=="nominal" ? 20 : 170),
                ylabel="Entries / event / MeV (signed-log)")
        end
        push!(panels,p)
    end
    savefigure(plot(panels...;layout=(view=="near" ? (1,2) : (2,2)),size=(view=="near" ? (1100,430) : (1150,760))),"spectra_"*view)
end
panels=[]
for name in config["samples"]
    s=results[name]["spectra"]["near_reconstructed"];edges=Float64.(s["edges"])
    p=plot(title=TITLES[name]*" | unit signed integral",xlabel="Reconstructed parent offset [MeV]",ylabel="Shape density [1/MeV]")
    for (key,color,label) in zip(KEYS,COLORS,LABELS)
        total=results[name]["summary"][key]["total"]
        total>0 && stairs!(p,edges,s["histograms"][key]["sumw"]./total./diff(edges);color,label)
    end
    vline!(p,[0.];color=:gray,linestyle=:dot,label=false)
    push!(panels,p)
end
savefigure(plot(panels...;layout=(1,2),size=(1100,430)),"shape_comparison")
panels=[]
for name in config["samples"]
    s=results[name]["mean_weight"];good=s["denominator"].>0
    p=plot(centers(s["edges"])[good],s["mean"][good];yerror=s["error"][good],color=SIGNAL,linewidth=1,
        label=false,title=TITLES[name],xlabel="Generated parent offset [MeV]",ylabel="Mean signed weight / input event",
        xlim=(-6,name=="nominal" ? 6 : 125))
    hline!(p,[0.];color=:gray,linewidth=.6,label=false);vline!(p,[0.];color=:gray,linestyle=:dot,label=false)
    push!(panels,p)
end
savefigure(plot(panels...;layout=(1,2),size=(1100,430)),"mean_weight")
for name in config["samples"], view in ["near","full"]
    s=correlations[name][view];panels=[]
    maxvalue=maximum(maximum(s[key]["sumw"]) for key in ["before","after"])
    floor=maxvalue*.002;transform(y)=signedlog(y;floor)
    ticks=[-maxvalue,-maxvalue/10,0.,maxvalue/10,maxvalue]
    labels=[@sprintf("%.2g",v) for v in ticks]
    for key in ["before","after"]
        z=reshape(Float64.(s[key]["sumw"]),Int.(s["shape"])...)
        p=heatmap(centers(s["parent_offset_edges"]),centers(s["dpi_mass_edges"]),permutedims(transform.(z));
            color=:RdBu,clims=(-transform(maxvalue),transform(maxvalue)),
            colorbar=false,legend=false,
            title=TITLES[name]*" | "*key,xlabel="Reconstructed parent offset [MeV]",ylabel="Selected D-pion mass [MeV]")
        vline!(p,[0.];color=:gray,linestyle=:dot,linewidth=.8,label=false)
        # GR ignores custom colorbar tick labels; use a narrow ordinary subplot
        # so the signed-log color scale has honest physical-weight tick labels.
        t=collect(range(-transform(maxvalue),transform(maxvalue),length=256))
        bar=heatmap([0.,1.],t,hcat(t,t);color=:RdBu,clims=(-transform(maxvalue),transform(maxvalue)),
            colorbar=false,legend=false,xticks=false,yticks=(transform.(ticks),labels),ymirror=true,
            ylabel="Signed weight / cell",tickfontsize=8,guidefontsize=10,left_margin=0mm,right_margin=7mm)
        plot!(p;right_margin=1mm)
        push!(panels,plot(p,bar;layout=grid(1,2,widths=[.86,.14])))
    end
    savefigure(plot(panels...;layout=(1,2),size=(1200,450)),name*"_dpi_parent_"*view)
end
println("Rendered all 11 figures with Plots.jl, theme(:boxed), filled signal and full fit.")

end # let: keep rendering state local
