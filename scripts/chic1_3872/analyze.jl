import Pkg
Pkg.activate(normpath(joinpath(@__DIR__, "../..")))
ENV["GKSwstype"] = get(ENV,"GKSwstype","100")
include("Simulation.jl")
using .Chic1Sim, Plots, JSON, LinearAlgebra
const F = Chic1Sim.F
stem = Chic1Sim.samplepath(isempty(ARGS) ? "fixed_3872" : ARGS[1])
d, meta = Chic1Sim.readsample(stem)
out = length(ARGS)>1 ? abspath(ARGS[2]) : joinpath(Chic1Sim.REPO,"plots/chic1_3872",basename(stem))
mkpath(out)
w = d["weight"]
vector(name,i) = F.V4((d[name*"_"*a][i] for a in ("px","py","pz","E"))...)
observables = Dict{String,Any}()
maxboost = 0.0
for state in ("true","raw","fit")
    masses = Float64[]; momenta = Float64[]
    for i in eachindex(w)
        a,b = vector("D1_"*state,i),vector("D2_"*state,i)
        pair = a+b
        m = F.mass(pair)
        # Raw candidates have measured, unequal masses; use the full Kallen expression.
        ma,mb = F.mass(a),F.mass(b)
        k = sqrt(max(0.0,(m^2-(ma+mb)^2)*(m^2-(ma-mb)^2)))/(2m)
        if i <= 1000
            kb = norm(F.p3(F.boost(a,-F.p3(pair)/pair[4])))
            global maxboost = max(maxboost,abs(k-kb))
        end
        push!(masses,m); push!(momenta,1000k)
    end
    observables[state] = (m=masses,k=momenta)
end
@assert maxboost < 1e-5
function histogram(x,w,edges)
    sw=zeros(length(edges)-1); sw2=copy(sw)
    under=over=0.0
    for (v,wi) in zip(x,w)
        j=searchsortedlast(edges,v)
        if j<1
            under+=wi
        elseif j>=length(edges)
            over+=wi
        else
            sw[j]+=wi; sw2[j]+=wi^2
        end
    end
    @assert isapprox(sum(sw)+under+over,sum(w);rtol=1e-12)
    Dict("edges"=>edges,"sumw"=>sw,"sumw2"=>sw2,"underflow_sumw"=>under,"overflow_sumw"=>over)
end
massmax=max(meta["config"]["plot_mass_max"],maximum(observables["raw"].m)+0.001,maximum(observables["fit"].m)+0.001)
medges=collect(range(3.60, max(4.0,ceil(massmax*1000)/1000);step=0.0005))
kmax=max(160.0,ceil(maximum(maximum(observables[s].k) for s in keys(observables))/2)*2+2)
kedges=collect(0.0:2.0:kmax)
results=Dict{String,Any}("sample"=>meta,"max_boost_check_GeV"=>maxboost,"histograms"=>Dict())
theme(:boxed)
p1=plot(xlabel="m(D⁰ D̄⁰) [GeV]",ylabel="Density [GeV⁻¹]",title="X(3872), fixed mass 3.872 GeV",xlims=(2F.MD-0.002,meta["config"]["parent_mass"]-F.X2DDpi.mπ⁰+0.006))
p2=plot(xlabel="k(D⁰ D̄⁰) [MeV/c]",ylabel="Density [(MeV/c)⁻¹]",xlims=(0,160))
p3=plot(xlabel="m(D⁰ D̄⁰) [GeV]",ylabel="Density [GeV⁻¹]",xlims=(3.60,meta["config"]["plot_mass_max"]))
for (state,label) in (("true","Truth"),("raw","Smeared Kπ"),("fit","D⁰ mass constrained"))
    hm=histogram(observables[state].m,w,medges)
    hk=histogram(observables[state].k,w,kedges)
    results["histograms"][state]=Dict("mass_GeV"=>hm,"k_MeV"=>hk)
    for (p,h) in ((p1,hm),(p2,hk),(p3,hm))
        edges=h["edges"]; x=(edges[1:end-1]+edges[2:end])/2
        plot!(p,x,h["sumw"]./diff(edges)./sum(w); label,linewidth=1.6)
    end
end
fig=plot(p1,p2;layout=(1,2),size=(1100,430),bottom_margin=5Plots.mm,left_margin=7Plots.mm)
savefig(fig,joinpath(out,"feeddown.png")); savefig(fig,joinpath(out,"feeddown.pdf"))
savefig(p3,joinpath(out,"feeddown_mass_to_4GeV.png"))
# Weighted generated Dalitz plot with both neutral D* bands.
pdalitz=histogram2d(sqrt.(d["s_D1pi"]),sqrt.(d["s_D2pi"]);weights=w,bins=100,
    xlabel="m(D⁰ π⁰) [GeV]",ylabel="m(D̄⁰ π⁰) [GeV]",title="Coherent same-sign D*⁰ bands",colorbar_title="sum of weights")
savefig(pdalitz,joinpath(out,"dalitz.png"))
open(io->JSON.print(io,results,2),joinpath(out,"feeddown.json"),"w")
println("Saved feeddown figures and weighted histograms to $out")
