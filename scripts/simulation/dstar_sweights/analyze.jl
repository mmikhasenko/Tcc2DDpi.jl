using Distributions, DistributionsHEP, NumericalDistributions, QuadGK, Optim, JSON, DelimitedFiles
using LinearAlgebra, Random, Statistics, Test, Pkg, TOML
include("ContinuousSWeights.jl"); using .ContinuousSWeights
const OUT=normpath(joinpath(@__DIR__,"../../../results/simulation/dstar_sweights")); mkpath(OUT)
const CONFIG=TOML.parsefile(joinpath(@__DIR__,"config.toml"))
const A,B=CONFIG["fit_range_MeV"]
const MD=CONFIG["D0_mass_GeV"]; const MDS=CONFIG["Dstar_mass_GeV"]
const X0=1000*(MDS-MD); const TH=MD+MDS
const SAMPLES=CONFIG["samples"]
const CAL=CONFIG["calibration_sample"]
const OFFSET=CONFIG["calibration_offset_MeV"]
const CHECK_OFFSET=CONFIG["stability_offset_MeV"]
const CALKEY=CAL*"_raw_"*string(OFFSET)
const SEEDS=Dict(zip(SAMPLES,CONFIG["selection_seeds"]))
save(name,obj)=open(io->JSON.print(io,obj,2),joinpath(OUT,name),"w")
line(t)=NumericallyIntegrable(x -> 1+t*(x-(A+B)/2)/((B-A)/2),(A,B))
signal(p)=truncated(Normal(p[1],exp(p[2])),A,B)
integrals(d,edges)=[cdf(d,edges[i+1])-cdf(d,edges[i]) for i=1:length(edges)-1]
"One candidate per event; u is drawn once and reused for all downstream comparisons."
function choose_candidate(xs,u)
    [A<=xs[i,1]<=B ? (A<=xs[i,2]<=B ? (u[i]<0.5 ? 1 : 2) : 1) : (A<=xs[i,2]<=B ? 2 : 0) for i=1:size(xs,1)]
end
function fitshape(h,v,edges,other)
    function objective(p)
        abs(p[1]-X0)<2 && .03<exp(p[2])<3 || return 1e100
        pred=exp(p[3]).*integrals(signal(p),edges).+exp(p[4]).*other
        all(isfinite,pred) || return 1e100
        sum((h.-pred).^2 ./ max.(v,1.))
    end
    fit=optimize(objective,[X0,log(.5),log(sum(h)*.65),log(sum(h)*.35)],NelderMead(),Optim.Options(iterations=3500,x_abstol=1e-8,f_reltol=1e-10))
    p=Optim.minimizer(fit); @test Optim.converged(fit)
    info=Dict("mu"=>p[1],"sigma"=>exp(p[2]),"chi2_diagonal"=>Optim.minimum(fit),"ndof"=>length(h)-4,"converged"=>Optim.converged(fit),"parameters"=>p,"signal_amplitude"=>exp(p[3]),"other_amplitude"=>exp(p[4]))
    signal(p),info,exp(p[3]).*integrals(signal(p),edges).+exp(p[4]).*other
end
function eventhist(values,weights,edges)
    nb=length(edges)-1; h=zeros(nb); sumw2=zeros(nb)
    for i=eachindex(values)
        b=searchsortedlast(edges,values[i]); values[i]==edges[end] && (b=nb)
        1<=b<=nb || continue
        h[b]+=weights[i];sumw2[b]+=weights[i]^2
    end
    h,sumw2
end
# Function boundary keeps the repeated million-event passes type-stable.
function choice_trials(pairweights,expected,both,below,ib,nb,seeds)
    n=length(expected);trials=zeros(nb,length(seeds));belowtrials=zeros(length(seeds))
    for (k,seed) in enumerate(seeds)
        u=rand(MersenneTwister(seed),n)
        for i=1:n
            z=both[i] ? pairweights[i,u[i]<.5 ? 1 : 2] : expected[i]
            1<=ib[i]<=nb && (trials[ib[i],k]+=z)
            below[i] && (belowtrials[k]+=z)
        end
    end
    trials,belowtrials
end
# Stage A: one joint fit to the two digitized component curves, with fixed integral fractions.
digit=readdlm(joinpath(OUT,"digitized.csv"),',',Float64;skipstart=1)
x=digit[:,1]; edges=collect(A:CONFIG["fit_bin_width_MeV"]:B); blue=digit[:,2]; yellow=digit[:,3]; bg=digit[:,4]+digit[:,5]; hs=blue+yellow
frac=sum(hs)/(sum(hs)+sum(bg))
function image_objective(p)
    abs(p[1]-X0)<2 && .03<exp(p[2])<3 || return 1e100
    pred_s=sum(hs).*integrals(signal(p),edges)
    pred_b=sum(bg).*integrals(line(tanh(p[3])),edges)
    sum(((hs.-pred_s)./max.(15.,0.03 .* hs)).^2)+sum(((bg.-pred_b)./15).^2)
end
image_fit=optimize(image_objective,[X0,log(.6),atanh(.4)],NelderMead(),Optim.Options(iterations=2500))
ep=Optim.minimizer(image_fit);@test Optim.converged(image_fit)
slope=tanh(ep[3]);bd=line(slope)
experimental=MixtureModel(ContinuousUnivariateDistribution[signal(ep),bd],[frac,1-frac])
expinfo=Dict("range"=>[A,B],"bin_width"=>CONFIG["fit_bin_width_MeV"],"signal_fraction"=>frac,"background_fraction"=>1-frac,"signal_background_ratio"=>frac/(1-frac),"background_slope"=>slope,"mu"=>ep[1],"sigma"=>exp(ep[2]),"objective_pixel"=>Optim.minimum(image_fit),"converged"=>Optim.converged(image_fit),"component_integrals_counts"=>Dict("signal"=>sum(hs),"background"=>sum(bg)),"interpretation"=>"One Gaussian signal (blue + yellow), one linear smooth background (green + red); integrated fractions fixed")
save("experimental.json",expinfo);println("Experimental: ",expinfo);flush(stdout)
# Choose once on the full sample, before calibration thresholds, windows or weights.
fits=Dict(); chosen=Dict(); data=Dict(); choices=Dict(); randoms=Dict()
for (sample_index,name) in enumerate(SAMPLES)
    raw=read(joinpath(OUT,name*".bin"));d=reshape(reinterpret(Float64,raw),:,11);data[name]=d
    u=rand(MersenneTwister(SEEDS[name]),size(d,1));randoms[name]=u
    choices[name]=choose_candidate(d[:,6:7],u)
    @test choices[name]==choose_candidate(d[:,6:7],u)
    name==CAL || continue # Resolution comes only from the sample generated up to 4 GeV.
    for off in [OFFSET,CHECK_OFFSET], state in ["raw","fit"]
        k=state=="raw" ? 6 : 8;idx=state=="raw" ? choices[name] : choose_candidate(d[:,8:9],u)
        mask=(d[:,3].>TH+off/1000).&(d[:,3].<CONFIG["calibration_upper_mass_GeV"]).&(idx.>0);v=d[mask,:];ix=idx[mask]
        xs=[v[i,k+ix[i]-1] for i=1:size(v,1)];wt=v[:,2]
        h,variance=eventhist(xs,wt,edges)
        # Only selected far-truth pairings enter the nuisance template, not discarded candidates.
        far=[abs(v[i,10]-X0)>abs(v[i,11]-X0) ? 1 : 2 for i=1:size(v,1)];other=ix.==far
        hb,_=eventhist(xs[other],wt[other],edges);hb./=sum(hb)
        sd,info,pred=fitshape(h,variance,edges,hb)
        key=name*"_"*state*"_"*string(off);chosen[key]=sd
        fits[key]=Dict("fit"=>info,"events"=>sum(mask),"hist"=>h,"sumw2"=>variance,"prediction"=>pred,"signal_prediction"=>info["signal_amplitude"].*integrals(sd,edges),"other_prediction"=>info["other_amplitude"].*hb)
        println(key," ",info);flush(stdout)
    end
end
calibration_provenance=Dict("sample"=>CAL,"selected_key"=>CALKEY,"lower_true_mass_GeV"=>TH+OFFSET/1000,"upper_true_mass_GeV"=>CONFIG["calibration_upper_mass_GeV"],"selection"=>"mD + mDstar + 1 MeV < M_true(DDpi) < 4 GeV")
save("calibration.json",Dict("edges"=>edges,"fits"=>fits,"provenance"=>calibration_provenance,"strategy"=>"One in-range candidate; uniform random choice when both eligible"))
updated=replace_component(experimental,1,chosen[CALKEY])
# Fixed fractions and background throughout; no alternative experimental fits or fraction scans.
models=Dict("experimental"=>experimental,"updated"=>updated,"threshold_0.5"=>replace_component(experimental,1,chosen[CAL*"_raw_"*string(CHECK_OFFSET)]),"constrained"=>replace_component(experimental,1,chosen[CAL*"_fit_"*string(OFFSET)]))
p0=fits[CALKEY]["fit"]["parameters"]
# Stage D mandatory checks; no physics background generation.
weights=Dict(k=>continuous_sweights(m) for (k,m) in models); validation=Dict()
@testset "Continuous expected-information weights" begin
    for (key,w) in weights
        println("Validating ",key);flush(stdout)
        closure=[quadgk(x->w(x)[i]*pdf(component(w.model,j),x),A,B;rtol=1e-10,atol=1e-10)[1] for i=1:2,j=1:2]
        err=maximum(abs,closure-Matrix{Float64}(I,2,2));sumerr=maximum(abs(sum(w(x))-1) for x in range(A,B,length=1001))
        tight=continuous_sweights(w.model;rtol=1e-12)
        stable=maximum(abs(w(x)[1]-tight(x)[1]) for x in range(A,B,length=1001))
        @test err<1e-7;@test sumerr<1e-7;@test stable<1e-7
        validation[key]=Dict("orthogonality_error"=>err,"sum_to_one_error"=>sumerr,"condition"=>cond(w.information),"rtol_stability"=>stable,"information"=>w.information)
    end
    @test_throws DomainError weights["updated"](139.)
    @test_throws ArgumentError continuous_sweights(MixtureModel([truncated(Normal(),-2,2),truncated(Normal(),-2,2)],[.5,.5]))
    ext=ExtendedMixtureModel(components(updated),1000probs(updated)); ew=continuous_sweights(MixtureModel(ext))
    @test ew(145.4)≈weights["updated"](145.4)
end
using SPlot
include("vendor/SPlot/test/runtests.jl")
Random.seed!(CONFIG["toy_seed"])
# Exact native sampling for the Gaussian signal; bounded rejection for the linear background.
function drawmodel(m,n)
    out=zeros(n); b=component(m,2); envelope=max(pdf(b,A),pdf(b,B))
    for i=1:n
        if rand()<probs(m)[1]
            out[i]=rand(component(m,1))
        else
            while true
                x=A+(B-A)*rand()
                if rand()*envelope<=pdf(b,x);out[i]=x;break;end
            end
        end
    end
    out
end

toy=drawmodel(updated,CONFIG["toy_events"]); pm=component_matrix((x->pdf(component(updated,1),x),x->pdf(component(updated,2),x)),toy)
fit=fit_yields(pm);@test fit.converged
sr=sweights(fit.yields,pm); @test validate_sweights(sr;atol=1e-5,check_scores=true)
expected=[weights["updated"](x)[1] for x in toy]
rms=sqrt(mean((expected-sr.weights[:,1]).^2)); @test rms<.025
validation["toy"]=Dict("events"=>length(toy),"seed"=>CONFIG["toy_seed"],"event_vs_expected_rms"=>rms,"fitted_fractions"=>fit.yields/sum(fit.yields))
save("validation.json",validation)
grid=collect(A:.005:B)
save("models.json",Dict("calibration"=>calibration_provenance,"x"=>grid,"models"=>Dict(k=>Dict("pdf"=>pdf.(Ref(m),grid),"signal"=>probs(m)[1].*pdf.(Ref(component(m,1)),grid),"background"=>probs(m)[2].*pdf.(Ref(component(m,2)),grid),"signal_weight"=>[weights[k](x)[1] for x in grid],"background_weight"=>[weights[k](x)[2] for x in grid],"posterior"=>[probs(m)[1]*pdf(component(m,1),x)/pdf(m,x) for x in grid]) for (k,m) in models)))
# Average over the candidate choice for the low-mass diagnostic only.
# Pairings from the same event are combined before squaring for MC errors.
let d=data[CAL]
    low=d[:,3].<=TH+OFFSET/1000
    h=zeros(length(edges)-1);v=zero(h);eligible_events=0
    for i in findall(low)
        eligible=[j for j=1:2 if A<=d[i,5+j]<=B]
        isempty(eligible) && continue
        eligible_events+=1
        contributions=Dict{Int,Float64}()
        for j in eligible
            b=min(searchsortedlast(edges,d[i,5+j]),length(h))
            contributions[b]=get(contributions,b,0.)+d[i,2]/length(eligible)
        end
        for (b,z) in contributions;h[b]+=z;v[b]+=z^2;end
    end
    @test sum(h)≈sum(d[i,2] for i in findall(low) if any(A<=d[i,5+j]<=B for j=1:2))
    save("low_mass_projection.json",Dict("sample"=>CAL,"upper_true_mass_GeV"=>TH+OFFSET/1000,
        "edges"=>edges,"sumw"=>h,"sumw2"=>v,"eligible_events"=>eligible_events,
        "interpretation"=>"Average over random eligible pairing: half each if two; full weight if one. Event-grouped MC variance."))
end

# Stage E: exactly one selected candidate; no re-selection after windowing or weighting.
results=Dict();correlations=Dict()
for name in SAMPLES
    d=data[name];n=size(d,1);xs=d[:,6:7];base=d[:,2];sw=weights["updated"]
    idx=choices[name];keep=idx.>0
    selected_x=[keep[i] ? xs[i,idx[i]] : 0. for i=1:n]
    factor=[keep[i] ? sw(selected_x[i])[1] : 0. for i=1:n]
    mu=p0[1];sig=exp(p0[2]);window=keep .& (abs.(selected_x.-mu).<=CONFIG["window_sigma"]*sig)
    schemes=Dict("original_event"=>ones(n),"in_range"=>Float64.(keep),"window"=>Float64.(window),"sweight"=>factor,"negative"=>min.(factor,0),"positive"=>max.(factor,0))
    companion=hcat(d[:,1],xs,idx,selected_x,keep,factor,base,base.*factor)
    open(joinpath(OUT,name*"_weights.bin"),"w") do io;write(io,companion);end
    save(name*"_weights_schema.json",Dict("rows"=>n,"columns"=>["event","x1_MeV","x2_MeV","selected_candidate","selected_x_MeV","has_candidate","sweight","simulation_weight","combined_event_weight"],"layout"=>"Float64 little endian, Julia column major"))
    valid=(xs.>=A).&(xs.<=B);both=vec(sum(valid,dims=2)).==2
    sample=Dict("events"=>n,"sum_simulation_weights"=>sum(base),"selection_seed"=>SEEDS[name],"selection_counts"=>Dict("none"=>sum(.!keep),"one"=>sum(keep .& .!both),"two"=>sum(both),"first_among_two"=>sum(both .& (idx.==1))),"window_halfwidth_MeV"=>CONFIG["window_sigma"]*sig,"spectra"=>Dict(),"summary"=>Dict(),"checks"=>Dict())
    @test all(idx[i]==0 || valid[i,idx[i]] for i=1:n)
    @test all(sum(valid[i,:])!=1 || valid[i,idx[i]] for i=1:n)
    @test abs(sum(both .& (idx.==1))-sum(both)/2)<6sqrt(sum(both)/4)
    below=d[:,3].<TH
    for (key,factor) in schemes
        z=base.*factor
        sample["summary"][key]=Dict("total"=>sum(z),"below"=>sum(z[below]),"above"=>sum(z[.!below]),"total_mc_error"=>sqrt(sum(abs2,z)),"below_mc_error"=>sqrt(sum(abs2,z[below])))
    end
    for (view,edgesM) in [("near",collect(-6.:.1:6.)),("full",collect(-6.:.5:170.))]
        for (state,col) in [("true",3),("reconstructed",4)]
            mass=1000 .* (d[:,col].-TH);spectra=Dict()
            for (key,factor) in schemes
                h,variance=eventhist(mass,base.*factor,edgesM)
                if view=="full"; @test isapprox(sum(h),sum(base.*factor);atol=1e-6,rtol=1e-10); end
                spectra[key]=Dict("sumw"=>h,"sumw2"=>variance)
            end
            sample["spectra"][view*"_"*state]=Dict("edges"=>edgesM,"histograms"=>spectra)
        end
    end
    if name==CAL
        # Conditional choice variance, with the input events and calibrated PDF fixed.
        # For a two-candidate event the two complete weights are equiprobable.
        pairweights=[valid[i,j] ? base[i]*sw(xs[i,j])[1] : 0. for i=1:n,j=1:2]
        expected=[both[i] ? sum(pairweights[i,:])/2 : sum(pairweights[i,:]) for i=1:n]
        choicevar=[both[i] ? (pairweights[i,1]-pairweights[i,2])^2/4 : 0. for i=1:n]
        study=Dict{String,Any}("sample"=>name,"model_fixed"=>true,"spectra"=>Dict(),
            "below_mean"=>sum(expected[below]),"below_seed_sigma"=>sqrt(sum(choicevar[below])),
            "below_nominal"=>sum((base.*schemes["sweight"])[below]))
        for state in ["reconstructed","true"]
            col=state=="true" ? 3 : 4
            ed=sample["spectra"]["near_"*state]["edges"]
            mh,_=eventhist(1000 .* (d[:,col].-TH),expected,ed)
            vh,_=eventhist(1000 .* (d[:,col].-TH),choicevar,ed)
            study["spectra"][state]=Dict("edges"=>ed,"mean"=>mh,"seed_variance"=>vh,
                "nominal"=>sample["spectra"]["near_"*state]["histograms"]["sweight"]["sumw"])
        end
        # Independent seed repetitions check the analytic propagation; no refits.
        seeds=CONFIG["choice_check_seed_start"].+(0:CONFIG["choice_check_repetitions"]-1)
        ed=study["spectra"]["reconstructed"]["edges"]
        ib=searchsortedlast.(Ref(ed),1000 .* (d[:,4].-TH))
        trials,belowtrials=choice_trials(pairweights,expected,both,below,ib,length(ed)-1,seeds)
        empirical=vec(var(trials;dims=2));analytic=study["spectra"]["reconstructed"]["seed_variance"]
        ratio=sum(empirical)/sum(analytic)
        @test .75<ratio<1.25
        @test abs(mean(belowtrials)-study["below_mean"])<5study["below_seed_sigma"]/sqrt(length(seeds))
        @test .7<std(belowtrials)/study["below_seed_sigma"]<1.3
        study["validation"]=Dict("repetitions"=>length(seeds),"seed_start"=>first(seeds),
            "reconstructed_variance_ratio"=>ratio,"below_empirical_sigma"=>std(belowtrials),
            "below_empirical_mean"=>mean(belowtrials))
        study["spectra"]["reconstructed"]["empirical_variance"]=empirical
        save("candidate_choice.json",study)
    end

    # All numerical histogramming lives here; plot.jl only renders these outputs.
    correlations[name]=Dict()
    retained=findall(keep)
    parent=1000 .* (d[retained,4].-TH)
    dpi=[1000MD+d[i,7+idx[i]] for i in retained]
    for (view,em,ey) in [("near",collect(-6.:.1:6.),collect(2004.:.1:2016.)),("full",collect(-6.:.5:170.),collect(2004.:.5:2140.))]
        entry=Dict{String,Any}("parent_offset_edges"=>em,"dpi_mass_edges"=>ey,"shape"=>[length(em)-1,length(ey)-1])
        ib=searchsortedlast.(Ref(em),parent);jb=searchsortedlast.(Ref(ey),dpi)
        for (stage,z) in [("before",base[retained]),("after",(base.*schemes["sweight"])[retained])]
            h=zeros(length(em)-1,length(ey)-1);v=zero(h)
            for i=eachindex(z)
                1<=ib[i]<=size(h,1) && 1<=jb[i]<=size(h,2) || continue
                h[ib[i],jb[i]]+=z[i];v[ib[i],jb[i]]+=z[i]^2
            end
            entry[stage]=Dict("sumw"=>vec(h),"sumw2"=>vec(v))
        end
        correlations[name][view]=entry
    end
    # Mean signed event weight and delta-method uncertainty in truth-mass bins.
    me=collect(-6.:.2:135.); inds=searchsortedlast.(Ref(me),1000 .* (d[:,3].-TH));means=zeros(length(me)-1);errs=copy(means);dens=copy(means);f=schemes["sweight"]
    for b=eachindex(means)
        mask=inds.==b;den=sum(base[mask]);dens[b]=den
        if den>0;means[b]=sum(base[mask].*f[mask])/den;errs[b]=sqrt(sum((base[mask].*(f[mask].-means[b])).^2))/den;end
    end
    sample["mean_weight"]=Dict("edges"=>me,"mean"=>means,"error"=>errs,"denominator"=>dens)
    # Calibration threshold and reconstruction checks reuse the same random uniforms.
    for key in ["threshold_0.5","constrained"]
        wfun=weights[key]
        if key=="constrained"
            ix=choose_candidate(d[:,8:9],randoms[name]);xx=[ix[i]>0 ? d[i,7+ix[i]] : 0. for i=1:n]
        else
            ix=idx;xx=selected_x
        end
        fac=[ix[i]>0 ? wfun(xx[i])[1] : 0. for i=1:n];z=base.*fac
        sample["checks"][key]=Dict("total"=>sum(z),"below"=>sum(z[below]),"below_relative_to_nominal"=>sum(z[below])/sample["summary"]["sweight"]["below"])
    end
    @test isapprox(sum(base.*schemes["sweight"]),sum(base.*schemes["positive"])+sum(base.*schemes["negative"]);rtol=1e-12)
    @test all(isfinite,factor)
    results[name]=sample;println(name," weighted summary ",sample["summary"]["sweight"]);flush(stdout)
end
save("results.json",results)
save("correlations.json",correlations)
save("configuration.json",CONFIG)
# Package tree hashes are immutable identities; registry packages do not ship git commit metadata.
save("package_versions.json",Dict(info.name=>Dict("version"=>string(info.version),"tree_hash"=>string(info.tree_hash),"git_source"=>info.git_source,"git_revision"=>info.git_revision) for (_,info) in Pkg.dependencies()))
println("Analysis completed; all assertions passed.")
